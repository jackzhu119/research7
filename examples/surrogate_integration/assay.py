"""Generate new paired panels using the pinned Research7 PhasePilot1/2 modules."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import torch
from mechanism import pilot, phase2
from round2.model import _history
from eeg_order.train import inference

MODELS = (13, 29, 47, 71, 101)
REPS = range(12000, 12032)
SUBJECTS = [f"E{i:02}" for i in range(1,32)] + [f"P{i:03}" for i in range(1,31)]

def load_assets(root):
    torch.set_num_threads(2)
    spec = json.loads((root/"manifest.json").read_text())
    assert set(spec["target"]) == set(SUBJECTS)
    assert set(spec["models"]) == set(map(str, MODELS))
    models, reference = [], None
    for seed in MODELS:
        net, ref, split = pilot.load_model(spec["models"][str(seed)]["path"],"cpu")
        assert split["source"] == ["B02","B03","B04","B06","B07","B08","B09"]
        assert split["validation"] == ["B01","B05"] and split["job"]["seed"] == seed
        if reference is None:
            reference = ref
        assert np.array_equal(ref,reference)
        models.append(net.eval())
    return spec, models, reference

def prepared(spec, subject, ref):
    row = spec["target" if subject in SUBJECTS else "source"][subject]
    x, session, keys, y = pilot.trial_inputs(row["path"],subject)
    assert len(set(keys)) == len(y) and x.shape == (len(y),3,500)
    return _history(x,session,ref,None), np.asarray(keys,dtype=str), y.astype(np.int8)

def original(root, subject, keys, y):
    # Archive and input hashes are checked at startup. Intact waveforms are never rescored.
    cols = ["subject","key","seed","y","Sinc_original"]
    a = []
    for seed in MODELS:
        raw = pd.read_csv(root/"results"/f"{seed}-scores.csv.gz",usecols=cols)
        d = raw.loc[raw.subject==subject].set_index("key",verify_integrity=True)
        assert len(d)==len(y) and set(d.index)==set(keys)
        d = d.loc[keys]
        assert (d.seed==seed).all() and np.array_equal(d.y.to_numpy(),y)
        a.append(d.Sinc_original.to_numpy(dtype=np.float32))
    return np.stack(a)

def quality(z, w):
    # Per trial on the actual float32 model inputs, computed in float64.
    x, v = z.astype(float), w.astype(float)
    f,g = np.fft.rfft(x), np.fft.rfft(v)
    def gram(h):
        return h[:,:,None]*h[:,None,:].conj()
    def norm(h):
        return np.linalg.norm(h.reshape(len(h),-1),axis=1)
    def cov(a):
        b = a - a.mean(-1,keepdims=True)
        return b @ b.transpose(0,2,1) / (b.shape[-1]-1)
    cr = np.fft.irfft(np.sum(g*f.conj(),axis=1),n=x.shape[-1])
    return np.stack([norm(gram(f)-gram(g))/norm(gram(f)),
                     norm(np.sort(x)-np.sort(v))/norm(x),
                     np.max(abs(cr),axis=1)/(norm(x)*norm(v)),
                     norm(cov(x)-cov(v))/norm(cov(x))],axis=-1)

def panel(z, keys, models, draws=REPS):
    scores = np.empty((2,len(models),len(z),len(draws)),dtype=np.float32)
    qc = np.empty((2,len(z),len(draws),4),dtype=np.float32)
    for d,rep in enumerate(draws):
        # Both pinned generators use the same trial key and the same rotation ID.
        coupled = (phase2.surrogate(z,keys,rep)[0],pilot.phase_samples(z,keys,rep)[0])
        for j,w in enumerate(coupled):
            qc[j,:,d,:] = quality(z,w)
            for k,net in enumerate(models):
                scores[j,k,:,d] = inference(net,w,"cpu").mean(axis=1)
    if not (np.isfinite(scores).all() and np.isfinite(qc).all()
            and scores.min()>=0 and scores.max()<=1):
        raise ValueError("Invalid model or fidelity values")
    return scores,qc

def source_check(root):
    spec,nets,ref = load_assets(root)
    z,keys,_ = prepared(spec,'B02',ref)
    s,q = panel(z[:2],keys[:2],nets,draws=(12000,12001))
    assert s.shape==(2,5,2,2)
    # Preflight only. No target epochs and no effect or accuracy estimates.
    assert q[...,0].max()<1.e-6 and q[...,3].max()<1.e-6
    return dict(source="B02",n=2,models=5,draws=2,arms=2,scores_shape=list(s.shape),
                finite=True,max_relative_gram=float(q[...,0].max()),
                max_relative_covariance=float(q[...,3].max()),target_forward=False)
