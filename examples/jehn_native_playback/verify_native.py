import fcntl
import json
import os
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from native_transport import ROOT, audio_excerpts, read_wav, features, sha, estimates


def load(name):
    return json.loads((ROOT/name).read_text())


def save(name,v):
    file=ROOT/name
    t=file.with_suffix(".tmp")
    with t.open("x") as f:
        json.dump(v,f,sort_keys=True,indent=2)
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    t.replace(file)


def direct(x,y):
    size=len(x)
    n=len(y)-size+1
    a=x-np.mean(x)
    sd=np.linalg.norm(a)
    if not sd or not (np.isfinite(x).all() and np.isfinite(y).all()):
        return None,None
    values=[]
    for i in range(n):
        seg=y[i:i+size]
        seg=seg-np.mean(seg)
        denom=sd*np.linalg.norm(seg)
        values.append(float(np.dot(a,seg)/denom) if denom else np.nan)
    if not np.any(np.isfinite(values)):
        return None,None
    best=int(np.nanargmax(np.abs(values)))
    return best,values[best]


def synthetic():
    rng=np.random.default_rng(19354)
    ref=rng.normal(size=333)
    for shift in (0,17,51):
        sup=rng.normal(size=len(ref)+51)
        sup[shift:shift+len(ref)]= -0.35*ref + 2.1
        actual,_=estimates(ref,sup,0,51)
        i,c=direct(ref,sup)
        assert i==actual["peak_lag_ms"]==shift and abs(c+1)<1e-12
        assert actual["boundary"]==(shift in (0,51))
    val,_=estimates(np.ones(200),rng.normal(size=220),0,20)
    assert val is None
    return {"known_aperiodic_peaks":[0,17,51],"negative_gain_recovered":True,
            "ambiguous_edge_is_reported":True,"flat_reference_unresolved":True}


def verify():
    rules=load("Protocol.json")
    v=load("Verification-Protocol.json")
    record=load("Readout.json")
    result={(x["code"],x["wav_channel"],x["aux_channel"]):x for x in record["pair_rows"]}
    meta,raw,_,_,n=audio_excerpts(rules)
    assert n==record["native_frames"] and [m[0] for m in meta]==rules["markers"]
    l,h=rules["lag_samples"]
    window=rules["native_excerpt_samples"][0]
    checked=[]
    with (ROOT/"Stimuli.partspan").open("rb") as reader:
        for code in v["codes"]:
            wav,spec=read_wav(rules,reader,code)
            assert spec==record["source_wav_identities"][str(code)]
            reference,monitor=features(wav,raw[code],rules)
            for w,x in enumerate(reference.T,1):
                for j,y in enumerate(monitor.T,1):
                    for ix,(a,b) in enumerate(rules["source_spans_native"]):
                        pos,corr=direct(x[a:b],y[a+l-window:b+h-window])
                        old=result[code,w,j]["spans"][ix]
                        if pos is None:
                            assert old is None
                        else:
                            assert pos+l==old["peak_lag_ms"]
                            assert abs(corr-old["correlation"])<v["coefficient_tolerance"]
                        checked.append((code,w,j,ix+1,pos+l if pos is not None else None))
    return {"direct_checks":checked,"synthetic":synthetic(),"waveform_released":False,
            "neural_values_decoded":False}


if __name__=="__main__":
    with (ROOT/".verify.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        assert not (ROOT/"Independent-Completion.json").exists()
        for line in (ROOT/"Verification-Manifest.sha256").read_text().splitlines():
            expected,name=line.split(maxsplit=1)
            assert sha(ROOT/name)==expected
        start=datetime.now(timezone.utc).isoformat()
        save("Independent-Readout.json",verify())
        save("Independent-Completion.json",{"phase":"completed","started_utc":start,
            "finished_utc":datetime.now(timezone.utc).isoformat(),"pid":os.getpid(),
            "boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
            "unix_start_ticks":Path("/proc/self/stat").read_text().split(") ",1)[1].split()[19],
            "plan_sha256":sha(ROOT/"Verification-Protocol.json"),"code_sha256":sha(ROOT/"verify_native.py"),
            "input_manifest_sha256":sha(ROOT/"Verification-Manifest.sha256"),
            "output_sha256":sha(ROOT/"Independent-Readout.json")})
