import hashlib
import io
import json
import re
import wave
from pathlib import Path

import numpy as np
import h5py
from scipy.signal import fftconvolve

from cue_source import tone

ROOT=Path(__file__).resolve().parent
RATE=48000
FREQ=(440,660)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inputs():
    known=json.loads((ROOT/"Cue-Manifest.json").read_text())
    waveforms={}
    for freq in FREQ:
        template=tone(freq)
        assert hashlib.sha256(template).hexdigest()==known[str(freq)]
        with wave.open(io.BytesIO(template),"rb") as gain:
            assert (gain.getframerate(),gain.getnchannels(),gain.getsampwidth(),gain.getnframes())==(RATE,2,2,9600)
            values=np.frombuffer(gain.readframes(gain.getnframes()),dtype="<i2").reshape(-1,2)
            assert np.array_equal(values[:,0],values[:,1])
            waveforms[freq]=values[:,0].astype(float)/32768
    return waveforms


def normalize(value):
    return "".join(re.findall(r"[a-z0-9]",str(value).lower()))


def matching(names, kind, side):
    k=normalize(kind)
    lower=side.lower()
    keys=[i for i,name in enumerate(names) if k in normalize(name)
          and (lower in normalize(name) or re.search(r"\b"+lower[0]+r"\b",str(name),re.I))]
    assert len(keys)==1,(kind,side,[str(x) for x in names])
    return keys.pop()


def matlab_string(container):
    return "".join(chr(int(ch)) for ch in np.asarray(container).reshape(-1) if ch)


def matlab_cells(f, name):
    return [matlab_string(f[ref][()]) for ref in np.asarray(f[name]).reshape(-1)]


def scalar(f, name):
    return np.asarray(f[name]).reshape(-1).item()


def recorded_paths(plan):
    with h5py.File(ROOT/"members"/"Loopback.mat","r") as source:
        assert source["M_data"].shape in ((334227,1),(1,334227))
        assert scalar(source,"srate")==RATE
    for name, *_ in plan["compressed_members"][1:]:
        device,repeat=name.split("_")
        with h5py.File(ROOT/"members"/(name+".mat"),"r") as d:
            fields=d["M_data"]
            assert scalar(d,"srate")==RATE and scalar(d,"n_delay_common")==0
            assert matlab_string(d["s_subjectID"][()]).lower()=="kemar"
            assert matlab_string(d["s_deviceID"][()])==device and scalar(d,"n_insertion")==int(repeat)
            assert fields.shape in ((10,4,1536),(1536,4,10))
            drivers=matlab_cells(d,"c_outchannel_names")
            receivers=matlab_cells(d,"c_inchannel_names")
            assert len(drivers)==4 and len(receivers)==10
            for side in ("left","right"):
                driver=matching(drivers,"inner",side)
                ear=matching(receivers,"eardrum",side)
                h=np.asarray(fields[ear,driver,:] if fields.shape[0]==10 else fields[:,driver,ear],dtype=np.float64)
                assert np.all(np.isfinite(h)) and np.linalg.norm(h)>0
                yield {"device":device,"insertion":int(repeat),"side":side,
                    "driver":drivers[driver],"receiver":receivers[ear]},h


def stats(v):
    e=v*v
    mass=np.sum(e)
    assert mass>0
    centroid=float(np.dot(np.arange(len(v)),e)/mass)
    relative=np.cumsum(e)/mass
    width=int(np.searchsorted(relative,0.9)-np.searchsorted(relative,0.1))
    return centroid,width,float(mass)


def audit(plan):
    tones=inputs()
    references={f:stats(x) for f,x in tones.items()}
    rows=[]
    for labels,h in recorded_paths(plan):
        lag={}
        gain={}
        width={}
        for f,x in tones.items():
            co,wi,energy=stats(fftconvolve(h,x,mode="full"))
            baseline,base_width,base_energy=references[f]
            lag[str(f)]=co-baseline
            width[str(f)]=wi-base_width
            gain[str(f)]=10*np.log10(energy/base_energy)
        delta=lag["660"]-lag["440"]
        rows.append({**labels,"energy_centroid_offset_samples":lag,"tone_delta_samples":delta,
                     "tone_delta_ms":delta*1000/RATE,"energy_width_change_samples":width,
                     "energy_gain_db":gain})
    assert len(rows)==12
    return {"planned_paths":12,"sample_hz":RATE,"receiver":"KEMAR ear simulator",
            "loopback_metadata_verified_no_second_correction":True,"paths":rows,
            "participant_data_used":False,"eeg_scoring_run":False}
