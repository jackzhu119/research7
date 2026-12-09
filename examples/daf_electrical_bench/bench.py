import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.signal import correlate


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as source:
        for data in iter(lambda: source.read(1048576), b""):
            h.update(data)
    return h.hexdigest()


def native(path, plan):
    assert path.stat().st_size == plan["object_size"] and sha(path) == plan["sha256"]
    raw = np.memmap(path,dtype="<f4",mode="r",shape=(plan["released_frames"],2))
    return raw


def views(raw, start, duration, extension, feature):
    x = np.array(raw[start:start+duration,0],dtype=np.float64)
    y = np.array(raw[start:start+duration+extension,1],dtype=np.float64)
    if feature=="difference":
        x,y = np.diff(x),np.diff(y)
    return x,y


def peak_correlation(x,y):
    if not np.isfinite(x).all() or not np.isfinite(y).all():
        return None, None
    centered = x - np.mean(x)
    invariant = np.dot(centered,centered)
    if invariant==0:
        return None,None
    centered_y = y - np.mean(y)
    n=len(x)
    num=correlate(centered_y,centered,mode="valid",method="fft")
    csum=np.r_[0.,np.cumsum(centered_y)]
    csq=np.r_[0.,np.cumsum(centered_y**2)]
    sums=csum[n:]-csum[:-n]
    square=csq[n:]-csq[:-n] - sums**2/n
    scores = np.full_like(num, -np.inf)
    np.divide(num,np.sqrt(invariant*np.maximum(square,0.)),out=scores,where=square>0)
    point=int(np.argmax(scores))
    return (point,float(scores[point])) if np.isfinite(scores[point]) else (None,None)


def analyze(raw,plan):
    blocks=plan["fixed_blocks_seconds"]
    hz=plan["sample_rate"]
    options=plan["lag_samples"]
    assert options["min"]==0
    results=[]
    for s in [blocks["calibration_start"],*blocks["heldout_starts"]]:
        entry={"start_s":s,"role":"fixed_calibration" if s==blocks["calibration_start"] else "heldout"}
        for k in ("baseband","difference"):
            x,y=views(raw,s*hz,blocks["duration"]*hz,options["max"],k)
            lag,corr=peak_correlation(x,y)
            entry[k]={"lag_samples":lag,"peak_correlation":corr,
                      "boundary":lag is not None and lag in (options["min"],options["max"])}
        results.append(entry)
    zero=results[0]["baseband"]["lag_samples"]
    held=results[1:]
    primary=[b["baseband"]["lag_samples"] for b in held if b["baseband"]["lag_samples"] is not None]
    paired=[abs(b["baseband"]["lag_samples"]-b["difference"]["lag_samples"]) for b in held
            if all(b[k]["lag_samples"] is not None for k in ("baseband","difference"))]
    return {"block_estimates":results,
            "summary":{"planned_heldout_blocks":len(held),"measured_heldout_blocks":len(primary),
                       "heldout_primary_min":min(primary) if primary else None,
                       "heldout_primary_median":float(np.median(primary)) if primary else None,
                       "heldout_primary_max":max(primary) if primary else None,
                       "calibration_samples":zero,
                       "heldout_max_fixed_lag_discrepancy":max(abs(p-zero) for p in primary) if primary and zero is not None else None,
                       "heldout_max_between_estimators_discrepancy":max(paired) if paired else None,
                       "heldout_primary_boundary_maxima":sum(b["baseband"]["boundary"] for b in held)},
            "sample_hz":hz,"participant_data_used":False,"decoder_scoring_run":False}
