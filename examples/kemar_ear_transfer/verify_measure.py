import fcntl
import json
import os
from datetime import datetime,timezone
from pathlib import Path

import numpy as np

from measure import ROOT, inputs, recorded_paths, sha


def get(name):
    return json.loads((ROOT/name).read_text())


def now():
    return datetime.now(timezone.utc).isoformat()


def save(name,obj):
    path=ROOT/name
    tmp=path.with_suffix(".tmp")
    with tmp.open("x") as f:
        json.dump(obj,f,sort_keys=True,indent=2)
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    tmp.replace(path)


def centroid_frequency(x):
    spectrum=np.fft.fft(x)
    derivative=np.fft.fft(np.arange(len(x),dtype=np.float64)*x)
    energy=np.vdot(spectrum,spectrum).real
    return float(np.vdot(spectrum,derivative).real/energy)


def transfer_difference(h, tones):
    return [
        centroid_frequency(np.convolve(h,x,mode="full"))-centroid_frequency(x)
        for x in tones.values()
    ]


def verify():
    main=get("Readout.json")
    plan=get("Protocol.json")
    delta=get("Verification-Protocol.json")["numerical_absolute_tolerance_samples"]
    for entry in get("Source-Members.json"):
        assert sha(ROOT/"members"/(entry["key"]+".mat"))==entry["sha256"]
    cues=inputs()
    rows=[]
    for (key,h),value in zip(recorded_paths(plan), main["paths"],strict=True):
        assert all(value[k]==v for k,v in key.items())
        a,b=transfer_difference(h,cues)
        assert abs(a-value["energy_centroid_offset_samples"]["440"])<delta
        assert abs(b-value["energy_centroid_offset_samples"]["660"])<delta
        assert abs((b-a)-value["tone_delta_samples"])<delta
        rows.append(abs((b-a)-value["tone_delta_samples"]))
    pure=np.r_[np.zeros(43),3.0]
    early,later=transfer_difference(pure,cues)
    assert abs(early-43)<delta and abs(later-43)<delta
    two=np.r_[1.0,np.zeros(47),0.6]
    a,b=transfer_difference(two,cues)
    c,d=transfer_difference(np.r_[np.zeros(141),-5.2*two],cues)
    assert abs(a+141-c)<delta and abs(b+141-d)<delta
    assert abs(b-a)>delta and abs((b-a)-(d-c))<delta
    return {"verified_paths":len(rows),"tone_path_pairs":2*len(rows),"worst_numerical_difference_samples":max(rows),
            "pure_gain_delay_case_both_tones_samples":[early,later],
            "two_path_delta_samples":b-a,"shifted_negative_gain_two_path_delta_samples":d-c,
            "participant_data_used":False}


if __name__=="__main__":
    with (ROOT/".verify.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        assert not (ROOT/"Independent-Completion.json").exists()
        for line in (ROOT/"Verification-Manifest.sha256").read_text().splitlines():
            digest,name=line.split(maxsplit=1)
            assert sha(ROOT/name)==digest
        started=now()
        out=verify()
        save("Independent-Readout.json",out)
        save("Independent-Completion.json",{"phase":"completed","started_utc":started,"finished_utc":now(),
            "pid":os.getpid(),"boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
            "unix_start_ticks":Path("/proc/self/stat").read_text().split(") ",1)[1].split()[19],
            "plan_sha256":sha(ROOT/"Verification-Protocol.json"),"code_sha256":sha(ROOT/"verify_measure.py"),
            "input_manifest_sha256":sha(ROOT/"Verification-Manifest.sha256"),
            "output_sha256":sha(ROOT/"Independent-Readout.json")})
        print(json.dumps(out,sort_keys=True))
