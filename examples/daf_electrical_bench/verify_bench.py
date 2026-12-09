import fcntl
import hashlib
import json
import os
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parent


def digest(name):
    h=hashlib.sha256()
    with (ROOT/name).open("rb") as source:
        for chunk in iter(lambda:source.read(1048576),b""):
            h.update(chunk)
    return h.hexdigest()


def get(name):
    return json.loads((ROOT/name).read_text())


def save(name,value):
    target=ROOT/name
    temp=target.with_suffix(".tmp")
    with temp.open("x") as out:
        json.dump(value,out,indent=2,sort_keys=True)
        out.write("\n")
        out.flush()
        os.fsync(out.fileno())
    temp.replace(target)


def direct_peaks(source,offset,length,upper):
    x=np.array(source[offset:offset+length,0],dtype=np.float64)
    y=np.array(source[offset:offset+length+upper,1],dtype=np.float64)
    result={}
    for opt,pair in (("baseband",(x,y)),("difference",(np.diff(x),np.diff(y)))):
        a,b=pair
        a=a-np.mean(a)
        norm=np.linalg.norm(a)
        scores=[]
        for t in range(upper+1):
            target=b[t:t+len(a)]
            target=target-np.mean(target)
            den=norm*np.linalg.norm(target)
            scores.append(float(np.dot(a,target)/den) if den else -np.inf)
        estimate=int(np.argmax(scores))
        result[opt]={"lag_samples":estimate,"peak_correlation":scores[estimate]}
    return result


def ear_fixtures():
    def grid(s):
        return (s+3)//4
    pulses=[{"digital":1000,"electrical":1007,"ear_left":1010,"ear_right":1012},
            {"digital":2000,"electrical":2026,"ear_left":2030,"ear_right":2028}]
    actual=[grid(min(b["ear_left"],b["ear_right"])) for b in pulses]
    shortcut=[grid(b["electrical"]+3) for b in pulses]
    assert actual==[253,507] and shortcut==[253,508]
    electrical_identical_ear_alternatives=[grid(1007+d) for d in (2,6)]
    assert electrical_identical_ear_alternatives==[253,254]
    possible_ear_grids=[sorted({grid(b["electrical"]+delta) for delta in range(2,5)}) for b in pulses]
    assert possible_ear_grids==[[253],[507,508]]
    # Sound has not arrived at this nominal pre-window endpoint, but the
    # electrically accessible path has. This is a support check, not a score.
    last_pre=1008
    assert last_pre < min(pulses[0]["ear_left"],pulses[0]["ear_right"])
    assert last_pre >= min(pulses[0]["digital"],pulses[0]["electrical"])
    return {"ear_grids":actual,"fixed_electric_plus_three_grids":shortcut,
            "identical_electrical_different_ear_grids":electrical_identical_ear_alternatives,
            "ear_grids_under_two_to_four_sample_interval":possible_ear_grids,
            "acoustic_pre_window_can_contain_electric_path":True}


def verify():
    plan=get("Protocol.json")
    specification=get("Verification-Protocol.json")
    main=get("Readout.json")
    assert digest("Source.eeg")==plan["sha256"]
    samples=np.memmap(ROOT/"Source.eeg",dtype="<f4",mode="r",shape=(plan["released_frames"],2))
    recorded={r["start_s"]:r for r in main["block_estimates"]}
    out=[]
    rate=plan["sample_rate"]
    duration=plan["fixed_blocks_seconds"]["duration"]
    for anchor in specification["direct_blocks"]:
        tested=direct_peaks(samples,anchor*rate,duration*rate,plan["lag_samples"]["max"])
        for name,estimate in tested.items():
            observed=recorded[anchor][name]
            assert estimate["lag_samples"]==observed["lag_samples"]
            assert abs(estimate["peak_correlation"]-observed["peak_correlation"])<=1e-9
        out.append({"start_s":anchor,**tested})
    return {"direct_verified_blocks":out,"ear_synthetic":ear_fixtures(),
            "source_annex_sha_verified":True,"participant_data_used":False}


if __name__=="__main__":
    with (ROOT/".verify.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        assert not (ROOT/"Independent-Completion.json").exists()
        for line in (ROOT/"Verification-Manifest.sha256").read_text().splitlines():
            sha,name=line.split(maxsplit=1)
            assert digest(name)==sha
        start=datetime.now(timezone.utc).isoformat()
        save("Independent-Readout.json",verify())
        save("Independent-Completion.json",{"phase":"completed","started_utc":start,
            "finished_utc":datetime.now(timezone.utc).isoformat(),"pid":os.getpid(),
            "boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
            "unix_start_ticks":Path("/proc/self/stat").read_text().split(") ",1)[1].split()[19],
            "plan_sha256":digest("Verification-Protocol.json"),"code_sha256":digest("verify_bench.py"),
            "input_manifest_sha256":digest("Verification-Manifest.sha256"),"output_sha256":digest("Independent-Readout.json")})
