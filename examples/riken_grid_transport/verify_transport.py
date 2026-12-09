import fcntl
import hashlib
import json
import os
import struct
import urllib.request
from collections import defaultdict
from datetime import datetime, timezone
from math import fsum
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def digest(b):
    return hashlib.sha256(b).hexdigest()


def rootsha(name):
    return digest((ROOT/name).read_bytes())


def load(name):
    return json.loads((ROOT/name).read_text())


def write(name,obj):
    path = ROOT/name
    partial = path.with_suffix(".tmp")
    with partial.open("x") as f:
        f.write(json.dumps(obj,indent=2,sort_keys=True)+"\n")
        f.flush()
        os.fsync(f.fileno())
    partial.replace(path)


def independent(anchor_rows, phases):
    parsed = [(r["sample"],r["global_delay_samples"],r["local_delay_samples"]) for r in anchor_rows
              if r["global_delay_samples"] is not None]
    if not parsed:
        return 0
    minimum = min(min(a,b) for _,a,b in parsed)-40
    maximum = max(max(a,b) for _,a,b in parsed)+40
    for phase, expected in enumerate(phases):
        assert expected["phase"]==phase
        for optimistic, field in enumerate(("primary","between_estimators")):
            rows = []
            for marker, base, alt in parsed:
                signaled = alt if optimistic else base
                # The half-integer sweep is separate from the interval intersection.
                lo = (marker+min(base,signaled)-phase+39)//40
                hi = (marker+max(base,signaled)-phase+39)//40
                rows.append((2*(marker-phase),lo,hi))
            found = any(all(lo <= (anchor+delta+79)//80 <= hi for anchor,lo,hi in rows)
                        for delta in range(2*minimum,2*maximum+1))
            assert found == expected[field]["compatible"]
    return len(phases)


def check_raw(row, source, stored):
    start,end = row["byte_start"],row["byte_end"]
    url = source["binary_url"]+f"?independent_holdout={start}-{end}"
    req = urllib.request.Request(url,headers={"Range":f"bytes={start}-{end}","Accept-Encoding":"identity"})
    with urllib.request.urlopen(req,timeout=30) as r:
        assert r.status==206 and r.headers["Content-Range"]==f"bytes {start}-{end}/{source['binary_size']}"
        carrier = r.read(end-start+2)
    assert len(carrier)==end-start+1
    isolated = b"".join(carrier[j+264:j+268] for j in range(0,len(carrier),268))
    assert isolated==stored
    if row["global_delay_samples"] is None:
        return
    values = struct.unpack("<750f",stored)
    def global_split(i):
        delta=fsum(values[:i])/i - fsum(values[i:])/(750-i)
        return delta*delta*i*(750-i)
    def local_split(i):
        return abs(fsum(values[i-10:i])-fsum(values[i:i+10]))
    domain = range(50,701)
    assert max(domain,key=global_split)-150==row["global_delay_samples"]
    assert max(domain,key=local_split)-150==row["local_delay_samples"]


def verify():
    readout=load("Readout.json")
    private=load("Private-Edges.json")
    sources={x["run"]:x for x in load("Source-Manifest.json")["available_runs"]}
    blob=(ROOT/"Auxiliary.f32").read_bytes()
    groups=defaultdict(list)
    checked=0
    reconfirmed=0
    for r in private:
        off=r["storage_start"]
        end=off+r["storage_bytes"]
        part=blob[off:end]
        if part:
            assert r["storage_bytes"]==750*4 and digest(part)==r["photosensor_sha256"]
            checked+=1
        if not groups[r["run"]] and part:
            check_raw(r,sources[r["run"]],part)
            reconfirmed+=1
        groups[r["run"]].append(r)
    assert len(private)==readout["total_planned"]==1600
    phase_checks=0
    for result in readout["by_run"]:
        rows=groups[result["source_run"]]
        assert len(rows)==result["planned"]
        scored=[v for v in rows if v["global_delay_samples"] is not None]
        assert len(scored)==result["measured"]
        phase_checks+=independent(rows,result.get("phases",[]))
    phase_checks+=independent(private,readout["totals"].get("phases",[]))
    return {"independently_enumerated_phase_sets":phase_checks,
            "auxiliary_windows_sha_verified":checked,"independently_reread_raw_windows":reconfirmed,
            "planned_total":len(private),"raw_neural_values_decoded":False}


if __name__=="__main__":
    with (ROOT/".verify.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        assert not (ROOT/"Independent-Completion.json").exists()
        for line in (ROOT/"Verification-Manifest.sha256").read_text().splitlines():
            d,p=line.split(maxsplit=1)
            assert rootsha(p)==d
        start=datetime.now(timezone.utc).isoformat()
        write("Independent-Readout.json",verify())
        write("Independent-Completion.json",{"phase":"completed","started_utc":start,
           "finished_utc":datetime.now(timezone.utc).isoformat(),"pid":os.getpid(),
           "boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
           "unix_start_ticks":Path("/proc/self/stat").read_text().split(") ",1)[1].split()[19],
           "plan_sha256":rootsha("Verification-Protocol.json"),"code_sha256":rootsha("verify_transport.py"),
           "output_sha256":rootsha("Independent-Readout.json"),
           "input_manifest_sha256":rootsha("Verification-Manifest.sha256")})
        print((ROOT/"Independent-Readout.json").read_text())
