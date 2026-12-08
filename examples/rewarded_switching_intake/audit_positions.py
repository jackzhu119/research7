"""Verify matched task-design cells without reading responses or EEG values."""

from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from hashlib import sha256
from io import BytesIO
import csv
import json
import os
from pathlib import Path
from statistics import median
from urllib.request import urlopen
from zipfile import ZipFile


def now():
    return datetime.now(timezone.utc).isoformat()


def put(path, value):
    p = Path(path)
    staging = p.with_suffix(".pending")
    staging.write_text(json.dumps(value,indent=2,sort_keys=True)+"\n")
    staging.replace(p)


def fetch(spec):
    url = spec.get("url",spec.get("file_url"))
    size = spec.get("bytes")
    with urlopen(url,timeout=30) as response:
        payload = response.read(size+1) if size else response.read(1_000_001)
    if (size is not None and len(payload)!=size) or sha256(payload).hexdigest()!=spec["sha256"]:
        raise ValueError("Published file size or SHA-256 failed")
    return payload


def expected_key(person, task, target_left_or_red):
    version = (person%8 or 8) if person!=8 else 1
    if task == 1:
        return 1-target_left_or_red
    red = int(version in {1,2,5,6})
    return red if target_left_or_red else 1-red


def audit_file(file):
    raw = fetch(file)
    out = Path("position_source",file["name"])
    pending = out.with_suffix(".pending")
    pending.write_bytes(raw)
    pending.replace(out)
    groups = defaultdict(set)
    blocks = defaultdict(set)
    sample = Counter()
    participant = int(file["name"][2:4])
    trial_keys = Counter()
    for row in csv.reader(raw.decode("ascii").splitlines()):
        if not row:
            continue
        if len(row) != 23:
            raise ValueError("Column count changed")
        i,b,tr,r,t,c,a,d,k,p,q = (int(row[x-1]) for x in (1,2,3,4,5,6,7,8,13,19,20))
        if i != participant or not all(x in (0,1) for x in (r,t,c,a,d,k)):
            raise ValueError("Versioned design fields not recognized")
        sample["rows"] += 1
        if not (1 <= p <= 8 and 1 <= q <= 8 and p != q):
            sample["invalid_position_rows"] += 1
        trial_keys[(b,tr)] += 1
        if expected_key(i,t,a) != k:
            sample["disagrees_with_prescribed_key"] += 1
        color,tilt = (d,a) if t else (a,d)
        feature = (r,c,color,tilt,p,q)
        groups[feature].add((t,k))
        blocks[(b,*feature)].add((t,k))
    sample["duplicate_trial_keys"] = sum(count-1 for count in trial_keys.values() if count>1)

    def overlaps(group):
        return sum(any(pair <= composition for pair in ({(1,0),(0,1)},{(1,1),(0,0)}))
                   for composition in group.values())

    sample["same_recording_opposite_key_groups"] = overlaps(groups)
    sample["same_block_opposite_key_groups"] = overlaps(blocks)
    sample["same_recording_all_feature_position_groups"] = len(groups)
    sample["same_block_all_feature_position_groups"] = len(blocks)
    return sample


def audit(protocol):
    Path("position_source").mkdir(exist_ok=True)
    pinned = {n:fetch(s) for n,s in protocol["sources"].items()}
    with ZipFile(BytesIO(pinned["acquisition_code"])) as z:
        pascal = z.read("experiment/ablauf.pas")
    with ThreadPoolExecutor(max_workers=6) as pool:
        counts = list(pool.map(audit_file,protocol["files"]))
    kinds = ("rows","invalid_position_rows","disagrees_with_prescribed_key","duplicate_trial_keys",
             "same_recording_opposite_key_groups","same_block_opposite_key_groups",
             "same_recording_all_feature_position_groups","same_block_all_feature_position_groups")
    totals = {}
    for key in kinds:
        values = [row[key] for row in counts]
        totals[key] = {"total":sum(values),"min":min(values),"median":median(values),"max":max(values),
                       "records_with_nonzero":sum(x!=0 for x in values)}
    out = {
        "matched_position_tables":len(counts),"coverage":totals,
        "sources_sha256":{k:sha256(v).hexdigest() for k,v in pinned.items()},
        "stimulus_design_code_sha256":sha256(pascal).hexdigest(),
    }
    put("Position-Readout.json",out)


def main():
    raw = Path("Position-Protocol.json").read_bytes()
    parent = json.loads(raw)
    assert sha256(Path("Native-Readout.json").read_bytes()).hexdigest()==parent["parent_audit_sha256"]
    start = {"pid":os.getpid(),"boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
             "unix_start_ticks":Path("/proc/self/stat").read_text().rsplit(")",1)[1].split()[19],
             "phase":"running","started_utc":now(),"protocol_sha256":sha256(raw).hexdigest(),
             "code_sha256":sha256(Path(__file__).read_bytes()).hexdigest()}
    put("Position-Execution.json",start)
    try:
        audit(parent)
        done = {**start,"phase":"completed","completed_utc":now(),
                "output_sha256":sha256(Path("Position-Readout.json").read_bytes()).hexdigest()}
        put("Position-Completion.json",done)
        put("Position-Execution.json",done)
    except Exception:
        put("Position-Execution.json",{**start,"phase":"failed","failed_utc":now()})
        raise


if __name__ == "__main__":
    main()
