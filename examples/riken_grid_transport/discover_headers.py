import hashlib
import json
import re
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from frozen_detector import ONSET_CODES, digital_markers, verify_events

BASE = "https://neurodata.riken.jp/api/v3/"
ACCESSION = "62898700-d705-4cab-9c23-b5c8831ab5bf"
ROOT = Path(__file__).resolve().parent


def request(suffix):
    with urllib.request.urlopen(BASE+suffix,timeout=20) as response:
        return response.read()


def sha(b):
    return hashlib.sha256(b).hexdigest()


def describe(source):
    name = source["name"]
    subject_dir = json.loads(request("folders/"+source["id"]+"/"))
    eeg, = [f for f in subject_dir["sub_folders"] if f["name"]=="eeg"]
    listing = json.loads(request("folders/"+eeg["id"]+"/metadata/"))
    items = {f["name"]:f for f in listing["files"]}
    lead = sorted(n for n in items if re.fullmatch(name+r"_task-visstim_run-\d+_eeg\.vhdr",n))[0]
    prefix = lead.removesuffix("_eeg.vhdr")
    assert prefix != "sub-01_task-visstim_run-05"
    selected = dict(vhdr=lead,vmrk=prefix+"_eeg.vmrk",tsv=prefix+"_events.tsv")
    source_file = items[prefix+"_eeg.eeg"]
    records = {}
    folder = ROOT/"headers"/prefix
    folder.mkdir(parents=True,exist_ok=False)
    for ext,n in selected.items():
        f = items[n]
        raw = request("files/"+f["id"]+"/download/")
        assert len(raw)==f["size"]
        p = folder/("source."+ext)
        p.write_bytes(raw)
        records[ext]={"file_id":f["id"],"relative":str(p.relative_to(ROOT)),"sha256":sha(raw),"size":len(raw)}
    header = (folder/"source.vhdr").read_text(encoding="utf-8-sig")
    assert all(x in header for x in ("NumberOfChannels=67","Ch67=PhotoSensor","SamplingInterval=100",
                                   "DataOrientation=MULTIPLEXED","IEEE_FLOAT_32","UseBigEndianOrder=NO"))
    markers = digital_markers(folder/"source.vmrk")
    verify_events(folder/"source.tsv",markers,10000)
    n_on = sum(code in ONSET_CODES for _,code in markers)
    assert n_on==200
    return {"run":prefix,"binary_file_id":source_file["id"],"binary_size":source_file["size"],
            "binary_url":BASE+"files/"+source_file["id"]+"/download/",
            "native_header_and_events":records,"planned_onsets":n_on}


def main():
    index = json.loads(request("folders/"+ACCESSION+"/"))
    eligible = sorted((f for f in index["sub_folders"] if re.fullmatch(r"sub-\d+",f["name"])),key=lambda e:e["name"])
    assert len(eligible)==8
    with ThreadPoolExecutor(max_workers=4) as pool:
        runs = list(pool.map(describe,eligible))
    p = ROOT/"Source-Manifest.json"
    p.write_text(json.dumps({"repository":"https://neurodata.riken.jp/id/20251213-001","license":"CC BY-NC 4.0",
                             "discovery_run_excluded":True,"available_runs":runs},indent=2,sort_keys=True)+"\n")
    print([(r["run"],r["planned_onsets"],r["binary_size"]) for r in runs])


if __name__=="__main__":
    main()
