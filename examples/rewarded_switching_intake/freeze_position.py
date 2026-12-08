"""Pin public OSF trial-table versions without requesting their bodies."""
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import urlopen

url = "https://api.osf.io/v2/nodes/ndgst/files/osfstorage/6503061c3b156828c9d95723/"
items, has_raw = [], []
while url:
    with urlopen(url, timeout=15) as f:
        page = json.load(f)
    for source in page["data"]:
        a = source["attributes"]
        if a["name"].endswith("_trialinfo.csv"):
            items.append({"name":a["name"],"file_url":source["links"]["download"],"bytes":a["size"],
                          "osf_file_id":source["id"],"version":a["current_version"],
                          "sha256":a["extra"]["hashes"]["sha256"]})
        if a["name"].endswith("_cleaned.set"):
            has_raw.append(a["name"].removesuffix("_cleaned.set"))
    url = page["links"]["next"]
native = sorted(x.stem for x in Path("source").glob("*.vmrk"))
assert len(items) == len(native) == 26
processed = sorted(x["name"].removesuffix("_trialinfo.csv") for x in items)
assert processed == sorted(has_raw)
roster = {"raw_keys":len(native),"cleaned_keys":len(processed),
          "shared_keys":len(set(native)&set(processed)),
          "raw_only_keys":sorted(set(native)-set(processed)),
          "cleaned_only_keys":sorted(set(processed)-set(native))}
plan = {
    "parent_protocol_sha256":sha256(Path("Protocol.json").read_bytes()).hexdigest(),
    "parent_audit_sha256":sha256(Path("Native-Readout.json").read_bytes()).hexdigest(),
    "question":"Does the published original spatial-position ledger show feature-, position- and reward-matched probes that require opposite keys across the two rules in the same participant? How many distinct matched probe configs still occur within the same block?",
    "sources": {
        "acquisition_code":{
            "url":"https://osf.io/download/zktd7/",
            "bytes":8897896,
            "sha256":"5e07fb2a232eabbac6a03e47bedfff106d67dc7c4801210621c649ee931e2832"
        },
        "author_preprocessing":{
            "url":"https://raw.githubusercontent.com/stefanarnau/theta_cognitive_effort/5a74bc1bed00547ee4a5b33cbe513692baa3c498/eeg_preprocessing/eeg_preprocessing.m",
            "sha256":"050978658c78066ec513e6bd330d05a07c33885305f067808ad15d0745b3d221"
        },
        "author_event_coding": {
            "url":"https://raw.githubusercontent.com/stefanarnau/theta_cognitive_effort/5a74bc1bed00547ee4a5b33cbe513692baa3c498/eeg_preprocessing/event_coding.m",
            "sha256":"bfa2a2eee2823abbded7892dd31c0e16235492e70a8e4423a5d280a252468a08"
        }
    },
    "permitted_author_1_based_columns":[1,2,3,4,5,6,7,8,13,19,20],
    "scope":"Read only design columns: participant, block, trial key, reward state, task rule, cue family, the two target/distractor feature levels, the prescribed correct key, and the two physical positions. No behavioral responses, accuracy, RT, waveform, choice filtering, or target analysis. Document original cleaning and candidate limitations.",
    "join_keys": {
        "whole_recording":["reward_state","cue_family","numeric_color","numeric_tilt","color_position","tilt_position"],
        "same_block":["block","reward_state","cue_family","numeric_color","numeric_tilt","color_position","tilt_position"]
    },
    "checks":[
        "Check unique participant/block/trial row keys over all 26 cleaned files and retain raw-only and cleaned-only labels separately.",
        "Position indices in the author schema with distinct color and tilt positions. Digest-pinned versions and exact file byte verification.",
        "No use of incorrect prescription/actual responses. Independently recompute prescribed key from task version and cross-check the recorded design key.",
        "A matched probe configuration needs both rules and different prescribed left/right keys. Summarize all record counts, criterion failures and within-person overlap; no scoring denominator is created.",
        "Detect lack of verified timing and any differences in earlier rule cue, depiction or anatomy that constrain conclusions."
    ],
    "source_roster_audit":roster,
    "files":sorted(items,key=lambda row:row["name"]),
    "decision":"An overlap is design support in the already cleaned release, not evidence on neural signals or proof of pixel identity. Main freeze untouched."
}
with Path("Position-Protocol.json").open("x") as f:
    json.dump(plan,f,indent=2)
    f.write("\n")
print(sha256(Path("Position-Protocol.json").read_bytes()).hexdigest(),len(items))
