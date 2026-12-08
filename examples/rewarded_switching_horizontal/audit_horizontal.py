"""Measure nominal horizontal support in the verified response-key configurations."""
from collections import Counter, defaultdict
from datetime import datetime, timezone
from hashlib import sha256
from io import BytesIO
from itertools import permutations
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile
import argparse
import csv
import json
import os

CATEGORIES = ("equal_x","same_side_different_x","opposite_side","one_midline")
ALLOWED_COLUMNS = (1,2,3,4,5,6,7,8,13,19,20)


def sha(data):
    return sha256(data).hexdigest()


def read(path, expected):
    raw = path.read_bytes()
    if sha(raw) != expected:
        raise ValueError("Known input fingerprint changed")
    return json.loads(raw)


def publish(path, payload):
    target = Path(path)
    tmp = target.with_suffix(".pending")
    tmp.write_text(json.dumps(payload,indent=2,sort_keys=True)+"\n")
    tmp.replace(target)


def time_now():
    return datetime.now(timezone.utc).isoformat()


def geometry(a,b):
    if a==b:
        return "equal_x"
    if a*b==0:
        return "one_midline"
    if a*b>0:
        return "same_side_different_x"
    return "opposite_side"


def setup(plan,intake,crosswalk):
    pins=plan["prerequisites"]
    check=read(crosswalk/"Crosswalk-Readout.json",pins["crosswalk_raw_sha256"])
    independent=read(crosswalk/"Independent-Verification.json",pins["crosswalk_independent_sha256"])
    clean=read(intake/"Position-Protocol.json",pins["cleaned_protocol_sha256"])
    assert independent["audit_sha256"]==pins["crosswalk_raw_sha256"]
    assert check["join_counts"]=={"exact_join":independent["counts"]["matched_exact_code"],
                                  "cleaned_no_matching_raw_label":independent["counts"]["without_raw_label"]}
    with urlopen(plan["acquisition_code_url"],timeout=30) as r:
        archive=r.read(9_000_000)
    if sha(archive)!=pins["experiment_zip_sha256"]:
        raise ValueError("Pinned acquisition code archive differs")
    with ZipFile(BytesIO(archive)) as z:
        disp=z.read("experiment/ablauf.pas")
    if sha(disp)!=pins["display_source_sha256"]:
        raise ValueError("Pinned display source differs")
    return independent,clean


def analyze(plan,intake,crosswalk):
    expected,receipt=setup(plan,intake,crosswalk)
    xpos={int(k):v for k,v in plan["position_horizontal_order"].items()}
    # Each position name denotes a different Y if the x coordinates coincide.
    assert sorted((a,b) for a in xpos for b in xpos if a<b and xpos[a]==xpos[b])==sorted(
        tuple(pair) for pair in plan["position_equal_horizontal_pairs"])
    geom_space=Counter(geometry(xpos[a],xpos[b]) for a,b in permutations(range(1,9),2))
    coverage={name:Counter() for name in CATEGORIES}
    covered_by_class={name:set() for name in CATEGORIES}
    strata=defaultdict(set)
    pairs=Counter()
    n_rows=0
    n_people=0
    missing_target=set(receipt["source_roster_audit"]["cleaned_only_keys"])
    for info in receipt["files"]:
        tag=info["name"].removesuffix("_trialinfo.csv")
        if tag in missing_target:
            continue
        raw=(intake/"position_source"/info["name"]).read_bytes()
        if len(raw)!=info["bytes"] or sha(raw)!=info["sha256"]:
            raise ValueError("A position table differs from the audited source")
        n_people+=1
        groups=defaultdict(set)
        for row in csv.reader(raw.decode("ascii").splitlines()):
            if not row:
                continue
            n_rows+=1
            person,block,ordinal,reward,rule,cue,target,distractor,key,cp,tp=(
                int(row[i-1]) for i in ALLOWED_COLUMNS)
            color,tilt=(distractor,target) if rule else (target,distractor)
            groups[(person,block,reward,cue,cp,tp,color,tilt)].add((rule,key))
        for group,labels in groups.items():
            person,_,_,_,cp,tp,*_=group
            plus={(1,1),(0,0)}<=labels
            minus={(1,0),(0,1)}<=labels
            if plus and minus:
                raise ValueError("Same condition has conflicting key assignments")
            if not(plus or minus):
                continue
            category=geometry(xpos[cp],xpos[tp])
            direction="tilt_right" if plus else "tilt_left"
            coverage[category][direction]+=1
            covered_by_class[category].add(person)
            strata[group[:6]].add(direction)
            if category=="equal_x":
                pairs["-".join(map(str,sorted((cp,tp))))]+=1
    assert n_people==expected["configuration_join_support"]["exact_join_same_block_opposite_key"]["people"]
    assert n_rows==expected["counts"]["matched_exact_code"]
    assert sum(sum(c.values()) for c in coverage.values())==expected["configuration_join_support"]["exact_join_same_block_opposite_key"]["configurations"]
    balance={name:Counter() for name in CATEGORIES}
    balanced_people={name:set() for name in CATEGORIES}
    for indices,signs in strata.items():
        person,_,_,_,cp,tp=indices
        category=geometry(xpos[cp],xpos[tp])
        if len(signs)==2:
            balanced_people[category].add(person)
            balance[category]["both_directions"]+=1
        else:
            balance[category]["only_"+next(iter(signs))]+=1
    rows={}
    for name in CATEGORIES:
        rows[name]={
            "nominal_ordered_position_pairs":geom_space[name],
            "configurations":sum(coverage[name].values()),
            "configurations_by_reversal_direction":{x:coverage[name][x] for x in ("tilt_right","tilt_left")},
            "people_with_configurations":len(covered_by_class[name]),
            "same_ordered_positions_strata":dict(balance[name]),
            "people_with_both_directions_in_a_stratum":len(balanced_people[name]),
        }
    return {"people":n_people,"source_rows":n_rows,"configuration_counts":rows,
            "equal_x_pair_counts":{k:pairs[k] for k in ("1-7","2-6","3-5")},
            "acquisition_geometry_source_verified":True}


def main():
    p=argparse.ArgumentParser()
    p.add_argument("prior_intake",type=Path)
    p.add_argument("crosswalk",type=Path)
    args=p.parse_args()
    protocol=Path("Protocol.json").read_bytes()
    receipt={"pid":os.getpid(),"boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
             "unix_start_ticks":Path("/proc/self/stat").read_text().rsplit(")",1)[1].split()[19],
             "phase":"running","started_utc":time_now(),"protocol_sha256":sha(protocol),
             "code_sha256":sha(Path(__file__).read_bytes())}
    publish("Execution.json",receipt)
    try:
        output=analyze(json.loads(protocol),args.prior_intake,args.crosswalk)
        publish("Geometry-Readout.json",output)
        completed={**receipt,"phase":"completed","completed_utc":time_now(),
                   "output_sha256":sha(Path("Geometry-Readout.json").read_bytes())}
        publish("Completion.json",completed)
        publish("Execution.json",completed)
    except Exception:
        publish("Execution.json",{**receipt,"phase":"failed","failed_utc":time_now()})
        raise


if __name__=="__main__":
    main()
