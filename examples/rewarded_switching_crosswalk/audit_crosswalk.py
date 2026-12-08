"""Verify raw-to-cleaned design lineage using the author's ordinal clock."""
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import re
from urllib.request import urlopen

import openpyxl
from io import BytesIO

EVENT = re.compile(rb"^Mk(\d+)=Stimulus,S\s*(\d+),(\d+),",re.M)
DESIGN_COLS = (1,2,3,4,5,6,7,8,13,19,20)


def digest(data):
    return sha256(data).hexdigest()


def load(path, expected=None):
    raw = Path(path).read_bytes()
    if expected is not None and digest(raw)!=expected:
        raise ValueError("A sealed input differs from its recorded digest")
    return json.loads(raw)


def save(path,data):
    dest = Path(path)
    temporary = dest.with_suffix(".pending")
    temporary.write_text(json.dumps(data,indent=2,sort_keys=True)+"\n")
    temporary.replace(dest)


def now():
    return datetime.now(timezone.utc).isoformat()


def verified_workbook(path, expected):
    raw=Path(path).read_bytes()
    if digest(raw)!=expected:
        raise ValueError("Changed author workbook")
    book=openpyxl.load_workbook(BytesIO(raw),read_only=True,data_only=True)
    table={}
    for row in book.active.values:
        if type(row[0]) is not int:
            continue
        code,reward,task,variant,target,distractor = row[:6]
        table[code] = (int(reward==1),int(task==1),int(variant==1),int(target==1),int(distractor==1))
    assert len(table)==32 and len(set(table.values()))==32
    return table


def check_author(plan):
    result={}
    for name in ("author_preprocessing","author_event_coding"):
        identity=plan["sources"][name]
        with urlopen(identity["url"],timeout=20) as r:
            raw=r.read(100_001)
        if digest(raw)!=identity["sha256"]:
            raise ValueError("Pinned author code differs")
        result[name]=identity["sha256"]
    return result


def rule_key(person, is_tilt, feature):
    version = 1 if person==8 else person%8 or 8
    if is_tilt:
        return 1-feature
    red_key = int(version in (1,2,5,6))
    return red_key if feature else 1-red_key


def marker_trials(raw,tag):
    entries=[tuple(map(int,t)) for t in EVENT.findall(raw)]
    if tag=="VP13":
        block=1
        if any(k==121 for _,k,_ in entries):
            raise ValueError("Unexpected real formerly missing block start")
    else:
        block=None
    repair={}
    if tag=="VP30":
        anchors=[i for i,e in enumerate(entries) if e[1]==121]
        if len(anchors)!=2:
            raise ValueError("Cannot establish documented restart uniquely")
        anchor=anchors[1]
        marker,_,sample=entries[anchor]
        repair={"restart_native_marker_id":marker,"restart_stimulus_ordinal_1based":anchor+1,
                "discarded_raw_stimulus_entries":anchor}
        if anchor+1!=36 and marker!=36:
            raise ValueError("Author event 36 does not agree with either native index")
        entries=entries[anchor:]
    if tag=="VP13":
        repair={"missing_block_1_context_reconstructed":True,"native_sample_unchanged":True}
    count = Counter()
    ordinal = 0
    by_ordinal = {}
    pending = None
    for marker,code,sample in entries:
        if 120<=code<=130:
            block=code-120
        if 40<=code<=72:
            ordinal+=1
            count["numbered_cues_including_zero"]+=1
            count["zerocoded_cues"] += code==40
            count["cues_without_block"] += block is None
            if pending is not None:
                count["cue_without_probe"]+=1
            pending=ordinal
            by_ordinal[ordinal]=[block,code-40,sample,None,None]
        elif 80<=code<=112:
            if pending is None:
                count["probe_without_cue"]+=1
                continue
            trial=by_ordinal[pending]
            trial[3:] = [code-80,sample]
            count["cue_probe_condition_disagreement"] += trial[1]!=code-80
            pending=None
    count["cue_without_probe"]+=pending is not None
    return by_ordinal,count,repair


def read_clean(data,tag):
    reader=csv.reader(data.decode("ascii").splitlines())
    rows=[]
    person=int(tag[2:])
    seen=set()
    for row in reader:
        if not row:
            continue
        if len(row)!=23:
            raise ValueError("Cleaned table no longer matches documented columns")
        record=tuple(int(row[i-1]) for i in DESIGN_COLS)
        i,b,n,r,t,c,a,d,k,p,q=record
        if i!=person or (b,n) in seen:
            raise ValueError("Duplicate or incompatible cleaned identity")
        seen.add((b,n))
        rows.append(record)
    return rows


def add_group(groups,row):
    _,b,_,r,t,c,a,d,k,p,q=row
    color,tilt=(d,a) if t else (a,d)
    groups[(b,r,c,color,tilt,p,q)].add((t,k))


def count_groups(groups):
    return sum(({(1,0),(0,1)}<=s or {(1,1),(0,0)}<=s) for s in groups.values())


def match(row,trials,codebook):
    i,b,n,r,t,c,a,d,key,p,q=row
    marker=trials.get(n)
    if marker is None:
        return "missing_native_cue_ordinal"
    block,code,cue,probe_code,probe=marker
    if block!=b:
        return "block_disagreement"
    if code==0:
        return "zero_code_cleaned_row"
    if codebook[code]!=(r,t,c,a,d):
        return "condition_disagreement"
    if key!=rule_key(i,t,a):
        return "prescribed_key_disagreement"
    if probe_code!=code or probe<=cue:
        return "probe_link_disagreement"
    if not(1<=p<=8 and 1<=q<=8 and p!=q):
        return "invalid_probe_coordinates"
    return "exact_join"


def audit(root,plan):
    raw_result=load(root/"Native-Readout.json",plan["prior_native_audit_sha256"])
    load(root/"Position-Readout.json",plan["prior_position_audit_sha256"])
    pos_plan=load(root/"Position-Protocol.json",plan["prior_position_protocol_sha256"])
    author=check_author(pos_plan)
    book=verified_workbook(root/"source/trigger.xlsx",raw_result["verified_workbook_sha256"])
    roster=pos_plan["source_roster_audit"]
    by_tag={s["name"].removesuffix("_trialinfo.csv"):s for s in pos_plan["files"]}
    source_keys={p.stem for p in (root/"source").glob("*.vmrk")}
    assert len(source_keys)==roster["raw_keys"] and len(by_tag)==roster["cleaned_keys"]
    shared=source_keys & set(by_tag)
    assert len(shared)==roster["shared_keys"]
    joins=Counter()
    symptoms=Counter()
    gaps=Counter()
    configurations=Counter()
    repairs={}
    for tag,spec in sorted(by_tag.items()):
        raw_clean=(root/"position_source"/spec["name"]).read_bytes()
        if len(raw_clean)!=spec["bytes"] or digest(raw_clean)!=spec["sha256"]:
            raise ValueError("Changed cleaned row source")
        clean=read_clean(raw_clean,tag)
        total_sets,exact_sets=defaultdict(set),defaultdict(set)
        for row in clean:
            add_group(total_sets,row)
        configurations["all_cleaned_same_block_opposite_key"] += count_groups(total_sets)
        if tag not in source_keys:
            joins["cleaned_no_matching_raw_label"]+=len(clean)
            continue
        configurations["shared_label_same_block_opposite_key"] += count_groups(total_sets)
        cache=root/"source"
        raw=(cache/(tag+".vmrk")).read_bytes()
        header=(cache/(tag+".vhdr")).read_bytes()
        if [digest(header),digest(raw)] not in raw_result["native_metadata_sha256_pairs_sorted"]:
            raise ValueError("Native metadata sealing failed")
        trial,count,repair=marker_trials(raw,tag)
        if repair:
            repairs[tag]=repair
        symptoms.update(count)
        for row in clean:
            status=match(row,trial,book)
            joins[status]+=1
            if status=="exact_join":
                add_group(exact_sets,row)
                indexed=trial[row[2]]
                gaps[indexed[4]-indexed[2]]+=1
        configurations["exact_join_same_block_opposite_key"]+=count_groups(exact_sets)
    return {"roster":roster,"author_code_sha256":author,"join_counts":joins,"raw_source_cue_diagnostics":symptoms,
            "native_intervals_samples":{"min":min(gaps,default=None),"max":max(gaps,default=None),
                                        "frequencies":gaps},"design_support":configurations,"source_repairs":repairs}


def main():
    protocol=Path("Protocol.json").read_bytes()
    start={"pid":os.getpid(),"boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
           "unix_start_ticks":Path("/proc/self/stat").read_text().rsplit(")",1)[1].split()[19],
           "phase":"running","started_utc":now(),"protocol_sha256":digest(protocol),
           "code_sha256":digest(Path(__file__).read_bytes())}
    save("Execution.json",start)
    try:
        import argparse
        cli=argparse.ArgumentParser()
        cli.add_argument("prior_source",type=Path)
        args=cli.parse_args()
        save("Crosswalk-Readout.json",audit(args.prior_source,json.loads(protocol)))
        completion={**start,"phase":"completed","completed_utc":now(),
                    "output_sha256":digest(Path("Crosswalk-Readout.json").read_bytes())}
        save("Completion.json",completion)
        save("Execution.json",completion)
    except Exception:
        save("Execution.json",{**start,"phase":"failed","failed_utc":now()})
        raise


if __name__=="__main__":
    main()
