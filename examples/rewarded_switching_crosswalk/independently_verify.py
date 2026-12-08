"""Recount join support with CSV parsing, author-code bit arithmetic and SQL."""
from collections import Counter
import csv
from hashlib import sha256
import json
from pathlib import Path
import sqlite3
import sys


def uncoded_code(row):
    raw = row[1].lstrip("S ")
    return int(raw) if row[0].endswith("=Stimulus") and raw.isdecimal() else None


def raw_trials(directory, person):
    filename = directory/"source"/(person+".vmrk")
    plot = list(csv.reader(filename.read_text(encoding="cp1252").splitlines()))
    events = [(uncoded_code(row),int(row[2])) for row in plot
              if len(row)>=3 and uncoded_code(row) is not None]
    if person=="VP30":
        assert [row[0] for row in plot if len(row)>=3 and uncoded_code(row)==121][1]=="Mk36=Stimulus"
        starts=[j for j,(c,_) in enumerate(events) if c==121]
        events=events[starts[1]:]
    anchor = [(1,0)] if person=="VP13" else []
    anchor += [(code-120,index) for index,(code,_) in enumerate(events) if 120<=code<=130]
    cues=[(c-40,s,k) for k,(c,s) in enumerate(events) if 40<=c<=72]
    probes=[(c-80,s) for c,s in events if 80<=c<=112]
    assert len(cues)==len(probes)
    assert [c for c,_,_ in cues]==[c for c,_ in probes]
    result={}
    for n,((code,cue,row_number),(_,probe)) in enumerate(zip(cues,probes),1):
        b=[b for b,k in anchor if k<=row_number]
        assert b and probe>cue
        result[n]=(b[-1],code,probe-cue)
    return result


def key_and_condition(tokens):
    i,b,n,reward,tilt,cue,target,other,key,cp,tp=tokens
    number=1+sum((1-v)*w for v,w in zip((reward,tilt,cue,target,other),(16,8,4,2,1)))
    return b,n,number,key,cp,tp


def main():
    prior=Path(sys.argv[1])
    plan=json.loads((prior/"Position-Protocol.json").read_bytes())
    audit=Path("Crosswalk-Readout.json").read_bytes()
    summary=json.loads(audit)
    assert json.loads(Path("Completion.json").read_bytes())["output_sha256"]==sha256(audit).hexdigest()
    conn=sqlite3.connect(":memory:")
    conn.execute("create table design(person TEXT,block INTEGER,reward INTEGER,cue INTEGER,color INTEGER,"
                 "tilt INTEGER,cp INTEGER,tp INTEGER,task INTEGER,k INTEGER,joined INTEGER)")
    total=Counter()
    interval=Counter()
    for item in plan["files"]:
        tag=item["name"].removesuffix("_trialinfo.csv")
        rawfile=(prior/"position_source"/item["name"]).read_bytes()
        assert sha256(rawfile).hexdigest()==item["sha256"]
        native=(prior/"source"/(tag+".vmrk")).is_file()
        observed=raw_trials(prior,tag) if native else {}
        total["raw_numbered_cues"]+=len(observed)
        total["raw_zerocoded_cues"]+=sum(code==0 for _,code,_ in observed.values())
        args=[]
        for line in rawfile.splitlines():
            if not line:
                continue
            cols=line.split(b",")
            values=[int(cols[x]) for x in (0,1,2,3,4,5,6,7,12,18,19)]
            person,block,trial,reward,rule,cue,target,other,key,cp,tp=values
            block,trial,code,key,cp,tp=key_and_condition(values)
            match=observed.get(trial)
            joined=match is not None and match[:2]==(block,code)
            total["matched_exact_code"]+=joined
            total["without_raw_label"]+=not native
            total["shared_but_code_not_matched"]+=native and not joined
            if joined:
                interval[match[2]]+=1
            color,tilt=(other,target) if rule else (target,other)
            args.append((tag,block,reward,cue,color,tilt,cp,tp,rule,key,int(joined)))
        conn.executemany("insert into design values (?,?,?,?,?,?,?,?,?,?,?)",args)
    counts={}
    for field,scope in (("all_cleaned_same_block_opposite_key","1=1"),("exact_join_same_block_opposite_key","joined=1")):
        n,people=conn.execute(
            f"select count(*),count(distinct person) from (select person from design where {scope}"
            " group by person,block,reward,cue,color,tilt,cp,tp"
            " having (min(case when task=0 then k end)=0 and max(case when task=1 then k end)=1)"
            " or (max(case when task=0 then k end)=1 and min(case when task=1 then k end)=0))").fetchone()
        assert n==summary["design_support"][field]
        counts[field]={"configurations":n,"people":people}
    assert total["matched_exact_code"]==summary["join_counts"]["exact_join"]
    assert total["without_raw_label"]==summary["join_counts"]["cleaned_no_matching_raw_label"]
    assert total["shared_but_code_not_matched"]==0
    assert total["raw_numbered_cues"]==summary["raw_source_cue_diagnostics"]["numbered_cues_including_zero"]
    assert total["raw_zerocoded_cues"]==summary["raw_source_cue_diagnostics"]["zerocoded_cues"]
    assert {str(k):v for k,v in interval.items()}==summary["native_intervals_samples"]["frequencies"]
    result={"audit_sha256":sha256(audit).hexdigest(),"counts":total,"configuration_join_support":counts,
            "intervals_samples":interval}
    p=Path("Independent-Verification.json")
    tmp=p.with_suffix(".pending")
    tmp.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    tmp.replace(p)


if __name__=="__main__":
    main()
