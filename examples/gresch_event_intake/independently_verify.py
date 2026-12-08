"""Verify source-cell cartesian coverage and epoch metadata counts via SQL."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sqlite3


def read(p):
    return json.loads(Path(p).read_bytes())


def digest(b):
    return sha256(b).hexdigest()


def main():
    output=Path("Event-Readout.json").read_bytes()
    primary=json.loads(output)
    complete=read("Completion.json")
    assert digest(output)==complete["output_sha256"]
    source=Path("Private-Evidence.json").read_bytes()
    assert digest(source)==primary["private_evidence_sha256"]
    rows=json.loads(source)
    conn=sqlite3.connect(":memory:")
    conn.execute("create table design (recording text, block int,trial int,c int,space text,finger text,"                 "interference text,code int)")
    conn.execute("create table epoch (recording text,idx int,code int)")
    notes=Counter()
    for subject,item in rows["records"].items():
        rows0=[(subject,*v) for v in item["design_trials"]]
        conn.executemany("insert into design values(?,?,?,?,?,?,?,?)",rows0)
        conn.executemany("insert into epoch values(?,?,?)",[(subject,r[0],r[2]) for r in item["retrocue_events"]])
        notes["response_epoch_rows"]+=item["interference_metadata"]["event_rows"]
    expected_code_mismatch=conn.execute("""
        select count(*) from design where
        code != c + 20*(space='left') + 10*(finger='left') + 40*(c!=1 and interference='left')
    """).fetchone()[0]
    duplicate_keys=conn.execute("""
        select coalesce(sum(n-1),0) from
          (select count(*) n from design group by recording,block,trial having count(*)>1)
    """).fetchone()[0]
    full=conn.execute("""
        select c,count(*) from
        (select c,recording,count(distinct space||':'||finger) n from design group by c,recording)
        where n=4 group by c order by c
    """).fetchall()
    active_equal=conn.execute("""
        select c,count(*) from (
          select c,recording from (
            select c,recording,space,finger,interference,count(*) n from design where c!=1
            group by c,recording,space,finger,interference
          ) group by c,recording having count(*)=8 and min(n)=max(n)
        ) group by c order by c
    """).fetchall()
    blank_exact=conn.execute("""
        select count(*) from (
          select recording from (
            select recording,space,finger,count(*) n from design where c=1
            group by recording,space,finger
          ) group by recording having count(*)=4 and min(n)=54 and max(n)=54
        )
    """).fetchone()[0]
    status=conn.execute("""
        select count(*) from epoch e where not exists
          (select 1 from design d where e.recording=d.recording and e.code=d.code)
    """).fetchone()[0]
    retro_full=conn.execute("""
        select c,count(*) from (
          select recording,code%10 c,count(distinct (code%40-code%10)/10) n
          from epoch group by recording,c
        ) where n=4 group by c order by c
    """).fetchall()
    assert {str(a):b for a,b in retro_full}==primary["full_retrocue_four_cells_people_by_condition"]
    set_differences=conn.execute("""
        select count(*) from (
          select distinct d.recording,d.code from design d
          except select distinct e.recording,e.code from epoch e
        )
    """).fetchone()[0]
    assert set_differences==0
    epoch_codes={str(code):n for code,n in conn.execute("select code,count(*) from epoch group by code")}
    assert epoch_codes==primary["fif_retrocue_code_counts"]
    assert {str(a):b for a,b in full}==primary["full_behavior_four_cells_people_by_condition"]
    assert expected_code_mismatch==primary["behavior_and_epoch_eligibility_notes"]["retrocue_design_code_disagreement"]
    assert duplicate_keys==primary["behavior_and_epoch_eligibility_notes"]["duplicate_block_trial_key"]
    assert status==primary["behavior_and_epoch_eligibility_notes"]["retrocue_codes_absent_from_behavior"]
    n_design=conn.execute("select count(*) from design").fetchone()[0]
    assert n_design==primary["counts_by_role"]["behavior"]
    assert sum(epoch_codes.values())==primary["counts_by_role"]["retrocue"]
    assert notes["response_epoch_rows"]==primary["counts_by_role"]["interference"]
    extra={"analysis_sha256":digest(output),"evidence_sha256":digest(source),
           "design_rows":n_design,"retrocue_epoch_rows":sum(epoch_codes.values()),
           "interference_epoch_rows":notes["response_epoch_rows"],
           "code_formula_mismatches":expected_code_mismatch,"duplicates":duplicate_keys,
           "unknown_retrocue_code_rows":status,"behavior_full_crossing_people_by_condition":dict(full),
           "retrocue_full_crossing_people_by_condition":dict(retro_full),
           "active_conditions_with_eight_equally_repeated_cells_by_condition":dict(active_equal),
           "blank_people_with_54_per_four_cells":blank_exact}
    p=Path("Independent-Verification.json")
    tmp=p.with_suffix(".pending")
    tmp.write_text(json.dumps(extra,indent=2,sort_keys=True)+"\n")
    tmp.replace(p)


if __name__ == "__main__":
    main()
