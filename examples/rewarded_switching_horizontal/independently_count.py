"""Independent SQL join for key reversal and matched display geometry."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sqlite3
import sys


def sha(raw):
    return sha256(raw).hexdigest()


def main():
    intake=Path(sys.argv[1])
    manifest_raw=(intake/"Position-Protocol.json").read_bytes()
    law=json.loads(Path("Protocol.json").read_bytes())
    assert sha(manifest_raw)==law["prerequisites"]["cleaned_protocol_sha256"]
    manifest=json.loads(manifest_raw)
    expected_raw=Path("Geometry-Readout.json").read_bytes()
    expected=json.loads(expected_raw)
    completion=json.loads(Path("Completion.json").read_bytes())
    assert completion["output_sha256"]==sha(expected_raw)
    conn=sqlite3.connect(":memory:")
    conn.execute("create table trials (p int,b int,r int,c int,color int,tilt int,cp int,tp int,t int,k int)")
    total=0
    absence=set(manifest["source_roster_audit"]["cleaned_only_keys"])
    for f in manifest["files"]:
        tag=f["name"].removesuffix("_trialinfo.csv")
        if tag in absence:
            continue
        raw=(intake/"position_source"/f["name"]).read_bytes()
        assert sha(raw)==f["sha256"]
        data=[]
        for line in raw.splitlines():
            if not line:
                continue
            cols=line.split(b",")
            p,b,r,t,c,a,d,k,cp,tp=[int(cols[i]) for i in (0,1,3,4,5,6,7,12,18,19)]
            data.append((p,b,r,c,d if t else a,a if t else d,cp,tp,t,k))
        total+=len(data)
        conn.executemany("insert into trials values (?,?,?,?,?,?,?,?,?,?)",data)
    conn.execute("create index event_lookup on trials(p,b,r,c,color,tilt,cp,tp,t,k)")
    configurations=conn.execute("""
       select distinct a.p,a.b,a.r,a.c,a.color,a.tilt,a.cp,a.tp,a.k
       from trials a inner join trials b
       on (a.p,a.b,a.r,a.c,a.color,a.tilt,a.cp,a.tp)=(b.p,b.b,b.r,b.c,b.color,b.tilt,b.cp,b.tp)
       where a.t=1 and b.t=0 and a.k != b.k
    """).fetchall()
    rows=[]
    for p,b,r,c,color,tilt,cp,tp,direction in configurations:
        pair={cp,tp}
        left={3,4,5}
        right={1,7,8}
        if pair in ({1,7},{2,6},{3,5}):
            label="equal_x"
        elif pair<=left or pair<=right:
            label="same_side_different_x"
        elif pair&{2,6}:
            label="one_midline"
        else:
            label="opposite_side"
        rows.append((label,p,b,r,c,cp,tp,direction))
    conn.execute("create table groups (label text,p int,b int,r int,c int,cp int,tp int,d int)")
    conn.executemany("insert into groups values (?,?,?,?,?,?,?,?)",rows)
    reverse={}
    category=Counter(row[0] for row in rows)
    for label, number in category.items():
        registered=expected["configuration_counts"][label]
        assert number==registered["configurations"]
        directions=conn.execute("select d, count(*) from groups where label=? group by d",(label,)).fetchall()
        for direction,count in directions:
            assert count==registered["configurations_by_reversal_direction"]["tilt_right" if direction else "tilt_left"]
        groups,people=conn.execute("""
          select count(*),count(distinct p) from
          (select p,b,r,c,cp,tp from groups where label=?
          group by p,b,r,c,cp,tp having min(d)=0 and max(d)=1)
        """,(label,)).fetchone()
        assert groups==registered["same_ordered_positions_strata"].get("both_directions",0)
        assert people==registered["people_with_both_directions_in_a_stratum"]
        reverse[label]={"strata":groups,"people":people}
    assert total==expected["source_rows"]
    output={"original_audit_sha256":sha(expected_raw),"checked_rows":total,
            "configuration_counts":category,"bidirectional_strata":reverse}
    path=Path("Independent-Verification.json")
    pending=path.with_suffix(".pending")
    pending.write_text(json.dumps(output,indent=2,sort_keys=True)+"\n")
    pending.replace(path)


if __name__=="__main__":
    main()
