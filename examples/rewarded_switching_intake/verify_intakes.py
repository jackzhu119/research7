"""Independently check both audit summaries using CSV and SQL."""

from collections import Counter
from hashlib import sha256
from io import StringIO
import csv
import json
from pathlib import Path
import sqlite3
from statistics import median


def as_json(path):
    return json.loads(Path(path).read_bytes())


def digest(raw):
    return sha256(raw).hexdigest()


def verify_native():
    raw = as_json("Native-Readout.json")
    sources = list(Path("source").glob("*.vmrk"))
    assert len(sources) == raw["native_triplets"]
    stage_totals = Counter({"star":0,"rule":0,"probe":0})
    gaps = Counter()
    for path in sources:
        raw_marks = path.read_bytes()
        header = path.with_suffix(".vhdr").read_bytes()
        assert [digest(header),digest(raw_marks)] in raw["native_metadata_sha256_pairs_sorted"]
        times = {"rule":[],"probe":[]}
        for row in csv.reader(StringIO(raw_marks.decode("cp1252"))):
            if not row or not row[0].startswith("Mk") or row[0].split("=")[-1]!="Stimulus":
                continue
            stimulus = row[1].removeprefix("S").strip()
            if not stimulus.isdecimal():
                continue
            code = int(stimulus)
            if 1<=code<=32:
                stage_totals["star"] += 1
            for stage, offset in (("rule",40),("probe",80)):
                if 1<=code-offset<=32:
                    stage_totals[stage] += 1
                    times[stage].append((code-offset,int(row[2])))
        assert [k for k,t in times["rule"]] == [k for k,t in times["probe"]]
        gaps.update(b-a for (_,a),(_,b) in zip(times["rule"],times["probe"]))
    assert stage_totals == raw["stage_totals"]
    assert min(gaps) == raw["rule_probe_digital_interval_samples"]["min"]
    assert max(gaps) == raw["rule_probe_digital_interval_samples"]["max"]
    assert sum(gaps.values()) == raw["rule_probe_digital_interval_samples"]["pairs"]
    return {"stage_totals":stage_totals,"digital_marker_gap_samples":gaps}


def verify_positions():
    manifest = as_json("Position-Protocol.json")
    reference = as_json("Position-Readout.json")
    conn = sqlite3.connect(":memory:")
    conn.execute("create table trial (p integer, b integer, reward integer, rule integer, cue integer,"
                 " color integer, tilt integer, key integer, cp integer, tp integer)")
    attached = Path("position_source")
    for entry in manifest["files"]:
        raw = (attached/entry["name"]).read_bytes()
        assert digest(raw)==entry["sha256"]
        inputs = []
        for line in raw.splitlines():
            row = line.split(b",")
            if row:
                p,b,reward,rule,cue,t,d,key,cp,tp = [int(row[i]) for i in [0,1,3,4,5,6,7,12,18,19]]
                inputs.append((p,b,reward,rule,cue,d if rule else t,t if rule else d,key,cp,tp))
        conn.executemany("insert into trial values (?,?,?,?,?,?,?,?,?,?)",inputs)
    n = conn.execute("select count(*) from trial").fetchone()[0]
    assert n == reference["coverage"]["rows"]["total"]
    counts = {}
    for name, additions in (("same_recording_opposite_key_groups",""),("same_block_opposite_key_groups","b, ")):
        result = conn.execute(
            f"select p, count(*) from (select p from trial group by p, {additions}reward, cue, color, tilt, cp, tp"
            " having (min(case when rule=0 then key end) = 0 and max(case when rule=1 then key end) = 1)"
            " or (max(case when rule=0 then key end) = 1 and min(case when rule=1 then key end) = 0))"
            " group by p").fetchall()
        person = {p:0 for p, in conn.execute("select distinct p from trial")}
        person.update(result)
        n_groups = list(person.values())
        counts[name] = {"total":sum(n_groups),"min":min(n_groups),"median":median(n_groups),
                        "max":max(n_groups),"records_with_nonzero":sum(x>0 for x in n_groups)}
        assert counts[name] == reference["coverage"][name]
    return {"rows":n,"matched_configuration_counts":counts}


def main():
    outputs = {
        "native_output_sha256":digest(Path("Native-Readout.json").read_bytes()),
        "position_output_sha256":digest(Path("Position-Readout.json").read_bytes()),
        "native":verify_native(),"position":verify_positions(),
    }
    for receipt, field in (("Completion.json","native_output_sha256"),("Position-Completion.json","position_output_sha256")):
        assert as_json(receipt)["output_sha256"] == outputs[field]
    destination = Path("Independent-Verification.json")
    staging = destination.with_suffix(".pending")
    staging.write_text(json.dumps(outputs,indent=2,sort_keys=True)+"\n")
    staging.replace(destination)


if __name__ == "__main__":
    main()
