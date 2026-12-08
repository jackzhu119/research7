"""Recount the sealed design messages and rederive behavioral condition codes."""
from collections import Counter
from hashlib import sha256
from io import BytesIO,TextIOWrapper
import csv
import json
from pathlib import Path
import re
from zipfile import ZipFile

from range_zip import RangeZip

POSITION={"TOP":0,"BOT":1,"LEFT":2,"RIGHT":3}


def read(path):
    return json.loads(Path(path).read_bytes())


def sha(data):
    return sha256(data).hexdigest()


def main():
    plan=read("Protocol.json")
    primary=read("Design-Readout.json")
    sealed=Path("Private-Marker-Ledger.json").read_bytes()
    assert sha(sealed)==primary["private_ledger_sha256"]
    receipt=read("Completion.json")
    assert receipt["output_sha256"]==sha(Path("Design-Readout.json").read_bytes())
    report=json.loads(sealed)
    expected=report["records"]
    raw=plan["raw_archive"]
    cases=Counter()
    behavior_cells=Counter()
    encode,search=Counter(),Counter()
    deltas=Counter()
    with ZipFile(RangeZip(raw["url"],raw["bytes"],None)) as archive:
        files={re.search(r"pp(\d\d)_",n).group(1):n for n in archive.namelist()
                if n.endswith(".csv") and "/be_raw/" in n and not n.startswith("__MACOSX/")}
        assert files.keys()==expected.keys()
        for person,name in sorted(files.items()):
            item=expected[person]
            data=archive.read(name)
            assert sha(data)==item["behavior_member_sha256"]
            rows=csv.reader(TextIOWrapper(BytesIO(data),encoding="utf-8-sig"),delimiter="\t")
            header=next(rows)
            assert header.count("tar_encodLoc")==header.count("tar_probeLoc")==1
            into,outof,prac,trig=map(header.index,("tar_encodLoc","tar_probeLoc","prac","basic_trig"))
            overall=[]
            design=[]
            invalid=0
            for row in rows:
                a,b=(row[k].upper().strip() for k in (into,outof))
                if a not in POSITION or b not in POSITION:
                    invalid+=1
                    continue
                expected_code=1+POSITION[a]+(POSITION[b]<<2)
                cases["same_raw_dictionary"]+=expected_code==int(row[trig])
                cases["unexpected_dictionary"]+=expected_code!=int(row[trig])
                overall.append(int(row[trig]))
                if row[prac].strip().lower()=="formal":
                    design.append(int(row[trig]))
            assert len(overall)==len(item["behavior_design_rows"])
            cases["invalid_design_rows"]+=invalid
            behavior_cells.update(design)
            e0=[]
            e1=[]
            for t,n in item["eye_design_messages"]:
                if n<50:
                    e0.append((t,n))
                else:
                    e1.append((t,n-50))
            c0=[n for _,n in e0]
            c1=[n for _,n in e1]
            encode.update(c0)
            search.update(c1)
            cases["eye_sequences_equal"]+=c0==c1
            cases["eye_and_behavior_all_equal"]+=c1==overall
            cases["eye_and_behavior_main_equal"]+=c1==design
            cases["complete_behavior_cells"]+=len(set(design))==16
            cases["complete_eye_cells"]+=len(set(c1))==16
            # Compare eligible encoding-to-search adjacency directly using message positions.
            m=item["eye_design_messages"]
            adjacent=[b[0]-a[0] for a,b in zip(m,m[1:]) if a[1]<50 and b[1]==a[1]+50]
            deltas.update(adjacent)
    assert behavior_cells=={int(k):v for k,v in primary["behavior_main_code_counts"].items()}
    assert encode=={int(k):v for k,v in primary["eye_encoding_code_counts"].items()}
    assert search=={int(k):v for k,v in primary["eye_search_code_counts"].items()}
    assert cases["eye_sequences_equal"]==primary["eye_to_behavior_order_checks"]["both_eye_trigger_orders_match_each_other"]
    assert cases["eye_and_behavior_all_equal"]==primary["eye_to_behavior_order_checks"]["eye_events_equal_all_behavior_rows_order"]
    assert cases["eye_and_behavior_main_equal"]==primary["eye_to_behavior_order_checks"]["eye_events_equal_only_experimental_rows_order"]
    assert cases["same_raw_dictionary"]==primary["behavior_code_checks"]["condition_code_agrees"]
    assert cases["unexpected_dictionary"]==primary["behavior_code_checks"]["condition_code_disagrees"]
    assert cases["complete_behavior_cells"]==primary["eye_to_behavior_order_checks"]["recordings_with_all_16_main_behavior_cells"]
    assert cases["complete_eye_cells"]==primary["eye_to_behavior_order_checks"]["recordings_with_all_16_eyelink_search_cells"]
    e=primary["eye_encoding_to_search_ms"]
    assert (sum(deltas.values()),min(deltas,default=None),max(deltas,default=None))==(e["pairs"],e["min"],e["max"])
    assert len(report["eeg_header_receipts"])==primary["eeg_people"]
    result={"primary_sha256":receipt["output_sha256"],"private_evidence_sha256":sha(sealed),
            "independent_counts":cases,"paired_eye_messages":sum(deltas.values()),
            "eye_digital_gap_ms":[min(deltas,default=None),max(deltas,default=None)],
            "main_behavior_design_events":sum(behavior_cells.values()),
            "eye_encoding_messages":sum(encode.values()),"eye_search_messages":sum(search.values())}
    output=Path("Independent-Verification.json")
    pending=output.with_suffix(".pending")
    pending.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    pending.replace(output)


if __name__=="__main__":
    main()
