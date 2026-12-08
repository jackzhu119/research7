"""Recount design coverage from independent positional byte parsing."""
from collections import Counter
from fractions import Fraction
from hashlib import sha1,sha256
import json
from pathlib import Path
import sqlite3
from tarfile import open as tar_open

CODES={b"111",b"112",b"121",b"122",b"211",b"212",b"221",b"222"}


def main():
    summary_path=Path("Design-Readout.json")
    summary_raw=summary_path.read_bytes()
    summary=json.loads(summary_raw)
    fingerprint=sha256(summary_raw).hexdigest()
    manifest=json.loads(Path("Verified-Tree.json").read_bytes())
    completion=json.loads(Path("Completion.json").read_bytes())
    assert completion["output_sha256"]==fingerprint
    assert sha256(Path("Verified-Metadata-Archive.tar.gz").read_bytes()).hexdigest()==summary["metadata_archive_sha256"]
    assert sha256(Path("Verified-Tree.json").read_bytes()).hexdigest()==summary["git_tree_response_sha256"]
    entries={obj["path"]:obj for obj in manifest["tree"]}
    assert manifest["truncated"] is False
    assert len([obj for obj in entries.values() if obj["path"].endswith("_eeg.set") and obj["mode"]=="120000"])==summary["participant_ids"]
    conn=sqlite3.connect(":memory:")
    conn.execute("create table design (recording text, packed text)")
    all_tables=set()
    residual=Counter()
    with tar_open("Verified-Metadata-Archive.tar.gz","r:gz") as archive:
        for path in archive.getmembers():
            name=path.name.split("/",1)[-1]
            if not name.endswith("_events.tsv"):
                continue
            tar=archive.extractfile(path).read()
            assert sha1(f"blob {len(tar)}".encode()+b"\0"+tar).hexdigest()==entries[name]["sha"]
            tag=name.split("/",1)[0]
            assert tag not in all_tables
            all_tables.add(tag)
            first,*lines=tar.splitlines()
            assert first.rstrip()==b"onset\tduration\tsample\tvalue"
            row_values=[]
            for row in lines:
                fields=row.split(b"\t")
                if fields[-1] not in CODES:
                    continue
                onset,_,sample,cat=fields
                residual[str(Fraction(sample.decode())-int(Fraction(onset.decode())*500+Fraction(1,2)))]+=1
                row_values.append((tag,cat.decode("ascii")))
            conn.executemany("insert into design values (?,?)",row_values)
    counts=dict(conn.execute("select packed,count(*) from design group by packed"))
    counts_per_recording=Counter(i for _,i in conn.execute("select recording,count(distinct packed) from design group by recording"))
    table_total=conn.execute("select count(*) from design").fetchone()[0]
    saw_colors=Counter()
    largest=Fraction(0)
    for a,b,c,d in conn.execute("""
       select sum(case when substr(packed,2,2)='11' then 1 else 0 end),
              sum(case when substr(packed,2,2)='12' then 1 else 0 end),
              sum(case when substr(packed,2,2)='21' then 1 else 0 end),
              sum(case when substr(packed,2,2)='22' then 1 else 0 end)
       from design group by recording,substr(packed,1,1)
    """):
        if min(a,b,c,d)>0:
            saw_colors["full_color_blocks"]+=1
            saw_colors["exactly_independent_color_blocks"]+=a*d==b*c
            largest=max(largest,abs(Fraction(a,a+b)-Fraction(c,c+d)))
    assert table_total==summary["recognized_event_count"]
    assert counts==summary["stimulus_code_counts"]
    assert {str(k):v for k,v in counts_per_recording.items()}==summary["records_by_number_of_codes"]
    assert len(all_tables)==summary["hardware_coverage"]["native_event_tables"]
    assert residual==summary["sample_minus_rounded_onset_in_samples"]
    assert {**saw_colors,"max_absolute_gap_report_imbalance_between_hemifields":float(largest)}==summary["per_color_crossing"]
    result={"summary_sha256":fingerprint,"native_tables":len(all_tables),"design_events":table_total,
            "records_by_number_of_codes":counts_per_recording,"per_color_crossing":saw_colors,
            "max_absolute_gap_imbalance_exact_fraction":str(largest),"sample_field_consistency":residual}
    p=Path("Independent-Verification.json")
    tmp=p.with_suffix(".pending")
    tmp.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    tmp.replace(p)


if __name__=="__main__":
    main()
