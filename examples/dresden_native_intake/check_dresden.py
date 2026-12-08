"""Independently recount task-event cells without using signal or performance data."""

from collections import Counter
import csv
from hashlib import sha256
from io import StringIO
import json
from pathlib import Path
from zipfile import ZipFile

EVENT_CODES = {str(k) for k in range(11, 19)}


def header(data):
    fields = {}
    channel_lines = 0
    for line in data.decode("cp1252").splitlines():
        if line.startswith("[") and line.endswith("]"):
            section = line[1:-1]
        elif "=" in line:
            field,value = line.split("=",1)
            if section == "Common Infos":
                fields[field] = value
            if section == "Channel Infos" and field.startswith("Ch"):
                channel_lines += 1
    assert channel_lines == int(fields["NumberOfChannels"])
    return int(fields["SamplingInterval"]), channel_lines


def eeg_codes(data):
    stim = []
    segment_count = 0
    for row in csv.reader(StringIO(data.decode("cp1252"))):
        if not row or not row[0].startswith("Mk"):
            continue
        kind = row[0].partition("=")[2]
        segment_count += kind == "New Segment"
        if kind == "Stimulus" and len(row) >= 3:
            number = row[1].removeprefix("S").strip()
            if number in EVENT_CODES:
                stim.append(number)
    return stim, segment_count


def log_codes(data):
    csv_input = StringIO(data.decode("latin1"))
    return [record[3] for record in csv.reader(csv_input,delimiter="\t")
            if len(record) >= 4 and record[2] == "Picture" and record[3] in EVENT_CODES]


def main():
    cache = Path("source")
    audit = Path("Native-Audit.json").read_bytes()
    data = json.loads(audit)
    report = json.loads(Path("Completion.json").read_bytes())
    assert sha256(audit).hexdigest() == report["output_sha256"]
    reports = Counter()
    counts = {k:Counter() for k in ("eeg","behavior")}
    profiles = Counter()
    native = {p.stem for p in cache.glob("*.vmrk")}
    with ZipFile(cache / "behavior.zip") as source:
        logs = {Path(name).name.split("00-",1)[1].split("_",1)[0]:name
                for name in source.namelist() if name.lower().endswith(".log")}
        for tag in sorted(native):
            recording = (cache/(tag+".vmrk")).read_bytes()
            montage = (cache/(tag+".vhdr")).read_bytes()
            assert [sha256(recording).hexdigest(),sha256(montage).hexdigest()] in data["marker_header_sha256_pairs_sorted"]
            events,segments = eeg_codes(recording)
            profiles[(*header(montage),segments)] += 1
            if tag not in logs:
                reports["unmatched"] += 1
                continue
            name = logs[tag]
            if "_v3" not in name.lower():
                reports["non_v3"] += 1
                continue
            behavior = source.read(name)
            assert sha256(behavior).hexdigest() in data["behavior_sha256_sorted"]
            instructions = log_codes(behavior)
            counts["eeg"].update(events)
            counts["behavior"].update(instructions)
            reports["v3"] += 1
            reports["eeg_all_cells"] += set(events) == EVENT_CODES
            reports["behavior_all_cells"] += set(instructions) == EVENT_CODES
            reports["sequence_equal"] += events == instructions
            reports["length_equal"] += len(events) == len(instructions)
            reports["counts_equal"] += Counter(instructions) == Counter(events)
    assert len(native) == data["all_native_triplets"]
    assert counts == data["v3_trial_code_counts"]
    assert reports["sequence_equal"] == data["v3_full_order_agreement"]["exact_code_order"]
    assert reports["eeg_all_cells"] == data["v3_participants_with_all_eight_codes"]["eeg"]
    assert reports["behavior_all_cells"] == data["v3_participants_with_all_eight_codes"]["behavior"]
    assert reports["counts_equal"] == data["v3_full_order_agreement"]["equal_cell_counts"]
    assert reports["length_equal"] == data["v3_full_order_agreement"]["equal_count"]
    assert profiles == {(x["sampling_interval_us"],x["n_channels"],x["segments"]):x["files"]
                        for x in data["header_profile_counts"]}
    out = {"main_audit_sha256":report["output_sha256"],"independent_recount":reports,
           "aggregate_cell_counts":counts,"verified_native_files":len(native)}
    p = Path("Independent-Coverage.json")
    temp = p.with_suffix(".pending")
    temp.write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
    temp.replace(p)


if __name__ == "__main__":
    main()
