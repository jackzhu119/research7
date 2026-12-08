import csv
import hashlib
import io
import json
import re
import statistics
import urllib.request
import zipfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

STAGES = (
    "Inst_1", "ISI_Inst_1", "Inst_2", "ISI_Inst_2", "Inst_3", "ISI_Inst_3",
    "Inst_4", "ISI_Inst_4", "cti", "Probe", "Probe_Fix",
)
CODES = frozenset(base + suffix for base in range(10, 120, 10) for suffix in range(1, 9))
RUN_FILE = re.compile(r"Raw_behavioral_data/sub_(\d+)_run_(\d+)\.csv")
EVENT_FILE = re.compile(r"(sub-\d+)/eeg/\1_task-INSTCOMP_events.tsv")
EXACT_VISUAL_AND_INSTRUCTION = (
    "attention", "category", "task", "str3", "stim1", "stim2",
    "shape_A", "shape_B", "color_A", "color_B", "IM_A", "IM_B",
    "IM_left", "IM_right", "IM_overlap", "font1", "style1", "font2",
    "style2", "font3", "style3", "font4", "style4",
)
FIELDS = (
    "runID", "trialID", "Catch", "str4", "Target", "CorrectR",
    *EXACT_VISUAL_AND_INSTRUCTION,
    *(f"{stage}_{field}" for stage in STAGES for field in ("Onset", "Trigger")),
)


def sha256(payload):
    return hashlib.sha256(payload).hexdigest()


def rows(payload, delimiter=","):
    return csv.DictReader(io.StringIO(payload.decode("utf-8-sig")), delimiter=delimiter)


def verified_fetch(url, destination, blob=None):
    for attempt in range(3):
        try:
            if destination.exists():
                payload = destination.read_bytes()
            else:
                with urllib.request.urlopen(url, timeout=25) as response:
                    payload = response.read()
            if blob is not None:
                header = f"blob {len(payload)}\0".encode()
                assert hashlib.sha1(header + payload).hexdigest() == blob, destination.name
            if not destination.exists():
                tmp = destination.with_suffix(destination.suffix + ".tmp")
                tmp.write_bytes(payload)
                tmp.replace(destination)
            return payload
        except (TimeoutError, OSError):
            if attempt == 2:
                raise


def behavior(archive):
    metadata = defaultdict(dict)
    with zipfile.ZipFile(archive) as source:
        for name in source.namelist():
            match = RUN_FILE.fullmatch(name)
            if match is None:
                continue
            participant, run = map(int, match.groups())
            assert run not in metadata[participant]
            raw_rows = [{field: row[field] for field in FIELDS} for row in rows(source.read(name))]
            assert all(int(row["runID"]) == run for row in raw_rows)
            assert len({row["trialID"] for row in raw_rows}) == len(raw_rows)
            metadata[participant][run] = raw_rows
    return metadata


def behavior_events(runs):
    result = []
    for run, trials in sorted(runs.items()):
        for row in trials:
            for stage in STAGES:
                result.append((int(row[f"{stage}_Trigger"]), float(row[f"{stage}_Onset"]), run))
    return result


def native_events(payload):
    kept = []
    for row in rows(payload, "\t"):
        match = re.fullmatch(r"S\s*(\d+)", row["value"])
        if match and int(match[1]) in CODES:
            kept.append((int(match[1]), int(row["sample"]), float(row["onset"])))
    return kept


def support(behavior_by_subject):
    counts = Counter()
    cells = {kind: defaultdict(Counter) for kind in ("pooled", "within_person", "within_run")}
    invalid = Counter()
    catch = 0
    for person, runs in behavior_by_subject.items():
        for run, trials in runs.items():
            for trial in trials:
                if trial["Catch"] == "1":
                    catch += 1
                    continue
                key, fulfillment = trial["str4"].upper(), trial["Target"]
                if trial["Catch"] != "0" or key not in ("A", "L") or fulfillment not in ("0", "1"):
                    invalid[(trial["Catch"], key, fulfillment)] += 1
                    continue
                scheduled = key if fulfillment == "1" else {"A": "L", "L": "A"}[key]
                if scheduled != trial["CorrectR"]:
                    invalid[("scheduled_disagreement",)] += 1
                counts[(trial["attention"], trial["task"], key, fulfillment, scheduled)] += 1
                visual = tuple(trial[name] for name in EXACT_VISUAL_AND_INSTRUCTION)
                for kind, identifier in (
                    ("pooled", visual), ("within_person", (person, visual)),
                    ("within_run", (person, run, visual)),
                ):
                    cells[kind][identifier][scheduled] += 1
    return {
        "regular_factorial_cells": [
            {"attention": a, "feature": f, "displayed_key": m, "fulfillment": int(t),
             "prescribed_key": y, "rows": n} for (a, f, m, t, y), n in sorted(counts.items())
        ],
        "catch_rows": catch,
        "invalid_or_disagreeing_schedule_rows": [
            {"case": key, "rows": count} for key, count in sorted(invalid.items())
        ],
        "exact_visual_and_instruction_support": {
            name: {"unique_strata": len(strata),
                   "both_keys_strata": sum(len(s) == 2 for s in strata.values()),
                   "rows_in_both_keys_strata": sum(s.total() for s in strata.values() if len(s) == 2)}
            for name, strata in cells.items()
        },
    }


def audit(root):
    plan = json.loads((root / "Protocol.json").read_text())
    inputs = root / "inputs"
    archive = inputs / "Raw_behavioral_data.zip"
    assert sha256(archive.read_bytes()) == plan["osf_archive_sha256"]
    ref = plan["openneuro_git_ref"]
    tree_url = f"https://api.github.com/repos/OpenNeuroDatasets/ds005960/git/trees/{ref}?recursive=1"
    tree_payload = verified_fetch(tree_url, inputs / "OpenNeuro-Tree.json")
    tree = json.loads(tree_payload)
    assert tree["sha"] == ref and not tree["truncated"]
    events = [(entry, EVENT_FILE.fullmatch(entry["path"])) for entry in tree["tree"]]
    events = [(e["path"], e["sha"], m[1]) for e, m in events if m]
    assert len(events) == 41 and len({x[2] for x in events}) == 41

    data_by_person = behavior(archive)
    event_sequences = {person: behavior_events(runs) for person, runs in data_by_person.items()}
    sequence_to_subject = defaultdict(list)
    for person, sequence in event_sequences.items():
        sequence_to_subject[tuple(event[0] for event in sequence)].append(person)

    def native(for_file):
        path, blob, person = for_file
        url = f"https://raw.githubusercontent.com/OpenNeuroDatasets/ds005960/{ref}/{path}"
        payload = verified_fetch(url, inputs / Path(path).name, blob)
        return person, sha256(payload), native_events(payload)

    with ThreadPoolExecutor(max_workers=6) as pool:
        native_inputs = list(pool.map(native, events))
    durations = {index: [] for index in range(1, len(STAGES))}
    run_clock = []
    sample_checks = []
    participants = []
    sequence_supported_persons = {}
    for block, content_hash, recorded in native_inputs:
        matching = sequence_to_subject.get(tuple(x[0] for x in recorded), [])
        label = int(block.removeprefix("sub-"))
        same_label = event_sequences.get(label, [])
        row = {
            "eeg": block, "native_sha256": content_hash, "projected_events": len(recorded),
            "exact_full_sequence_candidate_count": len(matching),
            "reference_expected_events": len(same_label),
            "reference_positional_codes_differ": sum(a[0] != b[0] for a, b in zip(recorded, same_label)),
        }
        participants.append(row)
        sample_checks.extend(abs(1000 * onset - tick) for _, tick, onset in recorded)
        if len(matching) != 1:
            continue
        person = matching[0]
        row["author_behavior_index"] = person
        assert person not in sequence_supported_persons
        sequence_supported_persons[person] = data_by_person[person]
        by_run = {}
        expected = event_sequences[person]
        assert len(expected) % len(STAGES) == 0
        for idx, (observed, source) in enumerate(zip(recorded, expected)):
            _, tick, _ = observed
            _, software, run = source
            if run not in by_run:
                by_run[run] = tick - 1000 * software
            run_clock.append(abs((tick - 1000 * software) - by_run[run]))
            stage = idx % len(STAGES)
            if stage:
                onset = expected[idx - stage][1]
                anchor_tick = recorded[idx - stage][1]
                durations[stage].append(abs((tick - anchor_tick) - 1000 * (software - onset)))

    def summarize(values):
        return {"n": len(values), "median_ms": round(statistics.median(values), 6),
                "max_ms": round(max(values), 6)} if values else {"n": 0}

    return {
        "openneuro_ref": ref, "openneuro_tree_sha256": sha256(tree_payload),
        "osf_archive_sha256": plan["osf_archive_sha256"],
        "native_count": len(events), "behavior_count": len(data_by_person),
        "behavior_run_count": sum(map(len, data_by_person.values())),
        "behavior_trials": sum(len(trials) for runs in data_by_person.values() for trials in runs.values()),
        "unique_cross_source_full_links": len(sequence_supported_persons),
        "behavior_signature_count": len(sequence_to_subject),
        "native_marker_timing": {
            "bids_onset_sample_disagreement": summarize(sample_checks),
            "after_first_marker_per_run": summarize(run_clock),
            "since_first_instruction": {STAGES[i]: summarize(values) for i, values in durations.items()},
        },
        "all_behavior_design": support(data_by_person),
        "uniquely_linked_behavior_design": support(sequence_supported_persons),
        "individual_linkage": participants,
        "observed_response_fields_read": False, "waveforms_read": False, "decoder_scoring_run": False,
    }


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    result = audit(root)
    output = root / "Coverage.json"
    tmp = output.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    tmp.replace(output)
    print(json.dumps({k: result[k] for k in ("native_count", "behavior_count", "behavior_trials",
                                           "unique_cross_source_full_links")}, sort_keys=True))
