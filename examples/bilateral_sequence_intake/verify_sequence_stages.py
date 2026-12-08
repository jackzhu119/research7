"""Verify reported design coverage through an independent byte-based stage reader."""

from collections import Counter
import hashlib
import json
from pathlib import Path
import re

PREPARATION = range(21, 29)
FINAL = range(41, 49)
START = range(101, 149)
STIMULUS = re.compile(rb"^Mk\d+=Stimulus,S\s*(\d+),(\d+),", re.M)
SEGMENT = re.compile(rb"^Mk\d+=New Segment,", re.M)


def main():
    frozen = json.loads(Path("Protocol.json").read_bytes())
    observed = Path("Native-Mark-Audit.json").read_bytes()
    analysis = json.loads(observed)
    receipt = json.loads(Path("Completion.json").read_bytes())
    assert hashlib.sha256(observed).hexdigest() == receipt["output_sha256"]
    totals = Counter()
    links = Counter()
    starts = Counter()
    mismatches = Counter()
    release_coverage = Counter()
    timing = Counter()
    repeated_starts = 0
    records = 0

    for item in frozen["files"]:
        if item["kind"] != ".vmrk":
            continue
        records += 1
        path = Path("source") / (str(item["file_id"]) + ".vmrk")
        data = path.read_bytes()
        assert hashlib.sha1(data).hexdigest() == item["sha1"]
        assert hashlib.sha256(data).hexdigest() == analysis["archive_inputs"][str(item["file_id"])]["sha256"]
        boundaries = [marker.start() for marker in SEGMENT.finditer(data)] + [len(data)]
        summary = Counter()
        for begin, end in zip(boundaries, boundaries[1:]):
            start = None
            prep = None
            for marker in STIMULUS.finditer(data, begin, end):
                code, sample = map(int, marker.groups())
                if code in START:
                    repeated_starts += start is not None and prep is None
                    start = code
                if code in PREPARATION:
                    summary["preparation_" + str(code)] += 1
                    mismatches["prep_without_start"] += start is None
                    if prep is not None:
                        mismatches["prep_before_prior_final"] += 1
                    prep = (code, sample, start)
                    start = None
                if code not in FINAL:
                    continue
                summary["final_" + str(code)] += 1
                if prep is None:
                    mismatches["final_without_prep"] += 1
                    continue
                p, prep_sample, seq = prep
                links[f"{p}:{code}"] += 1
                if seq is not None:
                    starts[(seq, code)] += 1
                mismatches["final_with_unmatched_parity"] += (code - p) % 2 != 0
                mismatches["unexpected_prep_family"] += (code < 45) != (p < 25)
                timing[sample - prep_sample] += 1
                prep = None
            mismatches["prep_without_final_at_boundary"] += prep is not None
        totals.update(summary)
        release_coverage.update(summary.keys())
    assert records == analysis["recording_pairs"]
    for key, count in totals.items():
        marker = key.split("_")[1]
        assert count == analysis["stimulus_counts"]["S" + marker]
    total_pairs = sum(links.values())
    timing_stats = {
        "min_samples": min(timing), "max_samples": max(timing),
        "most_common_sample_offsets": timing.most_common(8),
        "equal_to_1500_samples": timing[1500],
        "less_than_1000_samples": sum(count for lag, count in timing.items() if lag < 1000),
        "negative_or_zero_samples": sum(count for lag, count in timing.items() if lag <= 0),
    }

    result = {
        "independent_primary_audit_sha256": receipt["output_sha256"],
        "n_recordings": records, "n_adjacent_preparation_final_pairs": total_pairs,
        "stage_totals": totals, "stage_present_in_n_recordings": release_coverage,
        "preparation_final_code_pairs": links,
        "sequence_start_code_count_with_pairs": len({seq for seq, _ in starts}),
        "repeated_sequence_starts_before_preparation": repeated_starts,
        "coding_mismatches": mismatches,
        "native_marker_offsets": timing_stats,
        "scope": "Physical response codes, outcomes and waveforms not analyzed. Samples reflect native attached digital markers, with no photodiode calibration inferred.",
    }
    target = Path("Independent-Stages.json")
    pending = target.with_suffix(".pending")
    pending.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    pending.replace(target)


if __name__ == "__main__":
    main()
