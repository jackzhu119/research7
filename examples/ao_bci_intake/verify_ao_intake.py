"""Independently check the aggregate counts in the original event ZIP."""

from collections import Counter
import hashlib
import json
from pathlib import Path, PurePosixPath
import subprocess
from tempfile import TemporaryDirectory
from urllib.request import urlopen


def main():
    audit = json.loads(Path("Native-Audit.json").read_bytes())
    verified_input = audit["inputs"]["soucedata_events.zip"]
    url = "https://ndownloader.figshare.com/files/" + str(verified_input["id"])
    with urlopen(url, timeout=25) as response:
        archive = response.read()
    if hashlib.sha256(archive).hexdigest() != verified_input["sha256"]:
        raise ValueError("Independent download differs from intake input")

    trial_cells = Counter()
    response_time_codes = Counter()
    runs_by_person = Counter()
    layout_errors = 0
    named_members = set()
    with TemporaryDirectory() as scratch:
        path = Path(scratch) / "events.zip"
        path.write_bytes(archive)
        members = subprocess.check_output(["unzip", "-Z1", str(path)]).decode().splitlines()
        for member in members:
            if not member.endswith(".tsv"):
                continue
            if member in named_members:
                raise ValueError("Duplicate event file name")
            named_members.add(member)
            person = PurePosixPath(member).parent.name
            runs_by_person[person] += 1
            raw_rows = subprocess.check_output(["unzip", "-p", str(path), member]).splitlines()
            assert raw_rows[0] == b"onset\tduration\tresponse_time\taction\tstim_file"
            design_rows = [line.split(b"\t") for line in raw_rows[1:]]
            if len(design_rows) % 3:
                raise ValueError("Incomplete trial triplet")
            for begin in range(0, len(design_rows), 3):
                rows = design_rows[begin : begin + 3]
                stages = [row[4].decode("ascii") for row in rows]
                actions = {row[3].decode("ascii") for row in rows}
                for stage in stages:
                    trial_cells[stage] += 1
                response_time_codes.update(row[2].decode("ascii") for row in rows)
                if stages != ["stim1", "stim2", "stim3"] or len(actions) != 1:
                    layout_errors += 1
                else:
                    trial_cells["trial_action_" + actions.pop()] += 1
    claimed = audit["events"]
    stage_counts = claimed["observed_codes_by_column"]["stim_file"]
    action_counts = claimed["observed_codes_by_column"]["action"]
    assert len(runs_by_person) == claimed["participant_keys"]
    assert len(named_members) == claimed["event_tables"]
    assert sum(stage_counts.values()) == claimed["total_rows"]
    assert layout_errors == 0
    for stage, count in stage_counts.items():
        assert trial_cells[stage] == count
    for action, count in action_counts.items():
        assert trial_cells["trial_action_" + action] * 3 == count
    completion = json.loads(Path("Completion.json").read_bytes())
    assert hashlib.sha256(Path("Native-Audit.json").read_bytes()).hexdigest() == completion["output_sha256"]
    verification = {
        "event_zip_sha256": verified_input["sha256"],
        "analysis_sha256": completion["output_sha256"],
        "participant_count": len(runs_by_person),
        "event_table_count": len(named_members),
        "runs_per_participant_histogram": Counter(runs_by_person.values()),
        "triplet_layout_errors": layout_errors,
        "trial_cells_and_stage_counts": trial_cells,
        "unused_response_time_blank_or_na_rows": sum(
            response_time_codes.get(code, 0) for code in ("", "n/a", "N/A", "NA")
        ),
        "unused_response_time_other_rows": sum(
            count for code, count in response_time_codes.items() if code not in {"", "n/a", "N/A", "NA"}
        ),
    }
    output = Path("Independent-Readout.json")
    pending = output.with_suffix(".pending")
    pending.write_text(json.dumps(verification, indent=2, sort_keys=True) + "\n")
    pending.replace(output)


if __name__ == "__main__":
    main()
