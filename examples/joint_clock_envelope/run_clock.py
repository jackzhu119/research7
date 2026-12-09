import fcntl
import hashlib
import json
import os
from datetime import datetime, timezone
from pathlib import Path

from clock_envelope import report, sweep
from independently_verify import independently_feasible_vectors, verify

ROOT = Path(__file__).resolve().parent


def now():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    return hashlib.sha256((ROOT / path).read_bytes()).hexdigest()


def save(path, data):
    path = ROOT / path
    temporary = path.with_suffix(".tmp")
    with temporary.open("x") as output:
        output.write(json.dumps(data, indent=2, sort_keys=True) + "\n")
        output.flush()
        os.fsync(output.fileno())
    temporary.replace(path)


def experiment():
    source = json.loads((ROOT / "Fixtures.json").read_text())
    reports = [report(fixture) for fixture in source["fixtures"]]
    independent = [verify(fixture, checked) for fixture, checked in
                   zip(source["fixtures"], reports, strict=True)]
    for fixture in source["geometry_fixtures"]:
        found = set(sweep(fixture))
        expected = {tuple(row) for row in fixture["expected_vectors"]}
        assert found == independently_feasible_vectors(fixture) == expected
        independent.append({"fixture": fixture["name"], "vectors_verified": len(found),
                            "direct_tie_aware_paired_auroc": False})
    first = source["fixtures"][0]
    first["trials"][0]["scores"].pop("21")
    try:
        report(first)
    except KeyError:
        missing_clock_invalidates_envelope = True
    else:
        raise AssertionError("A missing frozen score was silently removed")
    return {"score_fixtures": reports, "independent_checks": independent,
            "missing_clock_invalidates_envelope": missing_clock_invalidates_envelope,
            "human_data_used": False}


if __name__ == "__main__":
    with (ROOT / ".run.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        assert not (ROOT / "Completion.json").exists()
        for line in (ROOT / "Input-Manifest.sha256").read_text().splitlines():
            fingerprint, name = line.split(maxsplit=1)
            assert sha(name) == fingerprint
        receipt = {
            "phase": "running", "started_utc": now(), "pid": os.getpid(),
            "boot_id": Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
            "unix_start_ticks": Path("/proc/self/stat").read_text().split(") ", 1)[1].split()[19],
            "plan_sha256": sha("Protocol.json"), "input_manifest_sha256": sha("Input-Manifest.sha256"),
            "primary_code_sha256": sha("clock_envelope.py"),
            "independent_code_sha256": sha("independently_verify.py"),
            "runner_sha256": sha("run_clock.py"),
        }
        save("Execution.json", receipt)
        try:
            save("Readout.json", experiment())
        except Exception:
            receipt.update(phase="failed", finished_utc=now())
            save("Execution.json", receipt)
            raise
        receipt.update(phase="completed", finished_utc=now(), output_sha256=sha("Readout.json"))
        save("Completion.json", receipt)
        save("Execution.json", receipt)
        print("Joint clock sweep and independent feasibility agree")
