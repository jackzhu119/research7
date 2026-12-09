import fcntl
import hashlib
import json
import os
from datetime import datetime, timezone
from pathlib import Path

from cue_envelope import bounds_examples, check_grid

root = Path(__file__).resolve().parent


def sha(name):
    return hashlib.sha256((root / name).read_bytes()).hexdigest()


def now():
    return datetime.now(timezone.utc).isoformat()


def save(name, data):
    target = root / name
    temporary = target.with_suffix(".tmp")
    with temporary.open("x") as file:
        json.dump(data, file, sort_keys=True, indent=2)
        file.write("\n")
        file.flush()
        os.fsync(file.fileno())
    temporary.replace(target)


def main():
    with (root / ".run.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        assert not (root / "Completion.json").exists()
        for line in (root / "Input-Manifest.sha256").read_text().splitlines():
            digest, path = line.split(maxsplit=1)
            assert sha(path) == digest
        receipt = {
            "phase": "running", "started_utc": now(), "pid": os.getpid(),
            "boot_id": Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
            "unix_start_ticks": Path("/proc/self/stat").read_text().split(") ", 1)[1].split()[19],
            "plan_sha256": sha("Protocol.json"), "code_sha256": sha("cue_envelope.py"),
            "runner_sha256": sha("run_envelope.py"), "input_manifest_sha256": sha("Input-Manifest.sha256"),
        }
        save("Execution.json", receipt)
        try:
            plan = json.loads((root / "Protocol.json").read_text())
            count, table = check_grid(plan)
            save("Readout.json", {"synthetic_nuisance_distributions_checked": count,
                                 "exact_cap_tables_verified": len(table), "table": table,
                                 "examples": bounds_examples(), "participant_data_used": False})
        except Exception:
            receipt.update(phase="failed", finished_utc=now())
            save("Execution.json", receipt)
            raise
        receipt.update(phase="completed", finished_utc=now(), output_sha256=sha("Readout.json"))
        save("Completion.json", receipt)
        save("Execution.json", receipt)
        print(count, "synthetic distributions and", len(table), "exact cap tables verified")


if __name__ == "__main__":
    main()
