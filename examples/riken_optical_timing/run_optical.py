import fcntl
import hashlib
import json
import os
from datetime import datetime, timezone
from pathlib import Path

from optical_timing import audit

ROOT = Path(__file__).resolve().parent


def now():
    return datetime.now(timezone.utc).isoformat()


def sha(name):
    return hashlib.sha256((ROOT/name).read_bytes()).hexdigest()


def write(name, receipt):
    target = ROOT/name
    staging = target.with_suffix(".json.tmp")
    with staging.open("x") as f:
        f.write(json.dumps(receipt, sort_keys=True, indent=2) + "\n")
        f.flush()
        os.fsync(f.fileno())
    staging.replace(target)


if __name__ == "__main__":
    with (ROOT/".run.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        assert not (ROOT/"Completion.json").exists()
        for line in (ROOT/"Input-Manifest.sha256").read_text().splitlines():
            digest, name = line.split(maxsplit=1)
            assert sha(name) == digest
        receipt = {"phase":"running","pid":os.getpid(),"started_utc":now(),
                   "boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
                   "unix_start_ticks":Path("/proc/self/stat").read_text().split(") ",1)[1].split()[19],
                   "plan_sha256":sha("Protocol.json"),"code_sha256":sha("optical_timing.py"),
                   "runner_sha256":sha("run_optical.py"),"input_manifest_sha256":sha("Input-Manifest.sha256")}
        write("Execution.json", receipt)
        try:
            audit(ROOT)
        except Exception:
            receipt.update(phase="failed", finished_utc=now())
            write("Execution.json", receipt)
            raise
        receipt.update(phase="completed", finished_utc=now(), output_sha256=sha("Readout.json"),
                       private_row_sha256=sha("Private-Edge-Readout.json"),
                       auxiliary_source_sha256=sha("Photosensor-Only.f32"))
        write("Completion.json", receipt)
        write("Execution.json", receipt)
