import fcntl
import hashlib
import json
import os
from datetime import datetime,timezone
from pathlib import Path

from fetch_members import acquire
from measure import audit,sha

ROOT=Path(__file__).resolve().parent


def now():
    return datetime.now(timezone.utc).isoformat()


def save(name,value):
    out = ROOT/name
    tmp=out.with_suffix(".tmp")
    with tmp.open("x") as f:
        json.dump(value,f,indent=2,sort_keys=True)
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    tmp.replace(out)


if __name__=="__main__":
    with (ROOT/".run.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        assert not (ROOT/"Completion.json").exists()
        for line in (ROOT/"Input-Manifest.sha256").read_text().splitlines():
            checksum,name=line.split(maxsplit=1)
            assert sha(ROOT/name)==checksum
        record={"phase":"running","started_utc":now(),"pid":os.getpid(),
                "boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
                "unix_start_ticks":Path("/proc/self/stat").read_text().split(") ",1)[1].split()[19],
                "plan_sha256":sha(ROOT/"Protocol.json"),"code_sha256":sha(ROOT/"measure.py"),
                "input_manifest_sha256":sha(ROOT/"Input-Manifest.sha256")}
        save("Execution.json",record)
        try:
            spec=json.loads((ROOT/"Protocol.json").read_text())
            if not (ROOT/"Source-Members.json").exists():
                save("Source-Members.json",acquire(spec))
            for x in json.loads((ROOT/"Source-Members.json").read_text()):
                assert sha(ROOT/"members"/(x["key"]+".mat"))==x["sha256"]
            save("Readout.json",audit(spec))
        except Exception:
            record.update(phase="failed",finished_utc=now())
            save("Execution.json",record)
            raise
        record.update(phase="completed",finished_utc=now(),output_sha256=sha(ROOT/"Readout.json"),
                    source_manifest_sha256=sha(ROOT/"Source-Members.json"))
        save("Completion.json",record)
        save("Execution.json",record)
        print("KEMAR technical paths measured")
