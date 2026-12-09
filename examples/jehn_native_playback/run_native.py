import fcntl
import hashlib
import json
import os
from datetime import datetime,timezone
from pathlib import Path

from native_transport import run, sha

ROOT=Path(__file__).resolve().parent


def now():
    return datetime.now(timezone.utc).isoformat()


def save(name,value):
    p=ROOT/name
    temporary=p.with_suffix(".tmp")
    with temporary.open("x") as f:
        json.dump(value,f,indent=2,sort_keys=True)
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    temporary.replace(p)


if __name__=="__main__":
    with (ROOT/".run.lock").open("a") as run_lock:
        fcntl.flock(run_lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        assert not (ROOT/"Completion.json").exists()
        for line in (ROOT/"Input-Manifest.sha256").read_text().splitlines():
            h,n=line.split(maxsplit=1)
            assert sha(ROOT/n)==h
        receipt={"phase":"waiting_for_source","started_utc":now(),"pid":os.getpid(),
                 "boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
                 "unix_start_ticks":Path("/proc/self/stat").read_text().split(") ",1)[1].split()[19],
                 "plan_sha256":sha(ROOT/"Protocol.json"),
                 "code_sha256":sha(ROOT/"native_transport.py"),
                 "runner_sha256":sha(ROOT/"run_native.py"),
                 "input_manifest_sha256":sha(ROOT/"Input-Manifest.sha256")}
        save("Execution.json",receipt)
        try:
            with (ROOT/".acquire.lock").open("r") as acquiring:
                fcntl.flock(acquiring,fcntl.LOCK_EX)
            plan=json.loads((ROOT/"Protocol.json").read_text())
            raw=ROOT/"Raw.zip"
            stim=ROOT/"Stimuli.partspan"
            a,b=plan["stimuli_download_span"]
            assert raw.stat().st_size==plan["raw_size"] and stim.stat().st_size==b-a+1
            with raw.open("rb") as f:
                md5=hashlib.md5()
                for item in iter(lambda:f.read(1048576),b""):
                    md5.update(item)
            assert md5.hexdigest()==plan["raw_md5"]
            receipt.update(phase="running",archive_sha256=sha(raw),stimuli_range_sha256=sha(stim))
            save("Execution.json",receipt)
            output,profiles=run(plan)
            save("Readout.json",output)
            save("Lag-Profiles.json",profiles)
        except Exception:
            receipt.update(phase="failed",finished_utc=now())
            save("Execution.json",receipt)
            raise
        receipt.update(phase="completed",finished_utc=now(),
                       output_sha256=sha(ROOT/"Readout.json"),profiles_sha256=sha(ROOT/"Lag-Profiles.json"))
        save("Completion.json",receipt)
        save("Execution.json",receipt)
        print(len(output["pair_rows"]), "fixed reference-monitor pairs", flush=True)
