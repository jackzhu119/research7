import fcntl
import json
import os
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

from bench import analyze, native, sha

ROOT = Path(__file__).resolve().parent


def now():
    return datetime.now(timezone.utc).isoformat()


def save(name,payload):
    dst=ROOT/name
    tmp=dst.with_suffix(".tmp")
    with tmp.open("x") as output:
        json.dump(payload,output,indent=2,sort_keys=True)
        output.write("\n")
        output.flush()
        os.fsync(output.fileno())
    tmp.replace(dst)


def prepare_binary(plan):
    src=ROOT/"Source.eeg"
    if src.exists():
        return src
    tmp=src.with_suffix(".partial")
    with urllib.request.urlopen(plan["url"],timeout=45) as stream, tmp.open("xb") as dst:
        remain=plan["object_size"]
        while remain:
            chunk=stream.read(min(remain,1048576))
            if not chunk:
                raise OSError("Truncated published bench object")
            dst.write(chunk)
            remain-=len(chunk)
        if stream.read(1):
            raise OSError("Source exceeds frozen object length")
    if sha(tmp)!=plan["sha256"]:
        raise OSError("Source does not match annex SHA-256")
    tmp.replace(src)
    return src


if __name__=="__main__":
    with (ROOT/".run.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        assert not (ROOT/"Completion.json").exists()
        for line in (ROOT/"Input-Manifest.sha256").read_text().splitlines():
            d,p=line.split(maxsplit=1)
            assert sha(ROOT/p)==d
        receipt={"phase":"running","started_utc":now(),"pid":os.getpid(),
                 "boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
                 "unix_start_ticks":Path("/proc/self/stat").read_text().split(") ",1)[1].split()[19],
                 "plan_sha256":sha(ROOT/"Protocol.json"),"input_manifest_sha256":sha(ROOT/"Input-Manifest.sha256"),
                 "code_sha256":sha(ROOT/"bench.py"),"runner_sha256":sha(ROOT/"run_bench.py")}
        save("Execution.json",receipt)
        try:
            plan=json.loads((ROOT/"Protocol.json").read_text())
            src=prepare_binary(plan)
            save("Readout.json",analyze(native(src,plan),plan))
        except Exception:
            receipt.update(phase="failed",finished_utc=now())
            save("Execution.json",receipt)
            raise
        receipt.update(phase="completed",finished_utc=now(),output_sha256=sha(ROOT/"Readout.json"),
                       source_sha256=sha(src))
        save("Completion.json",receipt)
        save("Execution.json",receipt)
        print(json.dumps(json.loads((ROOT/"Readout.json").read_text())["summary"],sort_keys=True))
