import fcntl
import hashlib
import json
import os
import shutil
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timezone
from pathlib import Path
from time import sleep

ROOT=Path(__file__).resolve().parent
PARTS=ROOT/"ranges"
BLOCK=8*1024*1024


def digest(path, mode="sha256"):
    h=hashlib.new(mode)
    with path.open("rb") as s:
        for item in iter(lambda:s.read(1048576),b""):
            h.update(item)
    return h.hexdigest()


def now():
    return datetime.now(timezone.utc).isoformat()


def seal(name, data):
    target=ROOT/name
    tmp=target.with_suffix(".tmp")
    with tmp.open("x") as f:
        f.write(json.dumps(data,indent=2,sort_keys=True)+"\n")
        f.flush()
        os.fsync(f.fileno())
    tmp.replace(target)


def fetch(task):
    name,a,b,file_size=task
    output=PARTS/f"{name}.{a:09d}"
    if output.is_file() and output.stat().st_size==b-a+1:
        return output
    native=(f"https://zenodo.org/api/records/23232136/files/{name}/content"
            f"?r7_chunk={a}-{b}")
    alternate=(f"https://zenodo.org/records/23232136/files/{name}"
               f"?download=1&r7_chunk={a}-{b}")
    headers={"Range":f"bytes={a}-{b}","Accept-Encoding":"identity"}
    last=None
    for attempt in range(4):
        try:
            req=urllib.request.Request(native if attempt<2 else alternate,headers=headers)
            with urllib.request.urlopen(req,timeout=26) as response,output.with_name(output.name + ".part").open("wb") as o:
                if response.status!=206 or response.headers.get("Content-Range")!=f"bytes {a}-{b}/{file_size}":
                    raise OSError("Unverified Content-Range")
                remaining=b-a+1
                while remaining:
                    data=response.read(min(remaining,1048576))
                    if not data:
                        raise OSError("Short range response")
                    o.write(data)
                    remaining-=len(data)
                if response.read(1):
                    raise OSError("Unexpected extra response bytes")
            output.with_name(output.name + ".part").replace(output)
            return output
        except (TimeoutError,OSError) as err:
            last=err
            sleep(attempt+1)
    raise OSError(f"{name} range ending at {b} could not be restored") from last


def build(plan):
    raw=ROOT/"Raw.zip"
    stimulus=ROOT/"Stimuli.partspan"
    partial=ROOT/"Raw.prefix"
    start=partial.stat().st_size
    assert 0<start<plan["raw_size"]
    a,b=plan["stimuli_download_span"]
    raw_tasks=[("raw_nh.zip",j,min(j+BLOCK,plan["raw_size"])-1,plan["raw_size"])
               for j in range(start,plan["raw_size"],BLOCK)]
    wav_tasks=[("stimuli.zip",j,min(j+BLOCK,b+1)-1,plan["stimuli_size"]) for j in range(a,b+1,BLOCK)]
    PARTS.mkdir(exist_ok=True)
    grouped={}
    with ThreadPoolExecutor(max_workers=8) as pool:
        # Alternate resources so the smaller held-out stimulus slice stages concurrently.
        work=[]
        remaining=list(zip(raw_tasks[:len(wav_tasks)],wav_tasks))
        for x,y in remaining:
            work.extend((x,y))
        work.extend(raw_tasks[len(wav_tasks):])
        for option,path in zip(work,pool.map(fetch,work),strict=True):
            grouped[option[0],option[1]]=path
            print(path.name,path.stat().st_size,flush=True)
    for name,path,tasks,leader in (("raw_nh.zip",raw,raw_tasks,partial),
                                  ("stimuli.zip",stimulus,wav_tasks,None)):
        tmp=path.with_suffix(".restoring")
        with tmp.open("xb") as out:
            sources=([leader] if leader is not None else [])+[grouped[k[0],k[1]] for k in tasks]
            for source in sources:
                with source.open("rb") as f:
                    shutil.copyfileobj(f,out,1048576)
            out.flush()
            os.fsync(out.fileno())
        expected=plan["raw_size"] if leader is not None else b-a+1
        assert tmp.stat().st_size==expected
        if leader is not None:
            assert digest(tmp,"md5")==plan["raw_md5"]
        tmp.replace(path)
    return {"raw_md5":digest(raw,"md5"),"raw_sha256":digest(raw),"stimulus_bounded_sha256":digest(stimulus),
            "resumed_verified_archive_prefix_bytes":start,"ranges_completed":len(grouped)}


if __name__=="__main__":
    with (ROOT/".acquire.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        for line in (ROOT/"Recovery-Manifest.sha256").read_text().splitlines():
            h,n=line.split(maxsplit=1)
            assert digest(ROOT/n)==h
        receipt={"phase":"running","started_utc":now(),"pid":os.getpid(),
                 "boot_id":Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
                 "unix_start_ticks":Path("/proc/self/stat").read_text().split(") ",1)[1].split()[19],
                 "plan_sha256":digest(ROOT/"Protocol.json"),"recovery_manifest_sha256":digest(ROOT/"Recovery-Manifest.sha256")}
        seal("Acquisition-Execution.json",receipt)
        try:
            sources=build(json.loads((ROOT/"Protocol.json").read_text()))
        except Exception:
            receipt.update(phase="failed",finished_utc=now())
            seal("Acquisition-Execution.json",receipt)
            raise
        receipt.update(phase="completed",finished_utc=now(),**sources)
        seal("Acquisition-Completion.json",receipt)
        seal("Acquisition-Execution.json",receipt)
