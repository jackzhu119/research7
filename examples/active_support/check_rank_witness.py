"""Independently expand and certify each reported nonzero minor."""

import argparse
from datetime import datetime,timezone
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED

import numpy as np


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inputs(p,r,seed,k):
    # Independent construction uses a cyclic sequence of powers and explicit opposite-frequency sums.
    n=500
    z=np.empty(n,dtype=np.int64)
    z[0]=1
    for i in range(1,n):z[i]=(int(z[i-1])*r)%p
    s=seed
    x=np.zeros((3,n),dtype=np.int64)
    for c in range(3):
        for i in range(n):
            s=(1664525*s+1013904223)&0xffffffff
            x[c,i]=(s%31)-15
    time=np.arange(n)
    index=(time[:,None]*k[None,:])%n
    ep=z[index]
    en=z[(-index)%n]
    a=(x@en)%p
    b=(x@ep)%p
    x=((a@ep.T+b@en.T)*pow(n,-1,p))%p
    dx=(a[:,None,:]*ep[None,:,:]-b[:,None,:]*en[None,:,:])%p
    return x,dx


def selected_rows(x,dx,lags,p):
    rows=[]
    for lag in lags:
        for block in range(3 if lag==0 else 4):
            a=125*block
            cur=slice(a+lag,a+125); prev=slice(a,a+125-lag)
            for i in range(3):
                for j in range(i if lag==0 else 0,3):
                    row=(x[j,prev]@dx[i,cur]+x[i,cur]@dx[j,prev])%p
                    rows.append(row)
    return np.stack(rows)


def determinant(m,p):
    # Column elimination is independent of the row search that generated the witness.
    a=m.copy()
    d=1
    for i in range(len(a)):
        pos=np.flatnonzero(a[i,i:])
        if not len(pos):return 0
        j=i+int(pos[0])
        if i!=j:
            a[:,[i,j]]=a[:,[j,i]]
            d=(-d)%p
        pivot=int(a[i,i])
        d=(d*pivot)%p
        factors=(a[i,i+1:]*pow(pivot,-1,p))%p
        a[i+1:,i+1:]=(a[i+1:,i+1:]-a[i+1:,i,None]*factors[None,:])%p
    return d


def run(root,protocol,report):
    cfg=json.loads(protocol.read_text())
    frozen=json.loads(report.read_text())
    assert frozen["protocol_sha256"]==sha(protocol)
    assert len(frozen["cases"])==len(cfg["primes"])*len(cfg["supports"])*len(cfg["lag_families"])
    checked=[]
    seen=set()
    prepared={}
    for case in frozen["cases"]:
        p,r=case["p"],case["root"]
        key=(p,case["support"])
        assert (key,case["lag_family"]) not in seen
        seen.add((key,case["lag_family"]))
        assert pow(r,500,p)==1 and all(pow(r,d,p)!=1 for d in (100,250))
        scope=next(b for b in cfg["supports"] if b["id"]==case["support"])
        lo,hi=scope["bins_inclusive"]
        if key not in prepared:
            prepared[key]=inputs(p,r,cfg["witness_seed"],np.arange(lo,hi+1))
        x,dx=prepared[key]
        a=selected_rows(x,dx,cfg["lag_families"][case["lag_family"]],p)
        assert hashlib.sha256(a.astype("<i8").tobytes()).hexdigest()==case["matrix_residue_sha256"]
        m=a[np.ix_(case["pivot_original_rows"],case["pivot_columns"])]
        assert m.shape==(case['rank'],case['rank'])
        d=determinant(m,p)
        assert d!=0
        checked.append({k:case[k] for k in ("p","root","support","lag_family","rows","phase_dimensions","rank","rank_upper_bound")}
                       |{"determinant_mod_p":d,"saturates_bound":case["rank"]==case["rank_upper_bound"]})
    done=root/"Verification.json"
    with done.open("x") as f:
        json.dump(dict(cases=checked,protocol_sha256=sha(protocol),witness_report_sha256=sha(report)),f,indent=2)
        f.write("\n")
    sources=[protocol,report,done,Path(__file__),Path(__file__).with_name("active_support_rank.py")]
    packet=root/"Active-Support-Rank-Evidence-Dec07.zip"
    with ZipFile(packet,"x",compression=ZIP_DEFLATED) as archive:
        for p in sources:archive.write(p,p.name)
        archive.writestr("SHA256.json",json.dumps({p.name:sha(p) for p in sources},indent=2)+"\n")
    with ZipFile(packet) as archive:
        assert archive.testzip() is None and all(archive.read(p.name)==p.read_bytes() for p in sources)
    sync=dict(status="sealed_pending_sync",created_utc=datetime.now(timezone.utc).isoformat(),
        protocol_sha256=sha(protocol),verification_sha256=sha(done),
        artifact=dict(file=packet.name,bytes=packet.stat().st_size,sha256=sha(packet)),
        generated_data_only=True,drive_uploaded=False,github_uploaded=False)
    tmp=root/"Sync-Outbox.partial"
    tmp.write_text(json.dumps(sync,indent=2)+"\n")
    tmp.replace(root/"Sync-Outbox.json")
    print(json.dumps(sync),flush=True)


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    for n in ("root","protocol","report"):a.add_argument(n,type=Path)
    x=a.parse_args()
    run(x.root,x.protocol,x.report)
