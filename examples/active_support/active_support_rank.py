"""Exact modular witnesses for aperiodic block moment Jacobians."""

import argparse
import hashlib
import json
from math import isqrt
from pathlib import Path

import numpy as np


def prime(p):
    return p > 1 and all(p % f for f in range(2, isqrt(p)+1))


def roots(p, n):
    if not prime(p) or (p-1) % n:
        raise ValueError("The modulus must be prime and contain all required roots.")
    divisor = [d for d in range(1, n) if n % d == 0]
    for g in range(2, p):
        candidate = pow(g,(p-1)//n,p)
        if pow(candidate,n,p) == 1 and all(pow(candidate,d,p)!=1 for d in divisor):
            return candidate,np.array([pow(candidate,i,p) for i in range(n)],dtype=np.int64)
    raise ValueError("No root of the requested exact order.")


def base_array(seed, channels, n):
    state=seed
    values=[]
    for _ in range(channels*n):
        state=(1664525*state+1013904223) % (1<<32)
        values.append(state % 31 - 15)
    return np.array(values,dtype=np.int64).reshape(channels,n)


def assemble(p, base, k, families):
    channels,n=base.shape
    root,powers=roots(p,n)
    exponents=(np.arange(n)[:,None]*np.arange(n)[None,:]) % n
    forward=powers[(-exponents)%n]
    inverse=powers[exponents]
    f=(base@forward)%p
    present=np.r_[k,(-k)%n]
    band=(f[:,present]@inverse[:,present].T*pow(n,-1,p))%p
    if not np.all(np.any(f[:,k]!=0,axis=0)):
        raise ValueError("The witness has a zero vector on a requested active frequency.")
    dx=(f[:,None,k]*inverse[None,:,k]-f[:,None,(-k)%n]*inverse[None,:,(-k)%n])%p
    x=band.reshape(channels,4,n//4).transpose(1,0,2)
    d=dx.reshape(channels,4,n//4,len(k)).transpose(1,0,2,3)
    by_lag={}
    for lag in sorted({h for values in families.values() for h in values}):
        keep=n//4-lag
        u=x[:,:,lag:]
        v=x[:,:,:keep]
        a=np.einsum("bctk,bdt->bcdk",d[:,:,lag:,:],v)
        b=np.einsum("bct,bdtk->bcdk",u,d[:,:,:keep,:])
        j=(a+b)%p
        if not lag:
            i,jj=np.triu_indices(channels)
            j=j[:-1,i,jj,:]
        by_lag[lag]=j.reshape(-1,len(k))
    return root,{name:np.concatenate([by_lag[lag] for lag in lags]) for name,lags in families.items()}


def witness(matrix,p):
    work=matrix.copy()
    nrows,ncols=work.shape
    row_ids=np.arange(nrows)
    cols=[]
    rank=0
    for col in range(ncols):
        hits=np.flatnonzero(work[rank:,col])
        if not len(hits):
            continue
        row=rank+int(hits[0])
        work[[rank,row]]=work[[row,rank]]
        row_ids[[rank,row]]=row_ids[[row,rank]]
        pivot=int(work[rank,col])
        line=(work[rank,col:]*pow(pivot,-1,p))%p
        work[rank+1:,col:]=(work[rank+1:,col:]-work[rank+1:,col,None]*line[None,:])%p
        cols.append(col)
        rank+=1
        if rank==nrows:
            break
    return row_ids[:rank].tolist(),cols


def sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def main(protocol,output):
    cfg=json.loads(protocol.read_text())
    base=base_array(cfg["witness_seed"],3,500)
    report=[]
    for p in cfg["primes"]:
        for support in cfg["supports"]:
            low,high=support["bins_inclusive"]
            k=np.arange(low,high+1)
            root,matrices=assemble(p,base,k,cfg["lag_families"])
            for label,m in matrices.items():
                rows,cols=witness(m,p)
                report.append(dict(p=p,root=root,support=support["id"],lag_family=label,rows=m.shape[0],
                    phase_dimensions=len(k),rank=len(rows),rank_upper_bound=min(m.shape),
                    pivot_original_rows=rows,pivot_columns=cols,
                    matrix_residue_sha256=hashlib.sha256(m.astype("<i8").tobytes()).hexdigest()))
    result=dict(scope="Finite-field exact structural witness; synthetic only",
                protocol_sha256=sha(protocol),cases=report)
    tmp=output.with_suffix(".partial")
    tmp.write_text(json.dumps(result,indent=2)+"\n")
    tmp.replace(output)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocol",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    main(args.protocol,args.output)
