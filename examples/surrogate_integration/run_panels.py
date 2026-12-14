"""Resumable CPU worker. Only new surrogate scores are computed in this stage."""
import datetime as dt
import fcntl
import hashlib
import json
import os
from pathlib import Path
import resource
import sys
import time
import traceback

def now():
    return dt.datetime.now(dt.timezone.utc).isoformat()

def sha(path):
    with open(path,'rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def atomic(path, data):
    tmp = path.with_suffix('.tmp')
    with tmp.open('w') as f:
        json.dump(data,f,indent=2,allow_nan=False)
        f.flush()
        os.fsync(f.fileno())
    tmp.replace(path)

def identity():
    proc = Path('/proc')
    return dict(pid=os.getpid(),boot_id=(proc/'sys/kernel/random/boot_id').read_text().strip(),
                unix_start_ticks=(proc/'self/stat').read_text().split(') ')[1].split()[19],
                started_utc=now())

def main(work, expected):
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    work=work.resolve()
    study=work.parent
    manifest=study/'private'/'Manifest.json'
    if sha(manifest)!=expected:
        raise RuntimeError("Manifest mismatch")
    desc=json.loads(manifest.read_text())
    plan=study/'public'/'Protocol.json'
    if sha(plan)!=desc['plan_sha256']:
        raise RuntimeError("Plan mismatch")
    work.mkdir(exist_ok=True)
    panels=work/'panels'
    panels.mkdir(exist_ok=True)
    lock=(work/'run.lock').open('a')
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    if (work/'Completion.json').exists():
        raise SystemExit("Sealed job, do not rerun")
    if (work/'Execution.json').exists():
        old=json.loads((work/'Execution.json').read_text())
        if old['fingerprint']!=expected:
            raise RuntimeError("Different run in folder")
        prev=work/('Prior-'+sha(work/'Execution.json')+'.json')
        (work/'Execution.json').replace(prev)
    receipt=dict(job=desc['study'],fingerprint=expected,plan_sha256=desc['plan_sha256'],
                 code_sha256=sha(__file__),phase='validating',active=True,**identity())
    checkpoint=work/'Checkpoint.json'
    outputs={}
    def enqueue(phase):
        sealed={k:dict(size=p.stat().st_size,sha256=sha(p)) for k in
                ['Execution.json','Checkpoint.json','Completion.json','Error.json']
                if (p:=work/k).is_file()}
        atomic(work/'Sync-Outbox.json',dict(fingerprint=expected,updated_utc=now(),
               pending_main_drive=True,public_release='restricted person-level outputs and execution logs',
               phase=phase,files=sealed,panels=outputs))
    launch=time.monotonic()
    atomic(work/'Execution.json',receipt)
    enqueue('validating')
    try:
        for group in ('code','inputs'):
            for path,meta in desc[group].items():
                p=study/path
                if p.stat().st_size!=meta['size'] or sha(p)!=meta['sha256']:
                    raise ValueError('Different input bytes for '+path)
        import numpy as np
        from assay import MODELS, REPS, SUBJECTS, load_assets, original, panel, prepared
        root=Path(desc['pilot_root'])
        spec,nets,ref=load_assets(root)
        assert list(REPS)==desc['draw_ids'] and list(MODELS)==desc['models']
        assert SUBJECTS==list(desc['people'])
        if checkpoint.exists():
            ck=json.loads(checkpoint.read_text())
            assert ck['fingerprint']==expected
            outputs.update(ck['outputs'])
            assert set(outputs)<=set(SUBJECTS)
            for sub,v in outputs.items():
                assert sha(panels/(sub+'.npz'))==v['sha256']
        receipt.update(phase='running',n_people=len(SUBJECTS),n_completed=len(outputs))
        atomic(work/'Execution.json',receipt)
        for sub in SUBJECTS:
            if sub in outputs:
                continue
            dest=panels/(sub+'.npz')
            z,keys,y=prepared(spec,sub,ref)
            entry=desc['people'][sub]
            assert hashlib.sha256('\n'.join(keys).encode()).hexdigest()==entry['keys']
            assert hashlib.sha256(y.tobytes()).hexdigest()==entry['labels']
            assert np.bincount(y,minlength=2).tolist()==entry['lr']
            if not dest.exists():
                x=original(root,sub,keys,y)
                v,q=panel(z,keys,nets)
                assert np.isfinite(x).all() and x.shape==(5,len(y))
                temp=dest.with_suffix('.part')
                with temp.open('wb') as f:
                    np.savez_compressed(f,fingerprint=expected,keys=keys,y=y,intact=x,
                                        models=MODELS,draws=list(REPS),scores=v,qc=q)
                    f.flush()
                    os.fsync(f.fileno())
                temp.replace(dest)
            with np.load(dest,allow_pickle=False) as data:
                assert str(data['fingerprint'])==expected and np.array_equal(data['keys'],keys)
                assert np.array_equal(data['y'],y) and list(data['models'])==list(MODELS)
                assert list(data['draws'])==list(REPS) and data['scores'].shape==(2,5,len(y),32)
                assert data['qc'].shape==(2,len(y),32,4) and data['intact'].shape==(5,len(y))
                assert all(np.isfinite(data[k]).all() for k in ('scores','qc','intact'))
            outputs[sub]=dict(n=len(y),size=dest.stat().st_size,sha256=sha(dest),sealed_utc=now())
            atomic(checkpoint,dict(fingerprint=expected,updated_utc=now(),outputs=outputs))
            receipt.update(n_completed=len(outputs),updated_utc=now())
            atomic(work/'Execution.json',receipt)
            enqueue('running')
            print(now(),'sealed',len(outputs),'of',len(SUBJECTS),'people',flush=True)
        assert len(outputs)==61 and sum(r['n'] for r in outputs.values())==3870
        for sub,v in outputs.items():
            assert sha(panels/(sub+'.npz'))==v['sha256']
        receipt.update(active=False,phase='complete',finished_utc=now(),participants=61,
                       n_trials=3870,new_forward_trials=2*5*3870*32,
                       checkpoint_sha256=sha(checkpoint),wall_seconds_this_attempt=time.monotonic()-launch,
                       cpu_seconds_this_attempt=time.process_time(),
                       max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                       old_table_sha256=desc['inputs'][desc['archived_table']]['sha256'])
        atomic(work/'Completion.json',dict(**receipt,outputs=outputs))
        atomic(work/'Execution.json',dict(**receipt,output_sha256=sha(work/'Completion.json')))
        enqueue('complete_awaiting_independent_verification')
    except BaseException:
        receipt.update(active=False,phase='failed',finished_utc=now())
        if (work/'Error.json').exists():
            (work/'Error.json').replace(work/('PriorError-'+sha(work/'Error.json')+'.json'))
        atomic(work/'Error.json',dict(**receipt,error=traceback.format_exc()))
        atomic(work/'Execution.json',receipt)
        enqueue('failed')
        raise

if __name__=='__main__':
    main(Path(sys.argv[1]),sys.argv[2])
