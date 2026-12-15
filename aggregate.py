"""Use after the full input panel has been sealed. No trial-level inference."""
import csv, json, hashlib
from pathlib import Path
import numpy as np
from scipy.stats import t
from integration import diagnostics
from direct import verify

def sha(p):
    with open(p,"rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def summary(values):
    v = np.asarray(values,dtype=float)
    mid = v.mean()
    width = t.ppf(.975,len(v)-1) * v.std(ddof=1) / np.sqrt(len(v))
    boot = np.random.default_rng(20261214).choice(v,size=(10000,len(v))).mean(axis=1)
    return dict(n=len(v),mean=float(mid),t95=[float(mid-width),float(mid+width)],
                bootstrap95=np.quantile(boot,[.025,.975]).tolist(),positive=int(sum(v>0)),
                zero=int(sum(v==0)),negative=int(sum(v<0)),sd=float(np.std(v,ddof=1)))

def analyze(folder, archived_subjects, side):
    """Read a sealed run and the original four-draw participant table."""
    receipt = json.loads((folder/'Completion.json').read_text())
    assert receipt['phase']=='complete' and receipt['participants']==61
    assert receipt['old_table_sha256']==sha(archived_subjects)
    with open(archived_subjects) as f:
        old = {r["subject"]:r for r in csv.DictReader(f)}
    people = [f'E{i:02}' for i in range(1,32)] + [f'P{i:03}' for i in range(1,31)]
    assert set(old)==set(people)==set(receipt['outputs'])
    records, delta, quality = [], 0., {}
    counts = {'E':np.zeros(2,int),'P':np.zeros(2,int)}
    for who in people:
        p = folder/'panels'/(who+'.npz')
        assert sha(p)==receipt['outputs'][who]['sha256']
        with np.load(p,allow_pickle=False) as obj:
            assert str(obj['fingerprint'])==receipt['fingerprint']
            assert list(obj['draws'])==list(range(12000,12032))
            assert list(obj['models'])==[13,29,47,71,101]
            x, y, z, qc = [obj[k] for k in ('intact','y','scores','qc')]
            assert z.shape==(2,5,len(y),32) and x.shape==(5,len(y))
            assert qc.shape==(2,len(y),32,4) and np.isfinite(qc).all()
            assert len(set(obj['keys']))==len(y) and all(k.split('/')[0]==who for k in obj['keys'])
        counts[who[0]] += np.bincount(y,minlength=2)
        for j,arm in enumerate(('projected','phase')):
            quality.setdefault(who[0]+'_'+arm,[]).append(qc[j].reshape(-1,4))
            vals = []
            for k in range(5):
                a,b = diagnostics(y,x[k],z[j,k]),verify(y,x[k],z[j,k])
                assert a.keys()==b.keys()
                delta=max(delta,max(abs(a[key]-b[key]) for key in a))
                vals.append(a)
            m = {name:float(np.mean([v[name] for v in vals])) for name in vals[0]}
            m['draw_bridge']=m['randomized']-float(old[who][arm])
            m['archived_gap']=float(old[who]['original'])-float(old[who][arm])
            assert abs(m['intact']-float(old[who]['original']))<1e-12
            assert abs(m['archived_gap']-m['residual']-m['order_effect']-m['draw_bridge'])<1e-12
            assert abs(m['brier_randomized']-m['brier_integrated']-31*m['brier_draw_variance']/32)<1e-12
            m['half_difference']=m['residual_half1']-m['residual_half2']
            m['half_disagreement']=abs(m['half_difference'])
            records.append(dict(subject=who,arm=arm,**m))
    assert counts['E'].tolist()==[1260,1260] and counts['P'].tolist()==[683,667]
    assert delta<1e-12
    groups={}
    for c in 'EP':
        a = [r for r in records if r['subject'][0]==c and r['arm']=='projected']
        b = [r for r in records if r['subject'][0]==c and r['arm']=='phase']
        assert [r['subject'] for r in a]==[r['subject'] for r in b]
        groups[c]={arm:{k:summary([r[k] for r in rows]) for k in m}
                   for arm,rows in [('projected',a),('phase',b)]}
        groups[c]['integrated_projected_minus_phase']=summary([p['integrated']-q['integrated'] for p,q in zip(a,b)])
    q={}
    for name, arr in quality.items():
        raw = np.concatenate(arr)
        q[name]=dict(trial_draws=len(raw),columns=['cross_error','marginal_error','abs_circular_similarity','covariance_error'],
                     min_median_max=np.quantile(raw,[0,.5,1],axis=0).tolist())
    side.mkdir(exist_ok=False)
    with (side/'Participants.csv').open('w',newline='') as out:
        writer=csv.DictWriter(out,fieldnames=records[0].keys())
        writer.writeheader()
        writer.writerows(records)
    ans=dict(units="AUROC fractions, multiply by 100 for points. Brier in squared probability units.",
             primary="E / projected / residual",groups=groups,fidelity=q,
             rank_vs_pair_and_brier_max_error=delta,checked_model_blocks=610,
             participants_sha256=sha(side/'Participants.csv'),completion_sha256=sha(folder/'Completion.json'))
    (side/'Results.json').write_text(json.dumps(ans,indent=2,allow_nan=False))
    return ans

if __name__=='__main__':
    import sys
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    analyze(*map(Path,sys.argv[1:]))
