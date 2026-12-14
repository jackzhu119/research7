"""Read sealed measurement vectors without invoking the transformer."""
import ast, hashlib, json, math, struct, zipfile
from pathlib import Path
from collections import Counter
from statistics import median
from projection_counts import limits,verify_small

def readvec(data):
    assert data[:6]==b'\x93NUMPY'
    lengthbytes={(1,0):2,(2,0):4,(3,0):4}[tuple(data[6:8])]
    start=8+lengthbytes
    n=int.from_bytes(data[8:start],'little')
    header=ast.literal_eval(data[start:start+n].decode('ascii').strip())
    assert header['shape']==(500,)
    dtype={'<i8':'q','<i4':'i','<f4':'f','<f8':'d'}[header['descr']]
    vals=struct.unpack('<500'+dtype,data[start+n:])
    assert all(math.isfinite(v) and v>=0 for v in vals)
    return vals

def summary(x):
    return dict(exact_zero=x.count(0),median=median(x),maximum=max(x))

def union(parts):
    names=set(parts[0])
    assert all(set(x)==names for x in parts)
    return {k:sum((x[k] for x in parts),()) for k in sorted(names)}

def count_metrics(v):
    n=len(v['f_ties'])
    detail={}
    for orient in ('f','b'):
        assert all(z<1e-5 for z in v[orient+'_gram'])
        assert all(z==0 for z in v[orient+'_source_discrepancy'])
        assert all(z<=3*499 for z in v[orient+'_ties'])
        assert all(z<=24*249 for z in v[orient+'_fallback'])
    for kind in ('step','reverse'):
        flow=Counter()
        for i in range(n):
            raw,first,last,dbl,final=[v[kind+'_'+key+'_neq'][i] for key in ('raw','first','last','double','final')]
            repeats=v['f_ties'][i]
            if raw==0:
                if kind=='reverse':
                    assert repeats==v['b_ties'][i]
                else:
                    assert repeats==v['f_ties'][i+1 if i%500!=499 else i-499]
                if repeats==0:
                    assert first==0
            assert final<=dbl
            for mode in ('raw','first','last','double','final'):
                k=kind+'_'+mode
                assert 0<=v[k+'_neq'][i]<=1500
                assert (v[k][i]==0)==(v[k+'_neq'][i]==0)
            flow[''.join(str(int(j>0)) for j in [raw,repeats,first,last,dbl,final])]+=1
        assert sum(flow.values())==n
        detail[kind]=dict(sorted(flow.items()))
    return dict(n=n,nonzero_pattern=detail,metrics={k:summary(val) for k,val in v.items()})

def template():
    # Recover only the integer template using the declared generator order.
    import numpy as np
    g=np.random.default_rng(14122026)
    dense=g.integers(-512,513,(3,500))/128.
    half=g.integers(-512,513,(3,251))/128.
    sym=np.concatenate((half,half[:,-2:0:-1]),axis=1)
    blocks=g.integers(0,7,(3,500)).tolist()
    return limits(blocks),{k:hashlib.sha256(z.tobytes()).hexdigest() for k,z in [('dense',dense),('real_gram',sym)]}

def crosscheck(root):
    chk=json.loads((root/'Checkpoint.json').read_bytes())['rows']
    ref=json.loads((root/'Summary.json').read_bytes())
    families=['dense','real_gram','tie_stress']
    names={family+'-'+str(rep) for family in families for rep in range(4)}
    assert set(chk)==set(ref)==names
    checks=verify_small()
    (cut,mirror,repeats),seeds=template()
    shape={}
    grouped={}
    fitted={}
    keyset={tag+'_'+k for tag in ('f','b') for k in ('source_discrepancy','ties','fallback','marginal','gram')}
    keyset|={tag+'_'+k+suffix for tag in ('step','reverse') for k in ('raw','first','last','double','final') for suffix in ('','_neq')}
    for family in families:
        group=[]
        for rep in range(4):
            name=family+'-'+str(rep)
            rec=chk[name]
            assert rec['file']==name+'.npz' and rec['replicate']==rep
            assert rec['key']=='fixed-synthetic-projection-'+family
            assert rec['verification']['n']==5000 and rec['verification']['max_abs']<1e-12
            assert set(rec['source_digest'])=={'f','b'}
            assert all(len(bytes.fromhex(v))==32 for v in rec['source_digest'].values())
            path=root/rec['file']
            assert path.stat().st_size==rec['size'] and hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256']
            with zipfile.ZipFile(path) as z:
                assert not z.testzip() and len(z.namelist())==len(keyset)
                assert set(z.namelist())=={k+'.npy' for k in keyset}
                vals={k:readvec(z.read(k+'.npy')) for k in sorted(keyset)}
            row=count_metrics(vals)
            assert row['metrics']==ref[name]
            shape[name]=row['nonzero_pattern']
            group.append(vals)
            if family in seeds:
                assert seeds[family]==rec['input_sha256']
            else:
                # The raw template at origin zero was checked in the source.
                # Equality at every directed step and every reflection transfers
                # its exact multiplicities to every comparison.
                valid=all(i==0 for i in vals['step_raw_neq']+vals['reverse_raw_neq']) and set(vals['f_ties']+vals['b_ties'])=={repeats}
                note=dict(prerequisites=valid)
                if valid:
                    assert all(x<=ub for x,ub in zip(vals['step_first_neq'],cut))
                    assert max(vals['reverse_first_neq'])<=mirror
                    hits=sum(x==ub for x,ub in zip(vals['step_first_neq'],cut))
                    revhits=vals['reverse_first_neq'].count(mirror)
                    if hits==500:
                        assert revhits==500
                    note.update(cuts_attaining_bound=hits,reversals_attaining_bound=revhits,
                                within_block_strict_certified=hits==500)
                fitted[name]=note
        grouped[family]=count_metrics(union(group))
    assert sum(r['n'] for r in grouped.values())==6000
    return dict(passed=True,groups=grouped,separate_patterns=shape,small_assignment_checks=checks,
                blocks=len(chk),vectors=len(chk)*len(keyset),summary_fields=len(chk)*len(keyset)*3,
                scalar_measurements=500*len(chk)*len(keyset),pattern_bits=['raw_gap','forward_ties','assignment1_gap','assignment24_gap','float64_gap','returned_float32_gap'],
                stress_bounds=dict(cut_total=sum(cut),cut_min=min(cut),cut_max=max(cut),cut_median=median(cut),mirror=mirror,repeats=repeats,blocks=fitted),
                unit='500 dependent cyclic origins per seed per fixture, no human or model scores. Reversal pairs use opposite initial phases.',
                limits='Digest and diagnostic verification only. Full arrays of transformed waveforms were not retained. Exact zero means numerical equality as measured by the parent. Signed-zero bit equality was not tested.')
