"""Analytic synthetic test fixtures. Run with assertions enabled."""
import json
import numpy as np
from endpoint_signs import grid,gram,signed_components,orbit_summary,feature_injectivity


def test():
    if not __debug__:
        raise RuntimeError("Assertions are required")
    x=grid()
    t=np.arange(500)
    spectra=[]
    output={}
    h=np.hamming(51)
    for (family,c,b,j),v in x.items():
        dc,ny=signed_components(v.astype(float))
        assert np.array_equal(v-2*ny,x[family,c,-b,j])
        assert np.array_equal(np.roll(v,25,axis=1),x[family,c,-b,j])
        assert np.array_equal(v-2*dc,x[family,-c,b,j])
        other=gram(x[family,c,-b,j])
        spectra.append(float(np.linalg.norm(gram(v)-other)/np.linalg.norm(other)))
        y=np.convolve(v[0]+v[2]/2,h,mode='same')/h.sum()
        output[family,c,b,j]=.5+.5*np.tanh(y)
    assert len(x)==200 and max(spectra)<1e-12
    s=orbit_summary(output)
    assert max(v.get('interior_pair_identity_error',0) for v in s.values())<1e-12
    assert s['even_0']['time_reversal_error']<1e-12
    # A symmetric zero-sum filter can still respond to a constant on a finite interval.
    h0=np.array([1.,-2.,1.])
    q=np.convolve(np.ones(10),h0,mode='same')
    assert q[0]==q[-1]==-1 and np.all(q[1:-1]==0)
    w=np.vstack([np.eye(3),np.zeros((1,3))])
    gains=feature_injectivity(w,h0[None,:])
    assert gains['dc']['centered_gain_min']==0 and gains['nyquist']['centered_gain_min']>0
    # A bounded pointwise nonlinearity can distinguish sign while the
    # two uniform interior contributions cancel. Use all 2^4 binary cycles.
    from itertools import product
    checked=0
    for atoms in product((0.,1.),repeat=4):
        z=np.asarray(atoms*2)
        vals=[]
        for j in range(8):
            u=np.roll(z,j)
            u=u+(-1.)**(np.arange(8)+j)/4
            w=np.pad(u,(1,1))
            vals.append(np.tanh(.2+w[1:9]+.7*(w[:8]+w[2:])))
        delta=np.mean(vals[::2],axis=0)-np.mean(vals[1::2],axis=0)
        assert abs(delta[1:-1].sum())<1e-12
        checked+=1
    return dict(cases=len(x),binary_cycles=checked,max_nyquist_gram_error=max(spectra),
                centered_filter_edge_example=q.tolist(),synthetic_reference=s,passed=True)


if __name__=='__main__':
    print(json.dumps(test(),indent=2,allow_nan=False))
