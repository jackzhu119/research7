"""Synthetic orbit checks for a real multichannel discrete Fourier transform."""
import json
import numpy as np


def rotate(x, theta):
    z = np.fft.rfft(x, axis=-1)
    assert theta.shape == (z.shape[-1],) and theta[0] == 0
    assert x.shape[-1] % 2 or theta[-1] == 0
    return np.fft.irfft(z*np.exp(1j*theta), n=x.shape[-1], axis=-1)


def direct(x, theta):
    # Independent DFT with explicit conjugate completion and unit scale inverse.
    n = x.shape[-1]
    u = np.arange(n)
    fourier = np.exp(-2j*np.pi*np.outer(u,u)/n)
    mirror = theta[1:] if n%2 else theta[1:-1]
    angles = np.r_[theta,-mirror[::-1]]
    return (((x@fourier)*np.exp(1j*angles))@fourier.conj()).real/n


def matrices(x):
    z = np.fft.rfft(x)
    return z[:,None,:]*z[None,:,:].conj()


def check():
    """One interior phase per bin, common over channels, endpoints unchanged.

    With equal bin outer products, nonzero vectors differ by unit scalars.
    Zero vectors stay zero. Equal signed real endpoints let the phase offsets
    be zero at those bins. For interior offset g, couple theta on the first
    input to theta-g on the second. Both vectors of phases have the same
    ideal product uniform law on the circle and the two outputs coincide.
    This gives equality in law for any fixed readout given these invariants.
    Reusing identical numerical angles across inputs need not give equality.
    """
    rng = np.random.default_rng(241214)
    results = []
    for n in (15,16,500):
        x = rng.normal(size=(3,n))
        g,t = rng.uniform(-np.pi,np.pi,size=(2,n//2+1))
        g[0]=t[0]=0
        if n%2==0:
            g[-1]=t[-1]=0
        y=rotate(x,g)
        a=rotate(x,t)
        b=rotate(y,t-g)
        z=rotate(y,t)
        err=lambda r,s:float(np.linalg.norm(r-s)/np.linalg.norm(r))
        row=dict(n=n,spectral_error=err(matrices(x),matrices(y)),
                 coupled_error=err(a,b),same_angles_difference=err(a,z),
                 direct_transform_error=err(a,direct(x,t)))
        assert max(row[k] for k in ['spectral_error','coupled_error','direct_transform_error'])<1e-10
        assert row['same_angles_difference']>1e-3
        results.append(row)
    # Identical global outer products can still allow perfect hand-label
    # discrimination from a fixed endpoint alone in an artificial example.
    tests=[]
    n=16
    for endpoint in (0,n//2):
        h=np.ones(n) if endpoint==0 else (-1.)**np.arange(n)
        f=np.zeros((3,n//2+1),complex)
        f[:,1]=[1+1j,3,-1]
        f[:,3]=[-2,1j,4]
        x=np.fft.irfft(f,n=n)
        right=x+h
        left=x-h
        chord=err(matrices(right),matrices(left))
        assert chord<1e-12
        for angles in rng.uniform(-np.pi,np.pi,size=(32,2,n//2+1)):
            angles[:,[0,-1]]=0
            r=rotate(right,angles[0])
            l=rotate(left,angles[1])
            assert np.allclose(r@h/n,1) and np.allclose(l@h/n,-1)
        tests.append(dict(bin=endpoint,relative_spectral_error=chord,correct_out_of_32=32))
    return dict(verified=True,seed=241214,coupling=results,endpoint_counterexamples=tests,
                interpretation="Ideal common uniform interior phases with signed real endpoints held fixed. Synthetic examples only.")


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    print(json.dumps(check(),indent=2))
