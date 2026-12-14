"""Signed DC and Nyquist tests for a finite, centered, local probability map."""
from itertools import product
import numpy as np


def signed_components(x):
    """Return the two real Fourier contributions, each in time coordinates."""
    if x.shape[-1] % 2:
        raise ValueError("An even length is required")
    u = (-1.)**np.arange(x.shape[-1])
    return x.mean(-1, keepdims=True), (x*u).mean(-1, keepdims=True)*u


def grid():
    """Dyadic signals with an odd-period background and independent endpoint signs.

    Each channel of the integer background sums to zero on a period of 25.
    Its other real endpoint vanishes on an even number of periods. A shift of
    25 samples flips exactly the Nyquist vector. Every sign is common across
    channels at the corresponding bin, so bin outer products are unchanged.
    """
    j = np.arange(25)
    t = np.arange(500)
    dc = np.array([4, -3, 2])[:, None]
    ny = np.array([3, 2, -4])[:, None] * (-1)**t
    out = {}
    for family, delays, signs in [('lag', (0, 2, 5), (0, 1, -1)), ('even', (0, 0, 0), (0,))]:
        w = np.array([2*np.pi*(j-s)/25 for s in delays])
        amp = np.array([16, 13, 9])[:, None]
        a = np.rint(amp*np.cos(w)+np.array([3, -5, 7])[:, None]*np.cos(2*w)).astype(int)
        a[:, 0] -= a.sum(axis=1)
        assert not np.any(a.sum(axis=1))
        if family == 'even':
            assert np.array_equal(a, a[:, (-j) % 25])
        for c, b, k in product(signs, (1, -1), range(25)):
            base = a[:, (t+k) % 25]
            assert np.all(base[:, ::2].sum(1)==0) and np.all(base[:, 1::2].sum(1)==0)
            out[family,c,b,k] = ((base + c*dc + b*ny)/16.).astype(np.float32)
    return out


def gram(x):
    f = np.fft.rfft(x.astype(float), axis=-1)
    return f[:, None]*f[None, :].conj()


def feature_injectivity(spatial, filters):
    """Check whether first-stage feature centering annihilates both signs.

    On an interior sample the response to an endpoint vector v is the
    outer product h_e (Wv)^T times 1 or (-1)^t. h_e is the FIR response
    at zero or pi. Centering the whole flattened feature vector removes
    only its scalar mean. The orthogonal projection that subtracts each
    filter's spatial mean gives the lower gain bound ||h_e|| sigma_min(PW).
    With strictly positive epsilon the map r -> r/sqrt(r*r/m+epsilon)
    increases strictly. Layer normalization with no zero affine scale
    therefore identifies two inputs exactly iff their centered vectors agree.
    Subsequent nonlinear stages can still erase a response.
    """
    W, h = np.asarray(spatial, float), np.asarray(filters, float)
    if h.shape[1] % 2 != 1 or W.shape[0] < W.shape[1]:
        raise ValueError("Require an odd kernel length and tall spatial matrix")
    s = np.linalg.svd(W-W.mean(0), compute_uv=False)[-1]
    k = np.arange(h.shape[1])-h.shape[1]//2
    result = {}
    for name, basis in [('dc', np.ones(len(k))), ('nyquist', (-1.)**k)]:
        response = h@basis
        mat = np.einsum('j,ik->jik', response, W).reshape(-1, W.shape[1])
        direct = np.linalg.svd(mat-mat.mean(0), compute_uv=False)[-1]
        lower = np.linalg.norm(response)*s
        assert direct + 1e-12 >= lower
        result[name] = dict(projected_gain_lower=float(lower), centered_gain_min=float(direct),
                            filter_norm=float(np.linalg.norm(response)))
    return result


def orbit_summary(probability, radius=25):
    """Compare cyclic orbits of a bounded shared local readout without refitting.

    Even length N, odd temporal width 2r+1, symmetric zero padding.
    For independent uniform interior phases a one-sample circular shift
    maps the positive Nyquist law to its negative, other invariants fixed.
    For each adjacent pair of fully interior positions, shifting by +1
    at one and -1 at the other interchanges the expected local responses.
    Both shifts have the required law. There are N-2r interior positions,
    an even number. Hence the expected change of the full mean is exactly
    the contribution of the two edges, bounded by 2r/N for [0,1] outputs.
    The coupling also holds on a uniform finite phase set stable under
    the induced shifts, such as the 25 phases below. No rank or AUROC
    bound follows from an expectation identity for mean probabilities.
    """
    results = {}
    for family,c in [('lag', 0), ('lag', 1), ('lag', -1), ('even', 0)]:
        a,b = [np.stack([probability[family,c,z,k] for k in range(25)]).astype(float)
               for z in (1,-1)]
        n = a.shape[1]
        assert 0 < 2*radius < n and n%2==0 and min(a.min(),b.min())>=0 and max(a.max(),b.max())<=1
        middle = slice(radius, n-radius)
        diff = a-b
        pair = diff.mean(0)[middle].reshape(-1,2).sum(1)
        results[family+'_'+str(c)] = dict(
            ny_mean=float(diff.mean()), ny_max_abs_per_phase=float(abs(diff.mean(1)).max()),
            interior_mean_contribution=float(diff[:,middle].sum()/diff.size),
            edge_mean_contribution=float((diff[:,:radius].sum()+diff[:,-radius:].sum())/diff.size),
            interior_pair_identity_error=float(abs(pair).max()),
            ny_bound_for_uniform_orbit=2*radius/n)
        if family=='even':
            results['even_0']['time_reversal_error']=float(abs(a-b[(1-np.arange(25))%25,::-1]).max())
    for z in [1,-1]:
        diff = np.stack([probability['lag',1,z,k].astype(float)-probability['lag',-1,z,k]
                         for k in range(25)])
        results['dc_at_ny_'+str(z)] = dict(dc_mean=float(diff.mean()),
                      dc_max_abs_per_phase=float(abs(diff.mean(1)).max()))
    return results
