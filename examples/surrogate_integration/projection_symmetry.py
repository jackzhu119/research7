"""Synthetic checks on cyclic and reflected rank restoration.

Let P advance the sample origin by one, or reverse time end to end.
Sorted targets are unchanged by P. On a block of current values tied
between ranks a and b, stable sorting assigns the target slice in
increasing time order. After applying P, the same indices appear in a
permutation of that order. The two assignments agree exactly iff the
target values are constant on each cycle of this permutation. For a
one-step cut, only the tie block containing sample zero can be rotated,
by one place. In the reversal case a sorted slice must be a palindrome.
Both nontrivial cases therefore require a constant slice.

In the spectral update, rotate the target factor and the ordered
waveform together. Their complex inner product is unchanged, or
conjugated under reflection. Taking its unit direction, with unity at
zero and both real endpoints, commutes with both operations. Thus exact
equivariance follows by induction if each rank assignment commutes.
A failure at one step need not survive the next projection. Time reversal
also conjugates the full cross-periodogram. It keeps it fixed only when
the cross-periodogram is real. These statements are about paired inputs
and paired initial phases, with no assumption of invariance to changing
one Fourier sign while holding every other Fourier coefficient fixed.
"""
from itertools import permutations, product
import numpy as np


def scatter(values, current):
    """Place already sorted amplitudes at the ordered time indices."""
    order = np.argsort(current, axis=-1, kind='stable')
    out = np.empty_like(values)
    np.put_along_axis(out, order, values, axis=-1)
    return out


def trace(x, initial, steps=24):
    if x.shape != initial.shape or x.ndim != 3 or x.shape[-1] % 2 or steps < 1:
        raise ValueError('Require matching batched even-length signals')
    factors = np.fft.rfft(x, axis=-1)
    active = np.any(factors != 0, axis=1)
    levels = np.sort(x, axis=-1)
    curr = initial
    fallback = np.zeros(len(x), np.int64)
    for i in range(steps):
        assignment = scatter(levels, curr)
        if i == 0:
            first = assignment
        raw = np.fft.rfft(assignment, axis=-1)
        inner = np.sum(raw * np.conjugate(factors), axis=1)
        radius = np.abs(inner)
        fallback += ((radius[:,1:-1] == 0) & active[:,1:-1]).sum(axis=1)
        rotation = np.ones(inner.shape, dtype=complex)
        nz = radius != 0
        np.divide(inner, radius, out=rotation, where=nz)
        rotation[:,(0,-1)] = 1
        curr = np.fft.irfft(factors * rotation[:,None,:], n=x.shape[-1], axis=-1)
    return first, assignment, curr, fallback


def criterion(values, signal, perm):
    """Check constancy on cycles via the two within-block orders."""
    start = 0
    for t in sorted(set(signal)):
        idx = [i for i,x in enumerate(signal) if x == t]
        new = [i for i in perm if signal[i] == t]
        for k,i in enumerate(new):
            if values[start+k] != values[start+idx.index(i)]:
                return False
        start += len(idx)
    return True


def self_test():
    # Vectorized scatter check against an independent tie-block condition.
    n=4
    cases=0
    failures=0
    for y in [(0,1,2,3),(0,0,2,3),(1,1,1,1)]:
        x = np.array(list(product(range(3),repeat=n)))
        v = np.tile(y,(len(x),1))
        a = scatter(v,x)
        for p in permutations(range(n)):
            b = scatter(v,x[:,p])
            ok = np.all(a[:,p] == b,axis=1)
            predicted = [criterion(y,row,p) for row in x]
            assert np.array_equal(ok,predicted)
            cases += len(x)
            failures += int((~ok).sum())
    assert 0 < failures < cases
    # A single sign reversal preserves all bin energies yet changes the
    # target marginal. A joint cyclic shift also flips the sign and
    # leaves the marginal intact.
    z = np.array([0.,1.,2.,4.])
    u = np.fft.rfft(z)
    u[-1] *= -1
    v = np.fft.irfft(u)
    assert np.allclose(abs(u),abs(np.fft.rfft(z)))
    assert not np.array_equal(np.sort(z),np.sort(v))
    assert np.array_equal(np.sort(np.roll(z,-1)),np.sort(z))
    assert np.fft.rfft(np.roll(z,-1))[-1] == u[-1]
    return dict(cases=cases,noncommuting_assignments=failures,flipped_sorted=sorted(v.tolist()))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    print(self_test())
