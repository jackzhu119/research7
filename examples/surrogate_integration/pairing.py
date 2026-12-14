"""Finite-draw AUROC pairing identities. No classifier or data reader.

A block is a complete right x left comparison. Array axes are trial, fit,
draw. A trial gets ONE uniform random permutation, shared across its fits.
Trial permutations are independent, even when trial scores are correlated.
This defines a conditional randomization on a *fixed* score panel.
"""
from fractions import Fraction as Q
from operator import index

import numpy as np


def sharp_variance(draws):
    """Supremum for the mean matched concordance of one physical pair."""
    draws = index(draws)
    if draws < 2:
        raise ValueError("At least two draws required")
    return Q(draws + 1, 12 * draws**2)


def strict_energy(cuts):
    """Exact squared Frobenius norm of double-centered nested binary rows.

    For d draws let k_i be sorted row win counts against sorted left scores.
    With J = I - 11'/d, row-difference expansion of ||J H J||^2 gives
      sum_{i<j} (k_j-k_i)(d-k_j+k_i)/d^2.
    Substitute k_i=i+u_i. The linear coefficient of u_i vanishes since
      sum_{h=1}^i (d-2h) = sum_{h=1}^{d-1-i} (d-2h).
    The quadratic remainder is -sum_{i<j}(u_i-u_j)^2/d^2.
    At k_i=i the sum is sum_{h=1}^{d-1} h(d-h)^2/d^2 = (d^2-1)/12.
    The bound is attained by alternating strict ranks. A half tie averages
    the strict and weak comparison matrices. Their squared norms, as well
    as those of different fits, combine by convexity after centering.
    """
    k = tuple(map(index, cuts))
    d = len(k)
    if d < 2 or tuple(sorted(k)) != k or k[0] < 0 or k[-1] > d:
        raise ValueError("Expected sorted win counts between zero and d")
    u = [x-i for i, x in enumerate(k)]
    loss = Q(d*sum(x*x for x in u)-sum(u)**2, d*d)
    return Q(d*d-1, 12)-loss


def block(right, left):
    """Exact conditional mean and variance as fractions, including half ties.

    For a physical right-left pair let H[a,b] average fit concordances
    when the right draw is a and the left draw is b. Matched concordance
    averages H along one uniform relative permutation. Its expectation
    is the full matrix mean. Row and column terms contribute constants.
    For the double-centered matrix B the diagonal second-moment terms for
    the sum of d selected entries give ||B||^2/d. Off-diagonal terms give
    ||B||^2/(d(d-1)) since every row and column sums to zero. Dividing by
    d^2 gives ||B||^2/(d^2(d-1)). Distinct physical pairs are uncorrelated:
    disjoint pairs use independent permutations. For one shared trial,
    condition on its permutation. The other two permutations are independent
    and both conditional means are constant. This argument does not imply
    joint independence on a cycle, nor independent human observations.
    """
    a, b = np.asarray(right), np.asarray(left)
    if a.ndim != 3 or b.ndim != 3 or a.shape[1:] != b.shape[1:]:
        raise ValueError("Expected arrays [trials, fits, draws] with common fits and draws")
    n, fits, d = a.shape
    m = len(b)
    if not (n and m and fits and 2 <= d <= 64 and fits <= 64 and m <= 1024):
        raise ValueError("Unsupported size for this bounded integer implementation")
    if a.dtype.kind not in 'iuf' or b.dtype.kind not in 'iuf':
        raise ValueError('Expected real numeric scores')
    if not (np.isfinite(a).all() and np.isfinite(b).all()):
        raise ValueError("Nonfinite input")
    # K = 2 * fits * H. Accumulate each comparison before centering.
    grand = diagonal = ss = 0
    for x in a:
        k = np.zeros((m, d, d), dtype=np.int64)
        for j in range(fits):
            u, v = x[j][None, :, None], b[:, j, None, :]
            k += u > v
            k += u >= v
        sums = k.sum(axis=(1, 2))
        grand += int(sums.sum())
        diagonal += int(np.trace(k, axis1=1, axis2=2).sum())
        centered = d*d*k - d*(k.sum(axis=1, keepdims=True) + k.sum(axis=2, keepdims=True)) + sums[:, None, None]
        # d^2 B in units of 1/(2 fits). Maximum entry is 2*d^2*(2 fits).
        ss += int(np.square(centered).sum())
    scale = 2*fits
    pairs = n*m
    t = Q(diagonal, pairs*scale*d)
    c = Q(grand, pairs*scale*d*d)
    var = Q(ss, pairs**2 * scale**2 * d**6 * (d-1))
    ceiling = sharp_variance(d)/pairs
    if not (0 <= var <= ceiling and 0 <= t <= 1 and 0 <= c <= 1):
        raise ArithmeticError("Concordance or variance outside proven range")
    return dict(matched=t, all_combinations=c, pairing=c-t, variance=var,
                variance_bound=ceiling, physical_pairs=pairs)


def combine(parts):
    """Equal-weight average of disjoint blocks with independent permutations."""
    n = len(parts)
    if n == 0:
        raise ValueError("Empty group")
    names = ("matched", "all_combinations", "pairing", "variance", "variance_bound")
    return {k: sum((v[k] for v in parts), Q(0))/(n*n if k.startswith('variance') else n)
            for k in names}
