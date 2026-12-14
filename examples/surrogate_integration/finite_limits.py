"""Finite surrogate draws. Analytical checks only. No neural inference."""
from fractions import Fraction as F
from math import comb, log, sqrt
from operator import index


def margin_bias(draws, delta):
    """Minimax absolute bias for ranking two mean scores with a separated gap.

    Assume D independent draws from each of two independent [0,1] laws.
    The target is H(E[R]-E[L]), H(0)=1/2. Allow either equality of the
    means or an absolute mean gap >= delta. Estimates take values in [0,1].
    At delta=0 the supremum is understood by taking gaps down to zero.

    Lower bound. Take R~Bern(p), L~Bern(1-p), p=(1+delta)/2, and reverse
    the two laws. For nonzero delta, any bounded estimate is a randomized
    test of these two alternatives with its two errors equal to the two
    absolute biases. The equal-prior testing bound is the lower binomial
    tail of 2D observations R and 1-L, with half the mass at D. For p=1
    the bound is zero. For any fixed D even unbounded integrable corrections
    cannot be universally unbiased on all gaps. Their expectation on this
    Bernoulli family is a polynomial in p and the target jumps at 1/2.

    Attainment, as a proof device. Independently round each observation
    x to Bern(x), average out the extra rounding and count a tied sum as
    half. The resulting expected rank depends only on the two means. Write
    p=E[R], q=1-E[L], d=p+q-1>=0, with reversed labels for negative d.
    A single rounded pair gives a step +1,0,-1 with probabilities
    a=pq, 1-a-b, b=(1-p)(1-q). At fixed d, a=b+d. For S the sum of D-1
    other steps, the derivative in b of the expected half-tie rank is
    D*(Pr(S=-1)-Pr(S=1))/2 <= 0. Reflect each path, using a>=b, to see
    the sign, including the limiting case b=0. Thus the maximum bias
    occurs at maximum b, i.e. p=q=(1+d)/2. Monotone binomial coupling
    then puts the worst separated gap at delta. At zero gap the rounded
    law is symmetric and exactly unbiased. This bounds bias for the best worst-case rule. The ordinary
    sample rank can behave differently, as shown by rare_event.
    """
    D, delta = index(draws), F(delta)
    if D < 1 or not 0 <= delta <= 1:
        raise ValueError('Invalid draws or gap')
    p = (1+delta)/2
    def mass(k):
        return comb(2*D, k)*p**k*(1-p)**(2*D-k)
    return sum(mass(k) for k in range(D)) + mass(D)/2


def signed_step_rank(draws, p, q):
    """Expected half-tie rank of the proof construction, by convolution."""
    p, q = F(p), F(q)
    if not (0 <= p <= 1 and 0 <= q <= 1 and index(draws) >= 1):
        raise ValueError('Invalid probabilities')
    a, b = p*q, (1-p)*(1-q)
    coeff = [F(1)]
    for _ in range(draws):
        tmp = [F(0)]*(len(coeff)+2)
        for k, prob in enumerate(coeff):
            tmp[k] += b*prob
            tmp[k+1] += (1-a-b)*prob
            tmp[k+2] += a*prob
        coeff = tmp
    return sum(coeff[draws+1:])+coeff[draws]/2


def rare_event(draws):
    """Right scores Bern(p), left constant p/2 or p, p=1/(100D).

    Any success puts the empirical right mean above either left value.
    Thus the ordinary sample rank can have absolute bias tending to one
    as p decreases to zero at fixed D, for strictly positive mean gaps.
    The single-draw concordance and its crossed empirical version have
    expectation p in both cases. Subtracting the latter leaves the entire
    mean-rank bias in the expected order contrast.
    """
    D = index(draws)
    if D < 1:
        raise ValueError('Invalid draws')
    p = F(1,100*D)
    empirical = 1-(1-p)**D
    return dict(p=p, empirical_rank_expectation=empirical,
                positive_gap_rank_bias=empirical-1, tie_rank_bias=empirical-F(1,2),
                finite_order_expectation=empirical-p, positive_gap_order_limit=1-p)


def matching_proxy(blocks, draws, *, independent_draws=True):
    """Proxy V for Pr(|estimate-expectation|>=x) <= 2 exp(-2 x^2/V).

    Each disjoint block lists (fixed weight, n_right, n_left). A concordance
    is in [0,1] and can average arbitrarily dependent fits. Condition on
    all signals, preprocessing, labels and fitted nets. Assume independent
    randomization across physical trials. No i.i.d. participants required.

    For matched T, compare all pairs within each draw. For crossed C,
    compare all right draws against all left draws. A uniform maximum-size
    bipartite matching has conditional mean equal to that complete average.
    Center EACH edge by its own unconditional mean before random matching.
    This matters for heterogeneous trials. Jensen bounds the mgf of the
    full centered average by the mgf of the centered matching. Conditional
    on the selected indices, matched edges use disjoint random inputs.
    Hoeffding's lemma for w/(D*min(n,m)) times each bounded edge gives
    exp(lambda^2 V/8), including the product across blocks. Optimize the
    Chernoff bound in both directions. T uses D independent matchings.
    C uses one matching of the two expanded sets of D*n and D*m records.
    With arbitrary within-trial draw dependence, first collapse the draw
    comparisons per physical pair to one bounded entry, then match trials.
    Equal draw marginals within each trial ensure a common T,C target.
    """
    D = index(draws)
    if D < 1 or not blocks or sum(F(w) for w,_,_ in blocks) != 1:
        raise ValueError('Require positive D and weights summing to one')
    total = F(0)
    for w,n,m in blocks:
        n, m, w = index(n), index(m), F(w)
        if min(n,m) < 1 or w < 0:
            raise ValueError('Invalid block')
        total += w*w/min(n,m)
    return total / (D if independent_draws else 1)


def radius(proxy, family, alpha=F(1,20)):
    if not 0 < alpha < 1 or index(family) < 1 or proxy <= 0:
        raise ValueError('Invalid uncertainty parameters')
    return sqrt(float(proxy)*log(2*family/float(alpha))/2)
