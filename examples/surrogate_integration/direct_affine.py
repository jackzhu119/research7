"""Independent arithmetic checks for bounded averages of pair credits.

Only anonymous balanced blocks and artificial binary variables are used.
No signal, learned parameter, or individual observation is an input.
"""
from collections import Counter
from decimal import Decimal, ROUND_CEILING, localcontext
from fractions import Fraction as Q
from math import comb, lcm


def bracket_log(integer=800):
    """Certify the log by inverting positive exponential series bounds."""
    with localcontext() as ctx:
        ctx.prec = 96
        scale = 10**36
        y = int(Decimal(integer).ln() * scale)
    lo, hi = Q(y, scale), Q(y+1, scale)
    if not 6 < lo < hi < 7:
        raise ValueError("series specified for log arguments in (6,7)")

    def exp_range(x):
        term = total = Q(1)
        for k in range(1, 101):
            term *= x/k
            total += term
        # From term 101 on, each later ratio is at most x / 102.
        return total, total + term * x / 101 / (1-x/102)
    assert exp_range(lo)[1] < integer < exp_range(hi)[0]
    return lo, hi


def moment_radius(v, length):
    """Risk 1/400, transferred moment 14, dyadic outward rounding."""
    v = Q(v)
    assert v > 0 and length in (1, 2)
    # Integrate a two-sided product-law tail by parts.
    moment = Q(2)
    for i in range(1, 8):
        moment *= i * v * length**2 / 2
    power = 400 * moment
    d = 2**160
    with localcontext() as ctx:
        ctx.prec = 125
        z = (Decimal(power.numerator).ln()-Decimal(power.denominator).ln())/14
        j = int((z.exp()*d).to_integral_value(rounding=ROUND_CEILING))
    assert Q(j-1,d)**14 < power <= Q(j,d)**14
    return moment, power, Q(j,d)


def binary_counts(right, left, m):
    """Return twice the sum of credits for m by m binary comparisons."""
    wins = right * (m-left)
    tied = right * left + (m-right) * (m-left)
    return 2*wins + tied


def direct_law(run_counts, half):
    """Evaluate all intercepts and slopes. No transform or sampling."""
    block_size = 2*half
    slots = block_size * sum(run_counts)
    field = 1 << (slots-1).bit_length()
    multiplier = lcm(*run_counts)
    parts = [multiplier//n for n in run_counts for _ in range(n)]
    denom = 2 * half**2 * multiplier * len(run_counts)
    assert slots >= 16 and min(run_counts) > 0
    # For any three distinct addresses the augmented binary columns are
    # independent. Odd sums have intercept 1, two addresses have nonzero xor.
    quad = [((i % 4 == 3) + ((i//4) % 4 == 3)) % 2 for i in range(slots)]
    signed = Counter()
    small = []
    for slope in range(field):
        bits = [(i & slope).bit_count() % 2 ^ q for i,q in enumerate(quad)]
        scores = [0, 0]
        for k,mult in enumerate(parts):
            pos = block_size*k
            a = sum(bits[pos:pos+half])
            b = sum(bits[pos+half:pos+block_size])
            scores[0] += mult * binary_counts(half-a,b,half)
            scores[1] += mult * binary_counts(a,half-b,half)
        assert sum(scores) == denom
        for x in scores:
            centered = Q(x,denom) - Q(1,2)
            signed[centered] += 1
            if slope < 16:
                small.append(abs(centered))
    assert sum(signed.values()) == 2*field and len(small) == 32
    assert all(signed[x] == signed[-x] for x in signed)
    return signed, min(small)


def low_index_floor(run_counts, half):
    """Factor the four-bit quadratic sum into two two-bit sums."""
    for p in range(2):
        for q in range(2):
            s = sum((-1)**(x*y + x*p + y*q) for x in range(2) for y in range(2))
            assert abs(s) == 2
    # Each aligned 16-slot block contributes the same signed magnitude 4.
    # Any last partial block contributes at worst its length against that.
    start = 0
    result = Q(0)
    for n, multiplicity in Counter(run_counts).items():
        assert start % 16 == 0
        offset = run_counts.index(n)
        assert list(run_counts[offset:offset+multiplicity]) == [n]*multiplicity
        size = n * multiplicity * 2 * half
        whole, extra = divmod(size,16)
        result += Q(4*whole-extra, 4*half*n*len(run_counts))
        start += size
    return result


def center_powers(law, degree):
    """Use weighted raw moments and the binomial expansion."""
    total = sum(law.values())
    raw = [sum(Q(w,total)*Q(x)**i for x,w in law.items()) for i in range(degree+1)]
    mu = raw[1]
    central = [sum(comb(j,k)*(-mu)**(j-k)*raw[k] for k in range(j+1))
               for j in range(1,degree+1)]
    return [mu]+central


def parity_cells():
    result = {}
    for mode in ('full','even'):
        cells = {key: Counter() for key in ('strict','tied')}
        for p in range(5):
            for q in range(5):
                if mode == 'even' and (p+q)%2:
                    continue
                count = comb(4,p) * comb(4,q)
                for label,levels in [('strict',((0,2),(1,3))),('tied',((0,1),(0,1)))]:
                    right = [levels[0][j < p] for j in range(4)]
                    left = [levels[1][j < q] for j in range(4)]
                    doubled = sum(int(x>=y)+int(x>y) for x in right for y in left)
                    cells[label][Q(doubled,32)] += count
        assert all(sum(c.values()) == (256 if mode == 'full' else 128) for c in cells.values())
        result[mode] = {k: list(map(str,center_powers(c,4))) for k,c in cells.items()}
    for k in ('strict','tied'):
        assert result['full'][k][:4] == result['even'][k][:4]
    assert result['full']['strict'][4] != result['even']['strict'][4]
    return result


def binary_sum(ps):
    law = [Q(1)]
    for p in ps:
        law = [a*(1-p) + b*p for a,b in zip(law+[0],[0]+law)]
    assert sum(law) == 1
    return law


def unequal_check():
    # Count positive high bits and negative low bits independently.
    positive = (Q(1,5),Q(3,4))
    negative_low = (Q(3,5),Q(2,3))
    scores = Counter()
    for u,wu in enumerate(binary_sum(positive)):
        for v,wv in enumerate(binary_sum(negative_low)):
            scores[Q(u*v,4)] += wu*wv
    full = center_powers(scores,14)
    parts = []
    for neg in (negative_low,negative_low[::-1]):
        counts = binary_sum([x*y for x,y in zip(positive,neg)])
        parts.append(center_powers({Q(i,2):p for i,p in enumerate(counts)},14))
    means = [item[0] for item in parts]
    assert means[0] != means[1] and sum(means) == 2*full[0]
    for i in range(16):
        r,s,t,u = [(i>>j)&1 for j in range(4)]
        z = Q((r+s)*(t+u),4)-full[0]
        m = Q(r*t+s*u,2)-means[0]
        n = Q(s*t+r*u,2)-means[1]
        assert 2*z == m+n and 2*z**14 <= m**14 + n**14
    upper = sum(p[-1] for p in parts)/2
    assert 0 < full[-1] < upper
    return dict(means=list(map(str,means)), moment=str(full[-1]), bound=str(upper))
