"""Check stable rank permutations by counting moves without a spectral transform."""
from collections import Counter
from itertools import product


def limits(channels):
    """Upper bounds for each circular cut, and for end-to-end reversal.

    Within an equal-valued run in sorted order, moving the first time
    sample to the back cycles the block containing that sample. No
    other block changes order. A sorted target slice of length m>1
    changes in all m positions exactly when it is strictly increasing.
    For m=1 there are no changes. Summing over all possible cuts of a
    single channel gives the upper bound sum_{m>1} m^2 over tie groups.
    Equality forces strict increase in every nontrivial target slice.

    Reversal reverses each slice. At most 2 floor(m/2) positions can
    change, with equality for distinct values. If the multichannel cut
    bound is attained for every cut the reversal bound is attained too.
    These are assignment statements for a permuted initial array and a
    common target multiset. They make no prediction about later steps.
    """
    width = len(channels[0])
    cuts = [0] * width
    mirror = repeats = total = 0
    for row in channels:
        if len(row) != width:
            raise ValueError('Mismatched channel lengths')
        hist = Counter(row)
        repeats += width - len(hist)
        mirror += sum(2*(m//2) for m in hist.values())
        total += sum(m*m for m in hist.values() if m > 1)
        for i, value in enumerate(row):
            if hist[value] > 1:
                cuts[i] += hist[value]
    assert total == sum(cuts)
    return cuts, mirror, repeats


def verify_small():
    # Independent stable ranking by a pairwise order count.
    def assign(x, y):
        ranks = [sum(v < z or (v == z and j < i) for j, v in enumerate(x))
                 for i, z in enumerate(x)]
        return [y[r] for r in ranks]

    def mismatches(x, y):
        return sum(i != j for i, j in zip(x, y))

    checks = saturate = 0
    for row in product(range(3), repeat=5):
        for target in [(0, 1, 2, 3, 4), (0, 0, 1, 1, 2)]:
            bound, mirror, _ = limits([row])
            differences = []
            for i, cap in enumerate(bound):
                x = row[i:] + row[:i]
                base = assign(x, target)
                m = mismatches(base[1:]+base[:1], assign(x[1:]+x[:1], target))
                r = mismatches(base[::-1], assign(x[::-1], target))
                assert m <= cap and r <= mirror
                if len(set(target)) == 5:
                    assert (m, r) == (cap, mirror)
                differences.append(m)
                checks += 1
            sorted_row = sorted(row)
            strict = all(a != b or c < d for a,b,c,d in
                         zip(sorted_row, sorted_row[1:], target, target[1:]))
            assert (differences == bound) == strict
            if strict:
                assert r == mirror
                saturate += 1
    return dict(cuts_checked=checks, all_cuts_saturated=saturate)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions required")
    print(verify_small())
