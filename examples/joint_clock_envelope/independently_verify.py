from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil


def vertices_for(inequalities):
    points = set()
    for (a, b, c), (d, e, f) in combinations(inequalities, 2):
        determinant = a * e - b * d
        if not determinant:
            continue
        offset = (c * e - b * f) / determinant
        drift = (a * f - c * d) / determinant
        if all(x * offset + y * drift <= z for x, y, z in inequalities):
            points.add((offset, drift))
    return points


def independently_feasible_vectors(fixture):
    lo, hi = (Q(t) for t in fixture["offset"])
    slow, fast = (Q(t) for t in fixture["drift"])
    unit, zero = Q(1), Q(0)
    calibration = [
        (unit, zero, hi), (-unit, zero, -lo),
        (zero, unit, fast), (zero, -unit, -slow),
    ] + [tuple(map(Q, h)) for h in fixture["upper_halfplanes"]]
    bracket_corners = list(product((lo, hi), (slow, fast)))
    trials = [(Q(t["nominal"]), Q(t["elapsed"])) for t in fixture["trials"]]
    cells = []
    for t, u in trials:
        extremes = [t + o + u * d for o, d in bracket_corners]
        cells.append(range(ceil(min(extremes)), ceil(max(extremes)) + 1))
    result = set()
    for indices in product(*cells):
        strict_rows = [(-unit, -elapsed, nominal - k + 1)
                       for (nominal, elapsed), k in zip(trials, indices, strict=True)]
        inclusive_rows = [(unit, elapsed, k - nominal)
                          for (nominal, elapsed), k in zip(trials, indices, strict=True)]
        vertices = vertices_for(calibration + inclusive_rows + strict_rows)
        if not vertices:
            continue
        o = sum(p[0] for p in vertices) / len(vertices)
        d = sum(p[1] for p in vertices) / len(vertices)
        if all(a * o + b * d < c for a, b, c in strict_rows):
            result.add(indices)
    return result


def pair_increment(right_scores, left_scores):
    before, after = [a - b for a, b in zip(right_scores, left_scores, strict=True)]
    return Q((after > 0) - (after < 0) - (before > 0) + (before < 0), 2)


def independent_interaction(fixture, anchors):
    scores = {c: {k: [] for k in ("R", "L")} for c in ("imagine", "retain")}
    for anchor, row in zip(anchors, fixture["trials"], strict=True):
        scores[row["condition"]][row["key"]].append(list(map(Q, row["scores"][str(anchor)])))
    terms = []
    for cell in scores.values():
        pairs = list(product(cell["R"], cell["L"]))
        terms.append(sum(pair_increment(*pair) for pair in pairs) / len(pairs))
    return terms[0] - terms[1]


def verify(fixture, primary):
    independent = independently_feasible_vectors(fixture)
    direct = {tuple(v["anchors"]): Q(v["interaction"]) for v in primary["anchor_vectors"]}
    assert independent == set(direct)
    assert bool(independent) == primary["clock_feasible"]
    for n, effect in direct.items():
        assert independent_interaction(fixture, n) == effect
    if direct:
        assert list(map(str, (min(direct.values()), max(direct.values())))) == primary["joint_interaction"]
    return {"fixture": fixture["name"], "vectors_verified": len(independent),
            "direct_tie_aware_paired_auroc": True}
