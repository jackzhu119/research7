from fractions import Fraction as F
from itertools import combinations, product
from math import ceil


def critical_and_midpoints(points):
    sorted_points = sorted(set(points))
    result = set(sorted_points)
    result.update((a + b) / 2 for a, b in zip(sorted_points, sorted_points[1:]))
    return sorted(result)


def parse(fixture):
    drift = tuple(map(F, fixture["drift"]))
    offset = tuple(map(F, fixture["offset"]))
    halfplanes = [tuple(map(F, row)) for row in fixture["upper_halfplanes"]]
    trials = [(F(t["nominal"]), F(t["elapsed"])) for t in fixture["trials"]]
    return drift, offset, halfplanes, trials


def candidate_anchors(nominal, elapsed, drift, offset):
    low, high = sorted(elapsed * d for d in drift)
    return range(ceil(nominal + offset[0] + low), ceil(nominal + offset[1] + high) + 1)


def sweep(fixture):
    drift, offset, halfplanes, trials = parse(fixture)
    lines = {(F(0), v) for v in offset}
    cuts = set(drift)
    for a, b, c in halfplanes:
        if a:
            lines.add((-b / a, c / a))
        elif b and drift[0] <= c / b <= drift[1]:
            cuts.add(c / b)
    for nominal, elapsed in trials:
        for k in candidate_anchors(nominal, elapsed, drift, offset):
            lines.add((-elapsed, k - nominal))
    for (s0, h0), (s1, h1) in combinations(lines, 2):
        if s0 != s1:
            x = (h1 - h0) / (s0 - s1)
            if drift[0] <= x <= drift[1] and offset[0] <= s0 * x + h0 <= offset[1]:
                cuts.add(x)
    clocks = {}
    for d in critical_and_midpoints(cuts):
        vertical = [slope * d + intercept for slope, intercept in lines]
        vertical = [y for y in vertical if offset[0] <= y <= offset[1]]
        for o in critical_and_midpoints(vertical):
            if all(a * o + b * d <= c for a, b, c in halfplanes):
                n = tuple(ceil(nominal + o + elapsed * d) for nominal, elapsed in trials)
                clocks.setdefault(n, [str(o), str(d)])
    return clocks


def rank_auc(scores):
    ways = {"R": [], "L": []}
    for label, score in scores:
        ways[label].append(score)
    if not ways["R"] or not ways["L"]:
        raise ValueError("Undefined planned AUROC")
    double_wins = sum(2 * (right > left) + (right == left)
                      for right, left in product(ways["R"], ways["L"]))
    return F(double_wins, 2 * len(ways["R"]) * len(ways["L"]))


def outcome_vector(trials, anchors):
    score_sets = {(condition, time): [] for condition, time in product(("imagine", "retain"), range(2))}
    for trial, n in zip(trials, anchors, strict=True):
        pre, post = map(F, trial["scores"][str(n)])
        score_sets[(trial["condition"], 0)].append((trial["key"], pre))
        score_sets[(trial["condition"], 1)].append((trial["key"], post))
    return [rank_auc(v) for v in score_sets.values()]


def report(fixture):
    clocks = sweep(fixture)
    if not clocks:
        assert fixture.get("expected_no_clock")
        return {"name": fixture["name"], "clock_feasible": False, "anchor_vectors": []}
    values = [outcome_vector(fixture["trials"], n) for n in sorted(clocks)]
    signs = [-1, 1, 1, -1]
    individual = [tuple(sign * auc for auc, sign in zip(v, signs, strict=True)) for v in values]
    effects = [sum(row) for row in individual]
    independent = [str(sum(which(col) for col in zip(*individual))) for which in (min, max)]
    paired = [str(which(effects)) for which in (min, max)]
    if "expected_boundary_vector" in fixture:
        assert tuple(fixture["expected_boundary_vector"]) in clocks
    if "expected_joint_interaction" in fixture:
        assert paired == fixture["expected_joint_interaction"]
        assert independent == fixture["expected_independent_interaction"]
    return {"name": fixture["name"], "clock_feasible": True,
            "anchor_vectors": [{"anchors": anchors, "clock_witness": clocks[anchors],
                                "interaction": str(effect)}
                               for anchors, effect in zip(sorted(clocks), effects, strict=True)],
            "joint_interaction": paired, "independent_marginal_interaction_outer": independent}
