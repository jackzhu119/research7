from fractions import Fraction as F
from itertools import combinations, product


def validate_probabilities(p, q, bounds):
    if len(p) != len(q) or len(p) != len(bounds) or not p:
        raise ValueError("Vector lengths must match and be nonzero")
    if sum(p) != 1 or sum(q) != 1:
        raise ValueError("Each label distribution must sum to one")
    if any(x < 0 for x in (*p, *q)) or any(not 0 <= x <= 1 for x in bounds):
        raise ValueError("Invalid probability or total variation bound")


def maximum_nuisance_auc(p, q, bounds):
    """Exact bound for observed cue masses and conditional nuisance TV caps."""
    validate_probabilities(p, q, bounds)
    shared_r = [r * (1 - e) for r, e in zip(p, bounds, strict=True)]
    shared_l = [l * (1 - e) for l, e in zip(q, bounds, strict=True)]
    separation = sum(
        abs(shared_r[i] * shared_l[j] - shared_r[j] * shared_l[i])
        for i, j in combinations(range(len(p)), 2)
    )
    return 1 - F(1, 2) * (sum(shared_r) * sum(shared_l) - separation)


def canonical_distribution(p, q, bounds):
    """Return exact labeled masses of the experiment attaining the bound."""
    validate_probabilities(p, q, bounds)
    pairs = []
    for right, left, e in zip(p, q, bounds, strict=True):
        pairs.extend(((right * e, 0), (right * (1 - e), left * (1 - e)), (0, left * e)))
    return pairs


def rank_auc_by_sorted_ratio(pairs):
    """Evaluate AUC by cumulative mass of negative ranks, using rational ties."""
    finite_ratio = {}
    right_exclusive = 0
    for right, left in pairs:
        if not left:
            right_exclusive += right
            continue
        ratio = F(right, left)
        group_r, group_l = finite_ratio.get(ratio, (0, 0))
        finite_ratio[ratio] = (group_r + right, group_l + left)
    cumulative_left = 0
    value = right_exclusive
    for ratio in sorted(finite_ratio):
        right, left = finite_ratio[ratio]
        value += right * (cumulative_left + F(left, 2))
        cumulative_left += left
    if cumulative_left != 1:
        raise ValueError("Left probabilities must sum to one")
    return value


def ordered_integer_auc(masses, pair_denominator):
    """Enumerated competitor ranks from cross-products, without sorted ratios."""
    win_with_half_ties = 0
    for (x, y), (u, v) in product(masses, repeat=2):
        sign = x * v - u * y
        win_with_half_ties += x * v * (2 if sign > 0 else int(sign == 0))
    return F(win_with_half_ties, 2 * pair_denominator)


def check_grid(plan):
    settings = plan["inputs"]
    coarse = settings["coarse_mass_units"]
    fine = settings["conditional_mass_units"]
    assert settings["conditional_nuisance_states"] == 3
    integer_sm = [(i, j, fine - i - j) for i in range(fine + 1) for j in range(fine - i + 1)]
    candidates = [
        (r, l, sum(abs(x - y) for x, y in zip(r, l, strict=True)) // 2)
        for r, l in product(integer_sm, repeat=2)
    ]
    tables = []
    evaluated = 0
    for a, b in settings["coarse_R_L_first_cell_weights"]:
        p, q = (F(a, coarse), F(coarse - a, coarse)), (F(b, coarse), F(coarse - b, coarse))
        best_by_achieved_tv = {}
        for (r0, l0, v0), (r1, l1, v1) in product(candidates, repeat=2):
            mass_pairs = [
                *((a * r, b * l) for r, l in zip(r0, l0, strict=True)),
                *((((coarse - a) * r), ((coarse - b) * l)) for r, l in zip(r1, l1, strict=True)),
            ]
            auc = ordered_integer_auc(mass_pairs, (coarse * fine) ** 2)
            signature = (v0, v1)
            best_by_achieved_tv[signature] = max(auc, best_by_achieved_tv.get(signature, 0))
            evaluated += 1
        for e0, e1 in product(settings["epsilon_numerators"], repeat=2):
            e = (F(e0, fine), F(e1, fine))
            empirical_max = max(auc for (v0, v1), auc in best_by_achieved_tv.items()
                                if v0 <= e0 and v1 <= e1)
            theory = maximum_nuisance_auc(p, q, e)
            constructed = rank_auc_by_sorted_ratio(canonical_distribution(p, q, e))
            assert empirical_max == theory == constructed
            tables.append({"coarse_right": list(map(str, p)), "coarse_left": list(map(str, q)),
                           "conditional_tv_cap": list(map(str, e)), "sharp_auc": str(theory)})
    return evaluated, tables


def bounds_examples():
    p, q = (F(4, 5), F(1, 5)), (F(1, 5), F(4, 5))
    base = maximum_nuisance_auc(p, q, (0, 0))
    varying = maximum_nuisance_auc(p, q, (0, F(1, 4)))
    uniform = maximum_nuisance_auc(p, q, (F(1, 4), F(1, 4)))
    assert base == F(4, 5) and varying == F(169, 200)
    assert uniform == 1 - (1 - F(1, 4)) ** 2 * (1 - base)
    assert maximum_nuisance_auc((0, 1), (1, 0), (0, 0)) == 1
    assert maximum_nuisance_auc((0, 1), (F(1, 2), F(1, 2)), (0, 0)) == maximum_nuisance_auc(
        (0, 1), (F(1, 2), F(1, 2)), (1, 0)
    )
    p = q = (F(1, 2), F(1, 2))
    assert maximum_nuisance_auc(p, q, (0, 0)) == F(1, 2)
    balanced_small_imbalance = maximum_nuisance_auc(p, q, (F(1, 10), F(1, 10)))
    assert balanced_small_imbalance == F(119, 200)
    return {"coarse_auc": str(base), "one_stratum_cap_quarter": str(varying),
            "equal_caps_quarter": str(uniform), "balanced_cues_caps_one_tenth": str(balanced_small_imbalance)}
