"""No human data. Verify the direction, ties and non-monotonicity of ordering."""
from four_draw import rank_auc, count_auc

for auc in [rank_auc, count_auc]:
    assert auc([(0, 0.5), (1, 0.5)]) == 0.5
    assert auc([(0, 0.5), (0, 0.4), (1, 0.5)]) == 0.75
    for right, target in [([0.9, 0.9, 0.9, 0.1], 0.25),
                          ([0.51, 0.51, 0.51, 0.05], -0.75), ([0.5]*4, 0.0)]:
        m = auc([(0, 0.5), (1, sum(right)/4)])
        t = sum(auc([(0, 0.5), (1, r)]) for r in right)/4
        assert m-t == target
