"""Paired decision changes and pair rankings for small EEG trial blocks."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

import numpy as np

from aggregate import sha
from check_effects import stats
from four_draw import prepare, load, FITS, SIZE
from integration import block


def paired_changes(label, intact, alternatives, threshold=0.5):
    """Return rates for one fit and ranking block, weighting draws equally.

    Use an n-vector of binary labels and intact scores and an n-by-D score
    matrix. A vector of alternative scores is also accepted. Values at the
    threshold count as right. Fractions use all trials or all right-left
    pairs as denominators. No inference is performed on individual pairs.
    Working memory scales with n_right * n_left * D.
    """
    y = np.asarray(label)
    x = np.asarray(intact, dtype=np.float64)
    z = np.asarray(alternatives, dtype=np.float64)
    if z.ndim == 1:
        z = z[:, None]
    if (y.ndim != 1 or x.shape != y.shape or z.ndim != 2 or z.shape[0] != len(y)
            or z.shape[1] == 0 or not np.array_equal(np.unique(y), [0, 1])):
        raise ValueError("Supply both classes and aligned trial rows")
    if not 0 <= threshold <= 1 or any(
            not np.isfinite(s).all() or s.min() < 0 or s.max() > 1 for s in (x, z)):
        raise ValueError("Probabilities and threshold must lie in [0, 1]")
    y = y.astype(bool)
    start, end = x[:, None] >= threshold, z >= threshold
    changed = start != end
    correct = start == y[:, None]

    # Concordance credit for every matched right-left pair, including ties.
    def credit(s):
        a = s[y, None, :]
        b = s[~y][None, :, :]
        return (a > b) + 0.5 * (a == b)

    u, v = credit(x[:, None]), credit(z)
    delta = u-v
    fields = dict(
        correct=correct.mean(), correct_after=(end == y[:, None]).mean(),
        right=start.mean(), change=changed.mean(),
        worse=(changed & correct).mean(), better=(changed & ~correct).mean(),
        distance=np.abs(x[:, None]-z).mean(),
        auc=u.mean(), auc_after=v.mean(),
        loss=delta.clip(min=0).mean(), gain=(-delta).clip(min=0).mean(),
        gross=np.abs(delta).mean(), strict=(np.abs(delta) == 1).mean(),
        at_cut=(z == threshold).mean(), at_cut_intact=(x == threshold).mean(),
        near=(np.abs(x[:, None]-threshold) <= .01).mean(),
        near_change=(changed & (np.abs(x[:, None]-threshold) <= .01)).mean(),
    )
    fields["net"] = fields["correct"]-fields["correct_after"]
    fields["net_auc"] = fields["auc"]-fields["auc_after"]
    for total, net, lost, gained in (("change", "net", "worse", "better"),
                                      ("gross", "net_auc", "loss", "gain")):
        if (abs(fields[total]-fields[lost]-fields[gained]) > 1e-12 or
                abs(fields[net]-fields[lost]+fields[gained]) > 1e-12):
            raise ArithmeticError("Paired decomposition failed")
    return {k: float(v) for k, v in fields.items()}


def review_order(intact):
    """Rank trials for offline inspection using only intact scores (fits x trials).

    Pass the trials in a deterministic order, e.g. sorted by key. Scores on
    opposite sides of 0.5 do not cancel when calculating the mean distance.
    """
    p = np.asarray(intact, dtype=float)
    if (p.ndim != 2 or not p.size or not np.isfinite(p).all()
            or p.min() < 0 or p.max() > 1):
        raise ValueError("Expected a finite fit by trial array of probabilities")
    return np.argsort(np.abs(p-.5).mean(axis=0), kind="stable")


def review_block(p, z):
    """Evaluate a quarter-block review with a complete scored panel.

    Input shapes are (fits, trials) and (fits, trials, draws). Scale by ALL
    trials. Take the capture ratio only after aggregating across participants.
    """
    order = review_order(p)
    p, z = np.asarray(p), np.asarray(z)
    if (z.ndim != 3 or z.shape[:2] != p.shape or not z.shape[-1]
            or not np.isfinite(z).all() or z.min() < 0 or z.max() > 1):
        raise ValueError("Expected scores for every fit, trial and draw")
    n = len(order)
    k = n//4
    changes = ((p[:, :, None] >= .5) != (z >= .5)).mean(axis=(0, 2))
    sums = np.r_[0., np.cumsum(changes[order])/n]
    # Curves interpolate adjacent counts for display. Actual reviews use k.
    curve = np.interp(np.linspace(0, n, 101), np.arange(n+1), sums)
    return np.r_[k/n, sums[k], sums[-1], sums[-1]*k/n, curve]


def review_summary(arrays, c, arm, names, ix):
    by_person = defaultdict(list)
    for (cohort, name, who, run), data in arrays.items():
        if cohort == c and name == arm:
            assert set(data) == set(FITS)
            p, z = zip(*(data[f] for f in FITS))
            by_person[who].append(review_block(p, z))
    assert set(by_person) == set(names)
    rows = np.array([np.mean(by_person[w], axis=0) for w in names])
    means = rows.mean(axis=0)
    if means[2] == 0:
        raise ValueError("No changes to capture")
    boot = rows[:, :4][ix].mean(1)
    assert np.all(boot[:, 2] > 0)
    ans = {'budget': float(means[0]), 'change': float(means[2]),
           'curve': (means[4:]/means[2]).tolist()}
    for label, weights in [('capture', (1, 0)), ('uniform', (0, 1)),
                            ('excess', (1, -1))]:
        num = means[[1, 3]] @ weights
        samples = (boot[:, [1, 3]] @ weights) / boot[:, 2]
        ans[label] = {'estimate': float(num/means[2]),
                      'bootstrap95': np.quantile(samples, [.025, .975]).tolist()}
    return ans


def average(rows):
    return {k: float(np.mean([row[k] for row in rows])) for k in rows[0]}


def count_rate(rate, denominator):
    """Recover the exact discrete rate for an equal-sized set of blocks."""
    count = round(rate * denominator)
    if abs(rate * denominator - count) > 1e-8:
        raise ValueError("Unequal block sizes or incompatible denominator")
    return count / denominator


def study(root, output):
    """Replay on the same authorised input folders as four_draw and aggregate."""
    tables, groups = prepare(root)
    controls = {}
    scores, labels, totals = load(groups, controls)
    panels = root/'run'
    receipt = json.loads((panels/'Completion.json').read_text())
    assert receipt['phase'] == 'complete' and receipt['participants'] == 61
    assert receipt['old_table_sha256'] == sha(root/'PhasePilot2/results/by-subject.csv')
    assert set(receipt['outputs']) == {who for c, who in tables if c in 'EP'}
    references, fits, results = {}, defaultdict(set), defaultdict(list)
    arrays = defaultdict(dict)
    for (c, who, run, seed), trials in sorted(scores.items()):
        keys = sorted(trials)
        assert references.setdefault((c, who, run), keys) == keys
        fits[c, who, run].add(seed)
        for item in trials.values():
            assert set(item) == set(range(4)) and len({v[:2] for v in item.values()}) == 1
        y = np.array([trials[k][0][0] for k in keys])
        x = np.array([trials[k][0][1] for k in keys])
        z = np.array([[trials[k][j][2] for j in range(4)] for k in keys])
        def add(name, a, b):
            row = paired_changes(y, a, b)
            results[c, name, who, seed].append(row)
            return row
        arrays[c, 'projected', who, run][seed] = x, z
        if c in 'BM':
            n = 24 if c == 'B' else 30
            assert len(y) == n and y.sum() == n//2
        p = add('projected', x, z)
        m = add('mean4', x, z.mean(axis=1))
        old = block(y, x, z)
        assert abs(old['randomized']-p['auc_after']) < 1e-12
        assert abs(old['integrated']-m['auc_after']) < 1e-12
        if c in 'BM':
            shift, before, after = np.array([[controls[c, who, run, seed, k, j]
                                              for j in range(4)] for k in keys]).transpose(2, 0, 1)
            assert (before == before[:, :1]).all()
            s = add('shift', x, shift)
            add('cov', before[:, 0], after)
            results[c, 'projected_minus_shift', who, seed].append({k: p[k]-s[k] for k in p})
        else:
            path = panels/'panels'/(who+'.npz')
            assert sha(path) == receipt['outputs'][who]['sha256']
            with np.load(path, allow_pickle=False) as data:
                assert str(data['fingerprint']) == receipt['fingerprint']
                assert list(data['models']) == list(FITS)
                assert list(data['draws']) == list(range(12000, 12032))
                order = np.argsort(data['keys'])
                assert list(data['keys'][order]) == keys
                assert np.array_equal(data['y'][order], y)
                i = FITS.index(seed)
                full = data['intact'][i, order].astype(float)
                assert np.array_equal(full, x.astype(np.float32))
                assert np.array_equal(full >= .5, x >= .5)
                a = data['scores'][0, i, order, :].astype(float)
                assert a.shape == (len(y), 32)
            arrays[c, 'draw32', who, run][seed] = full, a
            add('draw32', full, a)
            add('mean32', full, a.mean(axis=1))
            add('halves', a[:, :16].mean(axis=1), a[:, 16:].mean(axis=1))
    assert all(v == set(FITS) for v in fits.values())
    blocks = {key: average(rows) for key, rows in results.items()}
    persons = {}
    for c, arm, who, _ in blocks:
        if (c, arm, who) not in persons:
            persons[c, arm, who] = average([blocks[c, arm, who, f] for f in FITS])
    assert {(c, who) for c, arm, who in persons} == set(tables)
    # With balanced, equal-sized external runs, the participant weights
    # reduce to integer counts. Keep exact ties when reporting directions.
    for (c, arm, who), row in persons.items():
        if c in 'BM':
            n = 24 if c == 'B' else 30
            reps = sum(len(results[c, arm, who, f]) for f in FITS)
            reps *= 1 if arm == 'mean4' else 4
            for name, value in row.items():
                if name == 'distance':
                    continue
                pairs = name in ('auc', 'auc_after', 'loss', 'gain', 'gross', 'strict', 'net_auc')
                units = 2*(n//2)**2 if pairs else n
                row[name] = count_rate(value, reps * units)
    for k, (i, t) in tables.items():
        p = persons[k[0], 'projected', k[1]]
        assert abs(p['auc']-i) < 1e-12 and abs(p['auc_after']-t) < 1e-12

    summary, reviews = {}, {}
    for c, (n, nr, nt, ny) in SIZE.items():
        who = sorted(w for cohort, w in tables if cohort == c)
        assert len(who) == n and totals[c] == nt*20
        assert sum(t == c for t, w, r in fits) == nr
        assert sum(t == c for t, k in labels) == nt
        assert sum(v[2] for (t, k), v in labels.items() if t == c) == ny
        ix = np.random.default_rng(20261215).integers(0, n, size=(10000, n))
        reviews[c] = {arm: review_summary(arrays, c, arm, who, ix)
                      for arm in (('projected', 'draw32') if c in 'EP' else ('projected',))}
        group = summary[c] = {}
        for arm in sorted({a for t, a, w in persons if t == c}):
            rows = [persons[c, arm, w] for w in who]
            tab = group[arm] = {}
            for name in rows[0]:
                v = np.array([row[name] for row in rows])
                d = tab[name] = stats(v.tolist())
                if name in ('change', 'gross', 'strict', 'net', 'net_auc'):
                    d['bootstrap95'] = np.quantile(v[ix].mean(1), [.025, .975]).tolist()
                    d['by_fit'] = [float(np.mean([blocks[c, arm, w, f][name] for w in who]))
                                   for f in FITS]
    output.mkdir(exist_ok=False, parents=True)
    with (output/'people.csv').open('x', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=['cohort','arm','subject',*p])
        writer.writeheader()
        for (c, arm, who), row in sorted(persons.items()):
            writer.writerow(dict(cohort=c, arm=arm, subject=who, **row))
    (output/'review.json').write_text(json.dumps(reviews, indent=2, allow_nan=False))
    (output/'summary.json').write_text(json.dumps(summary, indent=2, allow_nan=False))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled for archive checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    study(args.inputs, args.output)
