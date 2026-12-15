"""Audit aggregation order in existing score tables. No EEG or model access."""
from collections import defaultdict
from pathlib import Path
from statistics import mean
import csv
import gzip
import json
import math

from scipy.stats import rankdata
from check_effects import stats, read_csv

FITS = (13, 29, 47, 71, 101)
SIZE = {'E': (31, 31, 2520, 1260), 'P': (30, 30, 1350, 667),
        'B': (17, 50, 1200, 600), 'M': (27, 81, 2430, 1215)}


def rank_auc(rows):
    left = [v for y, v in rows if y == 0]
    right = [v for y, v in rows if y == 1]
    n, m = len(left), len(right)
    assert n and m and n+m == len(rows)
    r = rankdata(right+left, method="average")
    return float((sum(r[:m])-m*(m+1)/2)/(n*m))


def count_auc(rows):
    wins, pairs = 0, 0
    for y, a in rows:
        if y:
            for z, b in rows:
                if not z:
                    pairs += 1
                    wins += 2*(a > b)+(a == b)
    return wins/(2*pairs)


def prepare(root):
    f = root/'PhasePilot2'/'results'
    b = root/'BondiPilot'/'results'
    m = root/'MetroXRAINEPilot'/'results'
    tables = {}
    for r in read_csv(f/'by-subject.csv'):
        tables[r['subject'][0], r['subject']] = float(r['original']), float(r['projected'])
    for r in read_csv(b/'participant_metrics.csv'):
        if (r['geometry'], r['analysis'], r['measure']) == ('source', 'primary', 'run_auc'):
            tables['B', r['subject']] = float(r['original']), float(r['repaired'])
    for r in read_csv(m/'participant_metrics.csv'):
        if r['analysis'] == 'main':
            tables['M', r['subject']] = float(r['original']), float(r['repaired'])
    groups = [('dev', [f/(str(i)+'.csv.gz') for i in FITS]),
              ('B', sorted(b.glob('*-source.csv.gz'))),
              ('M', sorted((m/'checkpoints').glob('*-main.csv.gz')))]
    return tables, groups


def load(groups, controls=None):
    scores = defaultdict(dict)
    labels = {}
    totals = defaultdict(int)
    comparator = defaultdict(list)
    for tag, paths in groups:
        for path in paths:
            with gzip.open(path, 'rt', newline='') as fh:
                for r in csv.DictReader(fh):
                    if tag == 'B':
                        assert r['geometry'] == 'source' and r['primary'] in ('True', 'False')
                        if r['primary'] == 'False':
                            continue
                    if tag == 'M':
                        assert r['window'] == 'main' and r['valid'] == 'True'
                    c = r['cohort'] if tag == 'dev' else tag
                    who = r['subject']
                    run = r.get('run', 'all')
                    key = r['key']
                    seed, draw = int(r['seed']), int(r['rep'])
                    y = int(r['y'])
                    assert y in (0, 1) and seed in FITS and draw in range(4)
                    assert labels.setdefault((c, key), (who, run, y)) == (who, run, y)
                    a = float(r['original'])
                    s = float(r['score'] if tag == 'dev' else r['repaired'])
                    assert 0 <= a <= 1 and 0 <= s <= 1
                    d = scores[c, who, run, seed].setdefault(key, {})
                    assert draw not in d
                    d[draw] = (y, a, s)
                    totals[c] += 1
                    if tag != 'dev':
                        before = float(r['cov_original'])
                        after = float(r['cov_repaired'])
                        assert 0 <= before <= 1 and 0 <= after <= 1
                        comparator[c, who, run, seed, draw].append((y, before, after))
                        if controls is not None:
                            shift = float(r["shift"])
                            assert 0 <= shift <= 1
                            controls[c, who, run, seed, key, draw] = (shift, before, after)
    assert len(comparator) == (SIZE['B'][1] + SIZE['M'][1]) * len(FITS) * 4
    for rows in comparator.values():
        assert count_auc([(y, u) for y, u, _ in rows]) == count_auc(
            [(y, v) for y, _, v in rows])
    return scores, labels, totals


def run(root, output):
    tables, groups = prepare(root)
    scores, labels, totals = load(groups)
    ref_keys = defaultdict(dict)
    people = defaultdict(list)
    errors = []
    for (c, who, run_id, seed), trials in sorted(scores.items()):
        keys = sorted(trials)
        by_fit = ref_keys[c, who, run_id]
        assert not by_fit or keys == next(iter(by_fit.values()))
        by_fit[seed] = keys
        draws = [[] for _ in range(4)]
        original, integrated = [], []
        for k in keys:
            d = trials[k]
            assert set(d) == set(range(4)) and len({v[:2] for v in d.values()}) == 1
            y, a, _ = d[0]
            original.append((y, a))
            integrated.append((y, math.fsum(d[j][2] for j in range(4))/4))
            for j in range(4):
                draws[j].append((y, d[j][2]))
        columns = [original, integrated, *draws]
        auc = [rank_auc(col) for col in columns]
        errors.extend(abs(value-count_auc(col)) for value, col in zip(auc, columns))
        people[c, who].append((auc[0], auc[1], mean(auc[2:])))
    assert max(errors) < 1e-12 and set(people) == set(tables)
    assert all(set(x) == set(FITS) for x in ref_keys.values())
    result, records, ref_diff = {}, [], []
    for c, size in SIZE.items():
        count = [(who, run_id, y) for (t, _), (who, run_id, y) in labels.items() if t == c]
        assert (len({x for x, _, _ in count}), len({(x, y) for x, y, _ in count}),
                len(count), sum(z for _, _, z in count)) == size
        assert totals[c] == 20*size[2]
        for t, who in sorted(people):
            if t == c:
                # Each run contributes exactly five fits, so averaging is balanced.
                i, m4, t4 = map(mean, zip(*people[c, who]))
                ref_diff.extend([abs(i-tables[c, who][0]), abs(t4-tables[c, who][1])])
                records.append(dict(cohort=c, subject=who, intact=i, T4=t4, M4=m4,
                                    archived=i-t4, order=m4-t4, residual=i-m4))
        result[c] = {k: stats([x[k] for x in records if x['cohort'] == c])
                     for k in ('intact', 'T4', 'M4', 'archived', 'order', 'residual')}
    assert max(ref_diff) < 1e-12 and sum(totals.values()) == 150000 and len(records) == 105
    output.mkdir(exist_ok=False)
    with (output/'people.csv').open('x', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=records[0])
        writer.writeheader()
        writer.writerows(records)
    data = dict(results=result, per_cohort_technical_rows=totals,
                units='AUROC fractions', rank_pair_checks=len(errors),
                max_pair_error=max(errors), max_archived_error=max(ref_diff))
    (output/'summary.json').write_text(json.dumps(data, indent=2, allow_nan=False))


if __name__ == '__main__':
    import sys
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    run(Path(sys.argv[1]), Path(sys.argv[2]))
