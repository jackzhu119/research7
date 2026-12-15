"""Independent participant-level arithmetic checks. All inputs are local CSV or JSON.
Python 3.11+ and SciPy. No model, signal processing or participant selection.
"""
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import mean, stdev

from scipy.special import stdtrit


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path):
    with path.open(newline="") as src:
        return list(csv.DictReader(src))


def stats(values):
    """A paired interval plus an all-deletions influence diagnostic."""
    n = len(values)
    assert n > 2 and all(map(math.isfinite, values))
    u = mean(values)
    sd = stdev(values)
    d = sd * float(stdtrit(n-1, .975)) / math.sqrt(n)
    jack = [mean(values[:i]+values[i+1:]) for i in range(n)]
    return dict(n=n, mean=u, t95=[u-d, u+d], sd=sd,
                positive=sum(x > 0 for x in values), negative=sum(x < 0 for x in values),
                zero=values.count(0), range=[min(values), max(values)],
                leave_one_mean_range=[min(jack), max(jack)])


def verify(analysis, old_table, external):
    result = json.loads((analysis/'Results.json').read_text())
    assert result['participants_sha256'] == digest(analysis/'Participants.csv')
    assert result['rank_vs_pair_and_brier_max_error'] < 1e-12 and result['checked_model_blocks'] == 610
    old = read_csv(old_table)
    people = {r['subject']: r for r in old}
    panel = read_csv(analysis/'Participants.csv')
    differences = []
    assert len(old) == len(people) == 61 and len(panel) == 122
    assert len(set((r['subject'], r['arm']) for r in panel)) == 122

    def check(x, y):
        differences.append(abs(x-y))
        assert abs(x-y) < 1e-12, (x, y)

    def compare(x, y):
        for name in ('mean', 'sd', 'positive', 'negative', 'n', 'zero'):
            check(x[name], y[name])
        for end in (0, 1):
            check(x['t95'][end], y['t95'][end])

    out = {}
    for cohort, n in [('E', 31), ('P', 30)]:
        ids = sorted(k for k in people if k.startswith(cohort))
        assert len(ids) == n
        tab = result['groups'][cohort]
        both = {}
        for arm in ('projected', 'phase'):
            r = {x['subject']: {k: float(v) for k, v in x.items() if k not in ('subject', 'arm')}
                 for x in panel if x['arm'] == arm and x['subject'].startswith(cohort)}
            assert sorted(r) == ids
            for who, t in r.items():
                a = float(people[who]['original'])
                s = float(people[who][arm])
                check(a, t['intact'])
                check(a-s, t['archived_gap'])
                check(t['residual'], a-t['integrated'])
                check(t['randomized']-s, t['draw_bridge'])
                check(t['integrated']-t['randomized'], t['order_effect'])
                check(a-s, math.fsum(t[k] for k in ('residual', 'order_effect', 'draw_bridge')))
                check(t['brier_limit_minus_intact'], t['brier_integrated']-t['brier_draw_variance']/32-t['brier_intact'])
                check(t['half_disagreement'], abs(t['residual_half1']-t['residual_half2']))
            both[arm] = [r[x]['integrated'] for x in ids]
            assert set(tab[arm]) == set(r[ids[0]])
            out[cohort+'_'+arm] = {}
            for k in tab[arm]:
                effect = stats([r[x][k] for x in ids])
                compare(effect, tab[arm][k])
                out[cohort+'_'+arm][k] = effect
        diff = stats([p-q for p, q in zip(both['projected'], both['phase'])])
        compare(diff, tab['integrated_projected_minus_phase'])
        out[cohort+'_integrated_difference'] = diff

    for path, name, condition, n, count in zip(external, ('Bondi', 'MetroXRAINE'),
                                               ('primary', 'main'), (17, 27), (1200, 2430)):
        src = path/'participant_metrics.csv'
        info = json.loads((path/'summary.json').read_text())
        assert digest(src) == info['sha256'][src.name]
        rows = [r for r in read_csv(src) if r['analysis'] == condition
                and r.get('geometry', 'source') == 'source' and r.get('measure', 'run_auc') == 'run_auc']
        assert len(rows) == len(set(r['subject'] for r in rows)) == n
        assert sum(int(r.get('n_trials') or r['n_unique_trials']) for r in rows) == count
        fields = ('original', 'repaired', 'phase', 'shift', 'cov_original', 'cov_repaired')
        v = {k: [float(r[k]) for r in rows] for k in fields}
        for a, b in [('original', 'repaired'), ('original', 'phase'), ('original', 'shift'),
                     ('cov_original', 'cov_repaired'), ('repaired', 'cov_repaired'), ('original', 'cov_original')]:
            key = a+'_minus_'+b
            v[key] = [u-w for u, w in zip(v[a], v[b])]
            if key in rows[0]:
                for r, y in zip(rows, v[key]):
                    check(float(r[key]), y)
        out[name] = {key: stats(y) for key, y in v.items()}
        p = info['primary']
        d = out[name]['original_minus_repaired']
        check(d['mean'], p['estimate_pp']/100)
        check(d['t95'][0], p['t_low_pp']/100)
        check(d['t95'][1], p['t_high_pp']/100)
        check(d['positive'], p['n_above'])
        check(d['negative'], p['n_below'])
        check(d['zero'], p['n_tie'])
    return dict(verified=True, checks=len(differences), max_abs_error=max(differences),
                units='AUROC fractions or Brier loss. Leave-one mean ranges are descriptive, not intervals.',
                by_group=out)


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    for arg in ('analysis', 'original_table', 'bondi_results', 'metro_results', 'output'):
        ap.add_argument(arg, type=Path)
    args = ap.parse_args()
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    data = verify(args.analysis, args.original_table, [args.bondi_results, args.metro_results])
    with args.output.open('x') as out:
        json.dump(data, out, indent=2, allow_nan=False)
