"""Rebuild both manuscript figures from the paired decision analysis."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np

INK, BLUE, GREEN, ORANGE = '#152e45', '#214e8a', '#006f68', '#b74b21'
GREY, LIGHT = '#536b7d', '#d7e4ea'
NAMES = dict(B='Bondi', M='MetroXRAINE', E='Eye-BCI', P='PhysioNet')
plt.rcParams.update({'font.size': 8.6, 'font.family': 'DejaVu Sans',
                     'axes.titlesize': 9.5, 'axes.titleweight': 'bold',
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.spines.left': False, 'axes.edgecolor': GREY,
                     'axes.axisbelow': True, 'text.color': INK, 'axes.labelcolor': INK,
                     'xtick.color': GREY, 'ytick.color': INK, 'xtick.major.size': 0,
                     'ytick.major.size': 0, 'pdf.fonttype': 42})


def extract(directory):
    tab = json.loads((directory/'summary.json').read_text())
    review = json.loads((directory/'review.json').read_text())
    with (directory/'people.csv').open(newline='') as f:
        rows = list(csv.DictReader(f))
    values = {}
    for c, n in zip('BMEP', (17, 27, 31, 30)):
        projected = tab[c]['projected']
        r = review[c]['projected']
        assert projected['change']['n'] == n
        assert abs(r['change']-projected['change']['mean']) < 1e-12
        d = values[c] = {key: projected[key]['mean'] for key in ('better', 'worse', 'net')}
        d.update(ci=projected['net']['t95'], budget=r['budget'],
                 capture=r['capture']['estimate'], curve=r['curve'])
        if c in 'BM':
            def by_person(arm):
                selected = [u for u in rows if u['cohort'] == c and u['arm'] == arm]
                scores = {u['subject']: float(u['change']) for u in selected}
                assert len(selected) == len(scores) == n
                assert abs(np.mean(list(scores.values()))-tab[c][arm]['change']['mean']) < 1e-12
                return scores
            a, b = by_person('shift'), by_person('projected')
            assert set(a) == set(b)
            d['points'] = sorted([[a[k], b[k]] for k in a], key=lambda pair: (pair[1], pair[0]))
    return values


def save(fig, path):
    fig.savefig(path.with_suffix('.pdf'), metadata={'CreationDate': None})
    fig.savefig(path.with_suffix('.png'), dpi=600)
    plt.close(fig)


def figure1(values, path):
    fig = plt.figure(figsize=(6.35, 4.65))
    a = fig.add_axes([0, .565, 1., .43])
    a.set(xlim=(0, 1), ylim=(0, 1))
    a.axis('off')
    a.text(.01, .91, '(a)  Compare the same trials with fixed decoder weights',
           size=9.8, weight='bold')
    def label(x, y, s, **kw):
        a.text(x, y, s, ha='center', va='center', **kw)
    def arrow(x, y, u, v):
        a.annotate('', (u, v), (x, y), arrowprops=dict(
            arrowstyle='-|>', lw=1, color=GREY, shrinkA=0, shrinkB=0, mutation_scale=9))
    label(.128, .65, 'One EEG trial', weight='bold')
    label(.128, .422, 'C3, Cz, C4\n500 samples\n2 seconds')
    arrow(.216, .478, .265, .478)
    label(.432, .73, 'Intact waveform', weight='bold', color=BLUE)
    label(.432, .52, 'Common phase', weight='bold', color=GREEN)
    label(.432, .36, '24 projection steps')
    label(.432, .135, 'Circular shift control', color=GREY)
    for x in (.275, .588):
        a.plot([x, x], [.135, .73], color=LIGHT, lw=1.4)
    arrow(.597, .478, .64, .478)
    label(.811, .733, 'Right-hand score', weight='bold')
    label(.811, .525, 'At 0.5, count both')
    label(.811, .375, 'directions of change')
    label(.811, .14, 'Also rank trial pairs', color=GREY)
    a.axhline(.01, color=LIGHT)
    left = fig.add_axes([.18, .122, .438, .292])
    right = fig.add_axes([.693, .122, .287, .292])
    left.set_title('(b)  Changed decisions', loc='left', pad=26)
    right.set_title('(c)  Net loss', loc='left', pad=26)
    for ax in (left, right):
        ax.set_ylim(-.5, 3.5)
        ax.axhspan(1.5, 3.5, color='#f0f5f7', zorder=-3)
        ax.grid(axis='x', color=LIGHT, lw=.5)
        ax.set_yticks(range(4), [NAMES[c] for c in 'PEMB'] if ax is left else [])
    left.set_xlim(0, 11)
    left.set_xticks([0, 2, 4, 6, 8, 10])
    left.set_xlabel('Decisions changed (%)')
    right.set_xlim(-1.15, 2.35)
    right.set_xticks([-1, 0, 1, 2])
    right.set_xlabel('Accuracy loss (pp)')
    right.axvline(0, color=GREY, dashes=(3, 2), lw=1)
    for j, c in enumerate('PEMB'):
        v = values[c]
        loss, gain, net = (100*v[k] for k in ('worse', 'better', 'net'))
        left.barh(j, loss, height=.48, color=ORANGE, edgecolor=ORANGE)
        left.barh(j, gain, height=.48, left=loss, hatch='////', linewidth=.8,
                  color='#dbf0eb', edgecolor=GREEN)
        left.text(loss+gain+.25, j, f'{loss+gain:.2f}', va='center', size=8.2)
        right.plot(100*np.array(v['ci']), [j]*2, lw=1.6, color=BLUE)
        right.plot(net, j, 'o', ms=5, color=BLUE)
    legend = [Patch(facecolor=ORANGE, label='Correct to wrong'),
              Patch(facecolor='#dbf0eb', edgecolor=GREEN, hatch='////', label='Wrong to correct')]
    fig.legend(handles=legend, ncol=2, loc='center', bbox_to_anchor=(.425, .461),
               fontsize=8.2, frameon=False, handlelength=1.2, handletextpad=.45, columnspacing=1.3)
    right.text(.47, 1.12, 'Mean and 95% CI', transform=right.transAxes,
               color=BLUE, size=8.3, ha='center')
    save(fig, path)


def figure2(values, path):
    fig = plt.figure(figsize=(6.35, 5.8))
    for j, c in enumerate('BM'):
        a = fig.add_axes([.1+.484*j, .606, .393, .267])
        points = 100*np.asarray(values[c]['points'])
        a.set_title(('(a)  ', '(b)  ')[j]+NAMES[c], loc='left', pad=8)
        a.set_xlim(.3, len(points)+.7)
        a.set_ylim(-1, 19)
        a.set_yticks([0, 5, 10, 15])
        a.grid(axis='y', lw=.6, color=LIGHT)
        a.set_xticks([1, 5, 10, 15, 17] if j == 0 else [1, 5, 10, 15, 20, 25, 27])
        a.set_xlabel('Participant in ranked order')
        if not j:
            a.set_ylabel('Decisions changed (%)')
        x = np.arange(1, len(points)+1)
        a.vlines(x, points[:, 0], points[:, 1], color='#8299a9', lw=.95)
        a.plot(x, points[:, 0], 's', mfc='white', mec=BLUE, ms=4.9, mew=1.1)
        a.plot(x, points[:, 1], 'o', color=GREEN, ms=3.55)
    fig.legend(handles=[Line2D([], [], ls='', marker='o', color=GREEN, ms=4.8,
                              label='Common phase with projection'),
                        Line2D([], [], ls='', marker='s', mfc='white', mec=BLUE, ms=4.8,
                              label='Common circular shift')],
               ncol=2, loc='upper center', bbox_to_anchor=(.515, 1.01),
               frameon=False, handlelength=1, columnspacing=1.5, fontsize=8.6)
    for j, group in enumerate(('BM','EP')):
        a = fig.add_axes([.1+.484*j, .101, .393, .307])
        a.set_title(('(c)  External cohorts', '(d)  Development cohorts')[j], loc='left', pad=10)
        a.set(xlim=(-1, 101), ylim=(-2, 102))
        a.set_xticks([0, 25, 50, 75, 100])
        a.set_yticks([0, 25, 50, 75, 100])
        a.grid(lw=.55, color=LIGHT)
        a.plot([0, 100], [0, 100], linestyle=':', lw=1.2, color=GREY)
        a.set_xlabel('Trials inspected (%)')
        if not j:
            a.set_ylabel('Changes captured (%)')
        for c, col, marker, style in zip(group, [BLUE, ORANGE], ['o', 's'], ['-', '--']):
            row = values[c]
            a.plot(range(101), 100*np.array(row['curve']), linestyle=style,
                   color=col, lw=1.5, label=NAMES[c])
            a.plot(100*row['budget'], 100*row['capture'], marker,
                   ms=5.6, mec='white', mew=.65, color=col)
        a.legend(loc='lower right', frameon=True, framealpha=1, edgecolor='white',
                 fontsize=8.1, handlelength=1.8, borderpad=.25)
    save(fig, path)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled for data checks')
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--tables', type=Path, help='Output folder from decisions.py')
    source.add_argument('--values', type=Path, help='Previously exported values.json')
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    values = extract(args.tables) if args.tables else json.loads(args.values.read_text())
    args.output.mkdir(exist_ok=False, parents=True)
    if args.tables:
        (args.output/'values.json').write_text(json.dumps(values, indent=2, allow_nan=False))
    figure1(values, args.output/'Figure1')
    figure2(values, args.output/'Figure2')
