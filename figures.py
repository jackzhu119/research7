"""Draw the paper figures from verified four-draw and development tables."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

INK, BLUE, GREEN, RED = "#192c3b", "#264d87", "#007568", "#a83d18"
GREY, LIGHT = "#4a6072", "#d8e1e5"
plt.rcParams.update({"font.size": 8.8, "font.family": "DejaVu Sans",
                     "axes.titlesize": 9.6, "axes.titleweight": "bold",
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.spines.left": False, "axes.edgecolor": GREY,
                     "text.color": INK, "axes.labelcolor": INK,
                     "xtick.color": GREY, "ytick.color": INK,
                     "pdf.fonttype": 42, "mathtext.default": "regular"})


def extract(four, followup):
    t = json.loads((four/"summary.json").read_text())["results"]
    r = json.loads((followup/"Results.json").read_text())
    path = followup/"Participants.csv"
    if hashlib.sha256(path.read_bytes()).hexdigest() != r["participants_sha256"]:
        raise ValueError("Unmatched development table")
    with path.open(newline="") as stream:
        rows = [v for v in csv.DictReader(stream) if v["arm"] == "projected"]
    data = {"four": {}, "residuals": {}}
    for c, n in zip("EPBM", (31, 30, 17, 27)):
        if t[c]["intact"]["n"] != n:
            raise ValueError("Unexpected sample size")
        data["four"][c] = {k: [t[c][k]["mean"], *t[c][k]["t95"]]
                           for k in ("intact", "T4", "archived", "residual")}
        if c in "EP":
            people = sorted((v for v in rows if v["subject"].startswith(c)),
                            key=lambda v: v["subject"])
            v = [float(x["residual"]) for x in people]
            mu = r["groups"][c]["projected"]["residual"]["mean"]
            if len(v) != n or abs(np.mean(v)-mu) > 1e-12:
                raise ValueError("Unexpected development contrast")
            data["residuals"][c] = v
    return data


def save(fig, path):
    fig.savefig(path.with_suffix(".pdf"), metadata={"CreationDate": None})
    fig.savefig(path.with_suffix(".png"), dpi=600)
    plt.close(fig)


def workflow(fig):
    a = fig.add_axes([.005, .567, .99, .418])
    a.set_xlim(0, 1)
    a.set_ylim(0, 1)
    a.axis("off")
    a.text(.01, .94, "(a)  Two ways to score the same surrogate draws",
           weight="bold", size=9.8)
    def label(x, y, s, **kw):
        a.text(x, y, s, ha="center", va="center", **kw)
    def arrow(x, y, u, v):
        a.annotate("", (u,v), (x,y), arrowprops=dict(arrowstyle="-|>", lw=1,
                   color=GREY, shrinkA=0, shrinkB=0, mutation_scale=9))
    label(.116, .66, "One EEG trial", weight="bold")
    label(.116, .47, "C3, Cz, C4\n500 samples")
    label(.116, .19, r"Intact score $p_i$", color=BLUE)
    arrow(.116, .343, .116, .264)
    arrow(.212, .55, .268, .55)
    label(.422, .69, "Common phase", weight="bold")
    label(.422, .529, "24 rank and spectral\nprojection steps")
    arrow(.422, .383, .422, .293)
    label(.422, .168, "Frozen decoder\n"+r"$D$ scores per trial", color=GREEN)
    a.plot([.549, .592, .592], [.168, .168, .707], lw=1, color=GREY)
    arrow(.592, .707, .644, .707)
    arrow(.592, .168, .644, .168)
    label(.816, .753, r"Rank each draw $\rightarrow\ T_D$", weight="bold", color=BLUE)
    label(.816, .613, "Average the AUROCs")
    label(.816, .281, r"Average first $\rightarrow\ M_D$", weight="bold", color=GREEN)
    label(.816, .137, "Rank trial means once")
    a.axhline(.003, color=LIGHT, lw=1)


def figure1(table, path):
    fig = plt.figure(figsize=(6.25, 5.0))
    workflow(fig)
    for j, (start, width) in enumerate(((.205, .345), (.627, .355))):
        ax = fig.add_axes([start, .111, width, .322])
        ax.set_title(("(b)  Hand discrimination", "(c)  Paired difference")[j],
                     loc="left", pad=25)
        ax.axhspan(-.5, 1.5, color="#eff5f6", zorder=-5)
        ax.axhline(1.5, color=LIGHT, lw=.8)
        ax.axvline((50, 0)[j], color=GREY, dashes=(3, 2), lw=1)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=LIGHT, lw=.5)
        ax.set_ylim(-.5, 3.5)
        ax.set_yticks([3, 2, 1, 0], ("Eye-BCI", "PhysioNet", "Bondi", "MetroXRAINE") if not j else [])
        ax.tick_params(length=0, pad=4)
        ax.set_xticks([-1,0,1,2,3] if j else [50,55,60,65,70,75])
        ax.set_xlim((-1.28,3.13) if j else (47.5,75.5))
        ax.set_xlabel("AUROC difference (pp)" if j else "AUROC (%)", labelpad=4)
        metrics = (("archived",r"$I-T_4$"),("residual",r"$I-M_4$")) if j else (
                   ("intact",r"Intact $I$"), ("T4",r"Surrogate $T_4$"))
        lines = []
        for (k, title), (color, symbol, face, offset) in zip(
                metrics, [(BLUE, "o", BLUE, .143), (GREEN, "s", "white", -.143)]):
            for y, c in enumerate("MBPE"):
                mid, lo, hi = 100*np.asarray(table[c][k])
                ax.plot([lo,hi], [y+offset]*2, lw=1.6, color=color)
                ax.plot(mid, y+offset, marker=symbol, ms=4.8, mew=1.3, mfc=face, mec=color)
            lines.append(Line2D([], [], color=color, marker=symbol, ms=4.7,
                                markerfacecolor=face, label=title))
        ax.legend(handles=lines, loc="lower center", bbox_to_anchor=(.5,1.01),
                  fontsize=8.4, ncol=2, handlelength=1.2, frameon=False,
                  handletextpad=.32, columnspacing=1, borderaxespad=0)
    save(fig, path)


def figure2(points, path):
    fig, axes = plt.subplots(1, 2, figsize=(6.25, 3.05), sharey=True)
    fig.subplots_adjust(left=.108, right=.985, top=.785, bottom=.19, wspace=.092)
    for c, ax, name in zip("EP", axes, ("(a)  Eye-BCI", "(b)  PhysioNet")):
        v = 100*np.asarray(points[c])
        ax.set_title(name, loc="left", pad=22)
        ax.text(0, 1.045, f"Mean {v.mean():+.2f} pp     {sum(v<0)}/{len(v)} negative",
                size=8.7, color=GREY, transform=ax.transAxes)
        ax.set_ylim(-5, 6.5)
        ax.set_xlim(0, len(v)+1)
        ax.set_xticks([1, 5, 10, 15, 20, 25, 30])
        ax.set_yticks([-4,-2,0,2,4,6])
        ax.tick_params(length=0, pad=4)
        ax.grid(axis="y", color=LIGHT, lw=.55)
        ax.axhline(0, color=INK, lw=.95)
        for i, delta in enumerate(v, 1):
            col = GREEN if delta >= 0 else RED
            ax.plot([i,i], [0,delta], lw=.85, color=col)
            ax.plot(i,delta,"o" if delta>=0 else "v", ms=3.9, color=col)
        ax.axhline(v.mean(), color=BLUE, dashes=(4,2.2), lw=1.15)
        ax.set_xlabel("Participant index", labelpad=5)
    axes[0].set_ylabel(r"AUROC difference $I-M_{32}$ (pp)", labelpad=4)
    save(fig, path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--tables", nargs=2, type=Path, metavar=("FOUR", "DEVELOPMENT"))
    source.add_argument("--values", type=Path, help="Previously exported plotting values")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    values = extract(*args.tables) if args.tables else json.loads(args.values.read_text())
    args.output.mkdir(exist_ok=False, parents=True)
    if args.tables:
        # This export contains individual contrasts. Keep it with the local analysis.
        (args.output/"values.json").write_text(json.dumps(values, indent=2, allow_nan=False))
    figure1(values["four"], args.output/"Figure1")
    figure2(values["residuals"], args.output/"Figure2")
