"""Poster figure: which axis the error bar should be over, and why paired.

Panel A -- the three candidate axes on F-RNA-primary / desc207, same rows,
same block. Shows that the published seed bar collapses to a point once
early stopping is off, so it was measuring a library setting rather than
uncertainty about the claim.

Panel B -- why every model-vs-model number in this project is reported as a
paired difference. The two blocks' partition distributions overlap heavily;
the per-partition difference does not straddle zero nearly as often. Reading
overlap off two error bars loses a real effect.

Usage: h2_error_bar_figure.py TABLES OUT_DIR
"""
import csv
import os
import sys
import collections

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

TABLES, OUTDIR = sys.argv[1], sys.argv[2]

INK = "#1b1b1b"
GREY = "#9a9a9a"
BLUE = "#2b6cb0"
RED = "#c23b22"
GREEN = "#2f7d4f"

AXES = [("seed_early_stopping_on", "seed\n(early stopping on)", RED),
        ("seed_early_stopping_off", "seed\n(early stopping off)", GREY),
        ("scaffold_partition", "scaffold partition", BLUE)]


def load_axes(task="F-RNA-primary"):
    g = collections.defaultdict(list)
    with open(os.path.join(TABLES, "h1_error_bar_axes.csv")) as fh:
        for r in csv.DictReader(fh):
            if r["task"] == task:
                g[r["axis"]].append(float(r["auroc"]))
    return g


def load_paired(task="F-RNA-primary", a="ecfp", b="desc207"):
    cell = {}
    with open(os.path.join(TABLES, "e1_replication_cells.csv")) as fh:
        for r in csv.DictReader(fh):
            if r["task"] == task:
                cell[(r["block"], r["partition"])] = float(r["auroc"])
    parts = sorted({p for (blk, p) in cell if blk == a} &
                   {p for (blk, p) in cell if blk == b}, key=int)
    return ([cell[(a, p)] for p in parts], [cell[(b, p)] for p in parts], a, b)


def main():
    g = load_axes()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.5))
    rng = np.random.default_rng(0)

    # ---- Panel A ----------------------------------------------------------
    for i, (key, label, col) in enumerate(AXES):
        v = np.array(g.get(key, []))
        if not len(v):
            continue
        x = i + rng.uniform(-0.11, 0.11, len(v))
        ax1.scatter(x, v, s=26, color=col, alpha=.55, edgecolor="none", zorder=3)
        m, sd = v.mean(), v.std()
        ax1.plot([i - .3, i + .3], [m, m], color=col, lw=2.4, zorder=4)
        if sd > 0:
            ax1.add_patch(plt.Rectangle((i - .3, m - sd), .6, 2 * sd,
                                        facecolor=col, alpha=.15, zorder=2))
        ax1.annotate(f"sd {sd:.4f}\nrange {np.ptp(v):.4f}\nn = {len(v)}",
                     (i, 0.5775), ha="center", va="bottom", fontsize=8.6,
                     color=col if sd > 0 else INK)
    ax1.set_xticks(range(len(AXES)))
    ax1.set_xticklabels([a[1] for a in AXES], fontsize=9.4)
    ax1.set_ylabel("AUROC", fontsize=10)
    ax1.set_ylim(0.572, 0.692)
    ax1.set_title("A   The published error bar measured a library setting",
                  fontsize=11, loc="left", color=INK)
    ax1.annotate("identical 10 times:\nthe fit is deterministic",
                 xy=(1, 0.6340), xytext=(1.08, 0.607), fontsize=8.4, color=INK,
                 arrowprops=dict(arrowstyle="->", color=INK, lw=.9))
    ax1.grid(axis="y", color="#e6e6e6", lw=.8, zorder=0)
    ax1.set_axisbelow(True)
    for s in ("top", "right"):
        ax1.spines[s].set_visible(False)

    # ---- Panel B ----------------------------------------------------------
    va, vb, na, nb = load_paired()
    va, vb = np.array(va), np.array(vb)
    d = va - vb
    for i, (v, lab, col) in enumerate([(vb, nb, GREY), (va, na, BLUE)]):
        x = i + rng.uniform(-.11, .11, len(v))
        ax2.scatter(x, v, s=24, color=col, alpha=.5, edgecolor="none", zorder=3)
        m, sd = v.mean(), v.std()
        ax2.plot([i - .3, i + .3], [m, m], color=col, lw=2.4, zorder=4)
        ax2.add_patch(plt.Rectangle((i - .3, m - sd), .6, 2 * sd,
                                    facecolor=col, alpha=.15, zorder=2))
        ax2.annotate(f"{m:.4f} ± {sd:.4f}", (i, 0.6845), ha="center",
                     va="bottom", fontsize=8.8, color=col)
    ax2.set_xlim(-.55, 2.78)
    ax2.set_ylim(0.588, 0.694)
    ax2.axvline(1.5, color="#d8d8d8", lw=1.0, zorder=1)
    ax2.set_xticks([0, 1, 2])
    ax2.set_xticklabels([nb, na, f"{na} − {nb}\nper partition"], fontsize=9.4)
    ax2.set_ylabel("AUROC", fontsize=10)
    ax2.set_title("B   Overlapping bars, unambiguous paired difference",
                  fontsize=11, loc="left", color=INK)

    axr = ax2.twinx()
    x = 2 + rng.uniform(-.11, .11, len(d))
    axr.scatter(x, d, s=24, color=GREEN, alpha=.55, edgecolor="none", zorder=3)
    axr.plot([1.7, 2.3], [d.mean(), d.mean()], color=GREEN, lw=2.4, zorder=4)
    axr.add_patch(plt.Rectangle((1.7, d.mean() - d.std()), .6, 2 * d.std(),
                                facecolor=GREEN, alpha=.15, zorder=2))
    axr.plot([1.55, 2.78], [0, 0], color=INK, lw=1.0, ls="--", zorder=1)
    axr.set_ylabel("paired difference in AUROC", fontsize=10, color=GREEN)
    axr.tick_params(axis="y", colors=GREEN)
    lo, hi = d.mean() - 4.2 * d.std(), d.mean() + 4.2 * d.std()
    axr.set_ylim(lo, hi)
    axr.annotate(f"+{d.mean():.4f}\nleads {int((d > 0).sum())}/{len(d)}",
                 (2.36, d.mean()), ha="left", va="center", fontsize=9.2,
                 color=GREEN, fontweight="bold")
    axr.annotate("zero", (2.76, 0), ha="right", va="bottom", fontsize=8,
                 color=INK)
    for s in ("top",):
        ax2.spines[s].set_visible(False)
        axr.spines[s].set_visible(False)
    ax2.grid(axis="y", color="#e6e6e6", lw=.8, zorder=0)
    ax2.set_axisbelow(True)

    fig.suptitle("F-RNA-primary (438 compounds, 143 binders), scaffold-grouped 5-fold",
                 fontsize=9.6, color=GREY, y=.995)
    fig.tight_layout(rect=(0, 0, 1, .97))
    os.makedirs(OUTDIR, exist_ok=True)
    for ext in ("png", "svg"):
        p = os.path.join(OUTDIR, f"fig_error_bar_axis.{ext}")
        fig.savefig(p, dpi=300 if ext == "png" else None, bbox_inches="tight")
        print("wrote", p)


if __name__ == "__main__":
    main()
