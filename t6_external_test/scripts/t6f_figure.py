"""Poster figure for plan v7 T6 -- the external test set and the two review controls.

Panel A -- transfer AUROC by training cell and stratum, with bootstrap intervals and the
pre-registered 0.55-0.65 band drawn in, so a reader can see the declared range was exceeded.

Panel B -- the same two models in user units. Enrichment at the top of the ranking against the
stratum's base rate, with the 1.0 line and the ceiling the base rate imposes. The cell with the
better AUROC has the worse head of the list; this panel is why the phase does not lead with AUROC.

Panel C -- feature blocks on external transfer. Named descriptors against the 2048-bit
fingerprint, heavy-atom count and the two physicochemical fields the deposit ships.

Panel D -- the two evaluations the review asked for. Splitting strategies as paired
per-partition differences, and the ligand permutation null against the observed value.

Usage: t6f_figure.py TABLES OUT_DIR
"""
import os
import sys
import json

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

TABLES, OUTDIR = sys.argv[1], sys.argv[2]
os.makedirs(OUTDIR, exist_ok=True)

INK = "#1b1b1b"
GREY = "#9a9a9a"
BLUE = "#2b6cb0"
RED = "#c23b22"
GREEN = "#2f7d4f"
AMBER = "#b7791f"

CELLS = [("F-RNA-vs-silent", BLUE, "19,032-row cell"),
         ("F-RNA-primary", GREEN, "438-row primary cell")]
PRIMARY = "primary_indomain_unamb_dedup"


def panel_a(ax):
    d = pd.read_csv(os.path.join(TABLES, "t6a_external_cells.csv"))
    strata = [(PRIMARY, "in domain,\nunambiguous,\ndeduplicated"),
              ("in_domain", "in domain"),
              ("all_surviving", "as deposited"),
              ("primary_scaffold_disjoint", "primary, also\nscaffold-disjoint")]
    ax.axhspan(0.55, 0.65, color=AMBER, alpha=0.14, zorder=0)
    ax.text(0.02, 0.60, "pre-registered range", fontsize=7, color=AMBER,
            va="center", transform=ax.get_yaxis_transform())
    ax.axhline(0.5, color=GREY, lw=0.9, ls=":", zorder=1)
    w = 0.34
    for k, (cell, colour, lbl) in enumerate(CELLS):
        xs, ys, los, his = [], [], [], []
        for i, (s, _) in enumerate(strata):
            r = d[(d.train_cell == cell) & (d.stratum == s)]
            if r.empty:
                continue
            xs.append(i + (k - 0.5) * w)
            ys.append(float(r.auroc.iloc[0]))
            los.append(float(r.auroc_lo.iloc[0]))
            his.append(float(r.auroc_hi.iloc[0]))
        ys = np.array(ys)
        ax.errorbar(xs, ys, yerr=[ys - np.array(los), np.array(his) - ys],
                    fmt="o", ms=5, lw=1.3, capsize=3, color=colour, label=lbl, zorder=3)
    # The label-permutation null on the transfer, drawn in the headline panel because it is
    # the reason the headline is reported as suggestive rather than established.
    tp = pd.read_csv(os.path.join(TABLES, "t6d_transfer_permutation.csv"))
    rng = np.random.default_rng(0)
    for k, (cell, colour, _) in enumerate(CELLS):
        nul = tp.loc[tp.train_cell == cell, "auroc"].to_numpy()
        x = len(strata) + (k - 0.5) * w
        ax.scatter(np.full(len(nul), x) + rng.normal(0, 0.045, len(nul)), nul,
                   s=5, color=colour, alpha=0.35, zorder=2)
        ax.errorbar([x], [nul.mean()], yerr=[nul.std(ddof=0)], fmt="_", ms=11, lw=1.5,
                    capsize=3, color=colour, zorder=4)
    ax.annotate("label-permutation null: shuffle ROBIN's labels,\nrefit, score the same compounds.\n"
                "sd 0.1434 (19k) and 0.1883 (438), wider than\neither bootstrap interval.\n"
                "p = 0.0645 and 0.3333 \u2014 the headline does\nnot clear its own null.",
                (0.60, 0.255), fontsize=7.2, color=RED, ha="left", va="center")
    ax.set_xticks(list(range(len(strata))) + [len(strata)])
    ax.set_xticklabels([l for _, l in strata] + ["null"], fontsize=7.5)
    ax.set_ylabel("external AUROC")
    ax.set_ylim(0.14, 0.90)
    ax.set_title("A  Trained on ROBIN, tested on the ChEMBL set", loc="left", fontsize=9.5)
    ax.legend(fontsize=7.5, frameon=False, loc="upper left")


def panel_b(ax):
    d = pd.read_csv(os.path.join(TABLES, "t6e_enrichment.csv"))
    d = d[(d.stratum == PRIMARY) & d.top_fraction.notna()]
    base = float(d.base_rate.iloc[0])
    ax.axhline(1.0, color=GREY, lw=0.9, ls=":")
    ax.axhline(1 / base, color=RED, lw=0.9, ls="--")
    ax.text(0.52, 1 / base, f"ceiling at this base rate ({1/base:.2f})",
            fontsize=7.5, color=RED, va="bottom", ha="right")
    for cell, colour, lbl in CELLS:
        g = d[d.train_cell == cell].sort_values("top_fraction")
        ax.plot(g.top_fraction * 100, g.enrichment, "o-", ms=4, lw=1.4,
                color=colour, label=lbl)
    ax.set_xscale("log")
    ax.set_xticks([1, 2, 5, 10, 20, 50])
    ax.set_xticklabels(["1", "2", "5", "10", "20", "50"])
    ax.set_xlabel("top % of the ranking")
    ax.set_ylabel("enrichment over base rate")
    ax.set_title("B  The same models in user units", loc="left", fontsize=9.5)
    ax.legend(fontsize=7.5, frameon=False, loc="lower right")


def panel_c(ax):
    d = pd.read_csv(os.path.join(TABLES, "t6d_transfer_controls.csv"))
    d = d[d.stratum == PRIMARY]
    blocks = [("desc207", "207 named\ndescriptors"), ("ecfp4", "2048-bit\nfingerprint"),
              ("size_only", "heavy-atom\ncount"), ("mw_alogp", "MW +\nAlogP")]
    ax.axhline(0.5, color=GREY, lw=0.9, ls=":")
    w = 0.36
    for k, (cell, colour, lbl) in enumerate(CELLS):
        xs, ys, los, his = [], [], [], []
        for i, (b, _) in enumerate(blocks):
            r = d[(d.train_cell == cell) & (d.block == b)]
            if r.empty:
                continue
            xs.append(i + (k - 0.5) * w)
            ys.append(float(r.auroc.iloc[0]))
            los.append(float(r.auroc_lo.iloc[0]))
            his.append(float(r.auroc_hi.iloc[0]))
        ys = np.array(ys)
        ax.errorbar(xs, ys, yerr=[ys - np.array(los), np.array(his) - ys],
                    fmt="s", ms=5, lw=1.3, capsize=3, color=colour, label=lbl, zorder=3)
    ax.set_xticks(range(len(blocks)))
    ax.set_xticklabels([l for _, l in blocks], fontsize=7.5)
    ax.set_ylabel("external AUROC")
    ax.set_ylim(0.30, 0.88)
    ax.set_title("C  Which representation transfers", loc="left", fontsize=9.5)
    ax.legend(fontsize=7.5, frameon=False, loc="lower left")


def panel_d(ax):
    sp = pd.read_csv(os.path.join(TABLES, "t6b_split_strategies.csv"))
    g = sp.groupby("strategy")["auroc"]
    order = ["random", "scaffold", "cluster"]
    means = [float(g.mean()[s]) for s in order if s in g.mean().index]
    sds = [float(g.std(ddof=0)[s]) for s in order if s in g.std().index]
    present = [s for s in order if s in g.mean().index]
    ax.errorbar(range(len(present)), means, yerr=sds, fmt="o", ms=5, lw=1.3,
                capsize=3, color=INK, zorder=3)
    for i, s in enumerate(present):
        ax.annotate(f"{means[i]:.4f}", (i, means[i]), textcoords="offset points",
                    xytext=(9, -3), fontsize=7.5, color=INK)

    with open(os.path.join(TABLES, "t6c_permutation_summary.json")) as fh:
        pc = json.load(fh)
    perm = pd.read_csv(os.path.join(TABLES, "t6c_permutation.csv"))
    nul = perm.loc[perm.labels == "permuted", "auroc"].to_numpy()
    x = len(present) + 0.6
    ax.scatter(np.full(len(nul), x) + np.random.default_rng(0).normal(0, 0.055, len(nul)),
               nul, s=5, color=GREY, alpha=0.55, zorder=2)
    ax.errorbar([x], [nul.mean()], yerr=[nul.std(ddof=0)], fmt="D", ms=5, lw=1.3,
                capsize=3, color=RED, zorder=4)
    ax.annotate(f"permuted labels\nmean {nul.mean():.4f}, n={len(nul)}\n"
                f"p = {pc['empirical_p']:.4f}",
                (x, nul.mean()), textcoords="offset points", xytext=(12, -6),
                fontsize=7.5, color=RED)
    ax.axhline(0.5, color=GREY, lw=0.9, ls=":")
    ax.set_xticks(list(range(len(present))) + [x])
    ax.set_xticklabels([s for s in present] + ["permuted"], fontsize=7.5)
    ax.set_xlim(-0.5, x + 1.3)
    ax.set_ylabel("within-ROBIN AUROC")
    ax.set_title("D  Second split, and the ligand permutation", loc="left", fontsize=9.5)


if __name__ == "__main__":
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.2))
    for fn, ax in zip([panel_a, panel_b, panel_c, panel_d], axes.ravel()):
        fn(ax)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=8)
    fig.suptitle("T6 — the model on a chemical distribution it never saw", fontsize=11,
                 x=0.012, ha="left", y=0.985)
    fig.tight_layout(rect=(0, 0, 1, 0.965))
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(OUTDIR, f"t6_external_panel.{ext}"), dpi=200)
    print("wrote", os.path.join(OUTDIR, "t6_external_panel.png"))
