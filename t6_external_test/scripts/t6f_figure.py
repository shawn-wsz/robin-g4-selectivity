"""Poster figure for plan v7 T6 -- the external test set, the review controls, and the two
post-hoc controls of Amendment 4.

Panel A -- transfer AUROC by training cell and stratum, with bootstrap intervals, the
pre-registered 0.55-0.65 band, and the label-permutation null beside them, because the null is
the reason the headline is reported as measured rather than established.

Panel B -- the same two models in user units. Enrichment at the top of the ranking against the
stratum's base rate, with the 1.0 line and the ceiling the base rate imposes. The cell with the
better AUROC has the worse head of the list; this panel is why the phase does not lead with AUROC.

Panel C -- what else explains the transfer. Heavy-atom count and the two physicochemical fields
the deposit ships, against the fitted 207-descriptor models, with an unfitted plane-of-best-fit
score drawn across the panel. The fingerprint row of the old version of this panel is gone: it
varied block and learner together and is separated in panel D instead.

Panel D -- feature block and learner, separated on the 438-row cell. Holding the learner fixed
reverses which block wins, so the diagonal the spine happens to fit is not a block comparison.

Panel E -- three splitting strategies as means over 30 partitions.

Panel F -- the ligand permutation null against the observed within-ROBIN value.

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
    ax.text(0.985, 1 / base, f"ceiling at this base rate ({1/base:.2f})",
            transform=ax.get_yaxis_transform(),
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
    """Trivial explanations of the transfer, and the shape baseline Amendment 4 added.

    The 2048-bit fingerprint is deliberately absent. In the spine it is the only block fitted
    with HistGradientBoosting, so putting it on the same axis as the EBM-fitted blocks compares
    two things at once; panel D separates them instead.
    """
    d = pd.read_csv(os.path.join(TABLES, "t6d_transfer_controls.csv"))
    d = d[d.stratum == PRIMARY]
    blocks = [("size_only", "heavy-atom\ncount"), ("mw_alogp", "MW +\nAlogP"),
              ("desc207", "207 named\ndescriptors\n(fitted)")]
    ax.axhline(0.5, color=GREY, lw=0.9, ls=":")
    w = 0.34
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

    sb = pd.read_csv(os.path.join(TABLES, "t6h_shape_baseline.csv"))
    pbf = float(sb.loc[sb.score == "pbf_unfitted", "auroc"].iloc[0])
    pbf_ap = float(sb.loc[sb.score == "pbf_unfitted", "auprc"].iloc[0])
    ax.axhline(pbf, color=AMBER, lw=1.5, ls="--", zorder=2)
    ax.text(0.012, pbf + 0.010,
            f"plane of best fit, nothing fitted \u2014 AUROC {pbf:.4f}, AUPRC {pbf_ap:.4f}",
            transform=ax.get_yaxis_transform(),
            fontsize=7.4, color=AMBER, va="bottom", ha="left")

    def paired(cell):
        r = sb[sb.score == f"pbf_unfitted minus desc207_{cell}"].iloc[0]
        return float(r.delta), float(r.delta_lo), float(r.delta_hi), float(r.frac_above_zero)

    d19, lo19, hi19, f19 = paired("F-RNA-vs-silent")
    d43, lo43, hi43, f43 = paired("F-RNA-primary")
    ax.annotate("paired bootstrap of the difference:\n"
                f"vs 19,032-row cell {d19:+.4f} [{lo19:+.4f}, {hi19:+.4f}], "
                f"above zero {f19:.1%}\n"
                f"vs 438-row cell {d43:+.4f} [{lo43:+.4f}, {hi43:+.4f}], "
                f"above zero {f43:.1%}\n"
                "one unfitted number matches the larger cell\nand beats the smaller one",
                (-0.48, 0.635), fontsize=7.2, color=AMBER, ha="left", va="center")
    ax.set_xticks(range(len(blocks)))
    ax.set_xticklabels([l for _, l in blocks], fontsize=7.5)
    ax.set_ylabel("external AUROC")
    ax.set_ylim(0.28, 0.93)
    ax.set_xlim(-0.55, len(blocks) - 0.40)
    ax.set_title("C  What else explains the transfer", loc="left", fontsize=9.5)
    ax.legend(fontsize=7.5, frameon=False, loc="lower right")


def panel_d(ax):
    """Block crossed with learner on the 438-row cell, which withdraws the block claim."""
    bm = pd.read_csv(os.path.join(TABLES, "t6h_block_model.csv"))
    blocks = [("desc207", "207 named\ndescriptors"), ("ecfp4", "2048-bit\nfingerprint")]
    models = [("ebm", INK, "explainable model (EBM)"), ("hgb", RED, "boosting (HGB)")]
    grid = {(r["block"], r["model"]): float(r["auroc"]) for _, r in bm.iterrows()}
    ax.axhline(0.5, color=GREY, lw=0.9, ls=":")
    w = 0.3
    for k, (m, colour, lbl) in enumerate(models):
        xs = [i + (k - 0.5) * w for i, _ in enumerate(blocks)]
        ys = [grid[(b, m)] for b, _ in blocks]
        ax.plot(xs, ys, "o-", ms=6, lw=1.4, color=colour, label=lbl, zorder=3)
        for x, y in zip(xs, ys):
            ax.annotate(f"{y:.4f}", (x, y), textcoords="offset points", xytext=(0, 8),
                        fontsize=7.4, color=colour, ha="center")
    # ring the two combinations the spine actually fits
    for i, (b, _) in enumerate(blocks):
        m = "hgb" if b == "ecfp4" else "ebm"
        k = [mm for mm, _, _ in models].index(m)
        ax.plot([i + (k - 0.5) * w], [grid[(b, m)]], "o", ms=13, mfc="none",
                mec=AMBER, mew=1.6, zorder=4)
    ax.annotate("ringed: the pair the spine fits.\n"
                f"holding the EBM fixed, descriptors win by "
                f"{grid[('desc207','ebm')] - grid[('ecfp4','ebm')]:+.4f};\n"
                f"holding boosting fixed, the fingerprint wins by "
                f"{grid[('ecfp4','hgb')] - grid[('desc207','hgb')]:+.4f}.\n"
                f"the ringed diagonal reads "
                f"{grid[('ecfp4','hgb')] - grid[('desc207','ebm')]:+.4f} and is neither.",
                (-0.45, 0.432), fontsize=7.2, color=AMBER, ha="left", va="center")
    ax.set_xticks(range(len(blocks)))
    ax.set_xticklabels([l for _, l in blocks], fontsize=7.5)
    ax.set_xlim(-0.5, len(blocks) - 0.5)
    ax.set_ylim(0.37, 0.86)
    ax.set_ylabel("external AUROC, 438-row cell")
    ax.set_title("D  Feature block and learner, separated", loc="left", fontsize=9.5)
    ax.legend(fontsize=7.5, frameon=False, loc="upper left")


def panel_e(ax):
    sp = pd.read_csv(os.path.join(TABLES, "t6b_split_strategies.csv"))
    g = sp.groupby("strategy")["auroc"]
    order = [s for s in ("random", "scaffold", "cluster") if s in g.mean().index]
    means = [float(g.mean()[s]) for s in order]
    sds = [float(g.std(ddof=0)[s]) for s in order]
    ax.errorbar(range(len(order)), means, yerr=sds, fmt="o", ms=6, lw=1.4,
                capsize=3, color=INK, zorder=3)
    for i, s in enumerate(order):
        n_g = int(sp[sp.strategy == s].n_groups.iloc[0])
        ax.annotate(f"{means[i]:.4f} \u00b1 {sds[i]:.4f}\n{n_g} groups",
                    (i, means[i]), textcoords="offset points", xytext=(10, -4),
                    fontsize=7.4, color=INK)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(["random", "scaffold", "cluster\n(Butina 0.4)"], fontsize=7.5)
    ax.set_xlim(-0.5, len(order) - 0.15)
    ax.set_ylabel("within-ROBIN AUROC, 30 partitions")
    ax.set_title("E  Three splitting strategies", loc="left", fontsize=9.5)


def panel_f(ax):
    with open(os.path.join(TABLES, "t6c_permutation_summary.json")) as fh:
        pc = json.load(fh)
    perm = pd.read_csv(os.path.join(TABLES, "t6c_permutation.csv"))
    nul = perm.loc[perm.labels == "permuted", "auroc"].to_numpy()
    rng = np.random.default_rng(0)
    ax.scatter(np.full(len(nul), 0.0) + rng.normal(0, 0.055, len(nul)), nul,
               s=6, color=GREY, alpha=0.55, zorder=2)
    ax.errorbar([0.0], [nul.mean()], yerr=[nul.std(ddof=0)], fmt="D", ms=6, lw=1.4,
                capsize=3, color=RED, zorder=4)
    obs = float(pc["observed_auroc"])
    ax.axhline(obs, color=INK, lw=1.4, ls="-", zorder=3)
    ax.axhline(0.5, color=GREY, lw=0.9, ls=":")
    ax.annotate(f"observed {obs:.4f}", (0.62, obs), fontsize=7.6, color=INK,
                va="bottom", ha="right")
    ax.annotate(f"shuffled ligand labels, refitted end to end\n"
                f"mean {nul.mean():.4f}, sd {nul.std(ddof=0):.4f}, n = {len(nul)}\n"
                f"highest permuted {float(pc['permuted_max']):.4f}\n"
                f"0 of {len(nul)} reach the observed, p = {float(pc['empirical_p']):.5f}",
                (0.14, nul.mean()), textcoords="offset points", xytext=(6, -28),
                fontsize=7.2, color=RED, ha="left")
    ax.set_xticks([0.0])
    ax.set_xticklabels(["permuted labels"], fontsize=7.5)
    ax.set_xlim(-0.45, 0.72)
    ax.set_ylabel("within-ROBIN AUROC")
    ax.set_title("F  The ligand permutation control", loc="left", fontsize=9.5)


if __name__ == "__main__":
    fig, axes = plt.subplots(2, 3, figsize=(16.2, 8.4))
    for fn, ax in zip([panel_a, panel_b, panel_c, panel_d, panel_e, panel_f], axes.ravel()):
        fn(ax)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=8)
    fig.suptitle("T6 \u2014 the model on a chemical distribution it never saw", fontsize=11,
                 x=0.010, ha="left", y=0.985)
    fig.tight_layout(rect=(0, 0, 1, 0.962))
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(OUTDIR, f"t6_external_panel.{ext}"), dpi=200)
    print("wrote", os.path.join(OUTDIR, "t6_external_panel.png"))
