#!/usr/bin/env python3
"""Phase 2 step 4 — aggregate every cell and draw the panels.

Reads phase2_cells.csv (tabular representations) and phase2_gnn_cells*.csv (GNN leg) from
<tables_dir>, writes the summary tables there and the panels to <panels_dir>.

Run with:
    python3 -I phase2_aggregate_panels.py <tables_dir> <panels_dir>
"""
import sys, os, json, glob
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TAB, PAN = sys.argv[1], sys.argv[2]
os.makedirs(PAN, exist_ok=True)

DNA = ["BCL2", "CKIT", "KRAS", "MTOR", "MYB", "MYC_Pu22", "RB1", "VEGF"]
RNA = ["AKTIP", "EWSR1", "NRAS", "TERRA", "Zika3PrimeUTR", "Zika_NS5"]
BLUE, RED, GREY = "#3b6ea5", "#b5423a", "#8a8a8a"
REP_ORDER = ["ecfp", "desc", "geom3d", "gnn2d"]
REP_LABEL = {"ecfp": "ECFP4 (2048b)", "desc": "RDKit 2D desc (207)",
             "geom3d": "3D geometry (12)", "gnn2d": "2D GNN (GINE)"}

df = pd.read_csv(os.path.join(TAB, "phase2_cells.csv"))
for f in sorted(glob.glob(os.path.join(TAB, "phase2_gnn_cells*.csv"))):
    df = pd.concat([df, pd.read_csv(f)], ignore_index=True)
df = df.drop_duplicates(subset=["task", "representation", "unit", "labels", "split"], keep="last")
ok = df[df.status == "ok"].copy()


def stratum(unit):
    a, b = unit.split("|")
    if a in DNA and b in DNA:
        return "DNA-DNA"
    if a in RNA and b in RNA:
        return "RNA-RNA"
    return "DNA-RNA"


# ---------------- summary tables ----------------
agg = (ok.groupby(["task", "representation", "labels", "split"])
         .agg(cells=("auroc", "size"),
              auroc_mean=("auroc", "mean"), auroc_median=("auroc", "median"),
              auroc_min=("auroc", "min"), auroc_max=("auroc", "max"),
              seedmin_min=("auroc_min", "min"), seedmax_max=("auroc_max", "max"),
              auprc_lift_median=("auprc_lift", "median"),
              ef10_median=("ef10", "median"),
              screen_for_10_median=("screen_for_10", "median"))
         .round(4).reset_index())
agg.to_csv(os.path.join(TAB, "phase2_task_summary.csv"), index=False)

pair = ok[ok.task == "W-pair"].copy()
pair["stratum"] = pair.unit.map(stratum)
pw = pair.pivot_table(index=["unit", "stratum"], columns=["representation", "labels"],
                      values=["auroc", "auroc_min", "auroc_max", "n"])
pw.columns = ["_".join(c) for c in pw.columns]
pw = pw.reset_index().round(4)
pw.to_csv(os.path.join(TAB, "phase2_pair_auroc.csv"), index=False)

tgt = ok[ok.task.isin(["W-target", "W-target-mono"])].copy()
tw = tgt.pivot_table(index="unit", columns=["task", "representation", "labels"],
                     values=["auroc", "auroc_min", "auroc_max", "n_pos"])
tw.columns = ["_".join(c) for c in tw.columns]
tw.reset_index().round(4).to_csv(os.path.join(TAB, "phase2_target_auroc.csv"), index=False)


def cell(task, rep, labels="real", split="scaffold", col="auroc"):
    r = ok[(ok.task == task) & (ok.representation == rep) &
           (ok.labels == labels) & (ok.split == split)]
    return None if r.empty else r.iloc[0][col]


def med(task, rep, labels="real"):
    r = ok[(ok.task == task) & (ok.representation == rep) & (ok.labels == labels)]
    return None if r.empty else float(r.auroc.median())


real = pair[(pair.labels == "real") & (pair.representation == "ecfp")].set_index("unit")
perm = pair[(pair.labels == "permuted") & (pair.representation == "ecfp")].set_index("unit")
common = real.index.intersection(perm.index)
clears = (real.loc[common, "auroc_min"] > perm.loc[common, "auroc_max"])

summary = {
    "cells_total": int(len(df)), "cells_ok": int(len(ok)),
    "cells_skipped": int((df.status != "ok").sum()),
    "seeds": 10, "folds": 5, "split": "GroupKFold on Bemis-Murcko scaffold",
    "taskF": {rep: {"auroc": cell("F", rep), "auroc_seed_min": cell("F", rep, col="auroc_min"),
                    "auroc_seed_max": cell("F", rep, col="auroc_max"),
                    "auprc": cell("F", rep, col="auprc"),
                    "auprc_lift": cell("F", rep, col="auprc_lift"),
                    "ef10": cell("F", rep, col="ef10"),
                    "screen_for_10": cell("F", rep, col="screen_for_10"),
                    "auroc_permuted": cell("F", rep, labels="permuted")}
              for rep in REP_ORDER if cell("F", rep) is not None},
    "taskF_random_split": {rep: cell("F_random", rep, split="random") for rep in REP_ORDER
                           if cell("F_random", rep, split="random") is not None},
    "W_target_median_auroc": {rep: med("W-target", rep) for rep in REP_ORDER},
    "W_target_permuted_median_auroc": med("W-target", "ecfp", "permuted"),
    "W_target_mono_median_auroc": med("W-target-mono", "ecfp"),
    "W_pair_median_auroc": {rep: med("W-pair", rep) for rep in REP_ORDER},
    "W_pair_permuted_median_auroc": med("W-pair", "ecfp", "permuted"),
    "W_pair_pairs_clearing_null": {"n": int(clears.sum()), "of": int(len(common))},
    "W_pair_pairs_auroc_ge_0.60": int((real.auroc >= 0.60).sum()),
    "W_pair_by_stratum": {},
    "gap_F_minus_Wpair_ecfp": None, "gap_F_minus_Wtarget_ecfp": None,
}
for s, g in pair[(pair.labels == "real") & (pair.representation == "ecfp")].groupby("stratum"):
    summary["W_pair_by_stratum"][s] = {
        "pairs": int(len(g)), "median_auroc": round(float(g.auroc.median()), 4),
        "mean_auroc": round(float(g.auroc.mean()), 4),
        "max_auroc": round(float(g.auroc.max()), 4),
        "n_clearing_null": int((g.set_index("unit").auroc_min >
                                perm.reindex(g.unit).auroc_max.values).sum())}
try:
    from scipy.stats import mannwhitneyu
    _e = pair[(pair.labels == "real") & (pair.representation == "ecfp")]
    _dd = _e[_e.stratum == "DNA-DNA"].auroc.values
    _x = _e[_e.stratum != "DNA-DNA"].auroc.values
    u, p = mannwhitneyu(_dd, _x, alternative="less")
    summary["W_pair_DNADNA_vs_rest_mannwhitney"] = {
        "U": float(u), "p_one_sided_less": float(p),
        "n_DNA_DNA": int(len(_dd)), "n_other": int(len(_x))}
except Exception as exc:                                     # scipy optional
    summary["W_pair_DNADNA_vs_rest_mannwhitney"] = str(exc)

if cell("F", "ecfp") is not None:
    summary["gap_F_minus_Wpair_ecfp"] = round(cell("F", "ecfp") - med("W-pair", "ecfp"), 4)
    summary["gap_F_minus_Wtarget_ecfp"] = round(cell("F", "ecfp") - med("W-target", "ecfp"), 4)
with open(os.path.join(TAB, "phase2_summary.json"), "w") as f:
    json.dump(summary, f, indent=2)
print(json.dumps(summary, indent=2))

# ---------------- panel 4: the gap, task x representation ----------------
tasks = [("F", "Task F — fold selectivity\n(binder vs non-binder, n=19,190)"),
         ("W-target", "Task W-target — within-fold\n(which quadruplex, 14 targets, binders only)"),
         ("W-pair", "Task W-pair — within-fold\n(A or B, 91 pairs, XOR compounds)")]
fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.8), sharey=True)
for ax, (task, title) in zip(axes, tasks):
    reps = [r for r in REP_ORDER if not ok[(ok.task == task) & (ok.representation == r) &
                                          (ok.labels == "real")].empty]
    for x, rep in enumerate(reps):
        g = ok[(ok.task == task) & (ok.representation == rep) & (ok.labels == "real")]
        if task == "F":
            ax.errorbar([x], [g.auroc.iloc[0]],
                        yerr=[[g.auroc.iloc[0] - g.auroc_min.iloc[0]],
                              [g.auroc_max.iloc[0] - g.auroc.iloc[0]]],
                        fmt="o", color=BLUE, ms=8, capsize=4)
        else:
            v = g.auroc.values
            ax.scatter(np.full(len(v), x) + np.random.default_rng(0).normal(0, 0.055, len(v)),
                       v, s=14, color=BLUE, alpha=0.55, edgecolors="none")
            ax.hlines(np.median(v), x - 0.28, x + 0.28, color=BLUE, lw=2.4)
        p = ok[(ok.task == task) & (ok.representation == rep) & (ok.labels == "permuted")]
        if not p.empty:
            pv = p.auroc.median()
            ax.hlines(pv, x - 0.3, x + 0.3, color=RED, lw=1.8, linestyles="--")
    ax.axhline(0.5, color=GREY, lw=0.8, zorder=0)
    ax.set_xticks(range(len(reps)))
    ax.set_xticklabels([REP_LABEL[r] for r in reps], rotation=20, ha="right", fontsize=8)
    ax.set_title(title, fontsize=9.5, loc="left")
    ax.spines[["top", "right"]].set_visible(False)
axes[0].set_ylabel("AUROC (pooled out-of-fold, mean of 10 seeds)")
axes[0].set_ylim(0.25, 0.80)
fig.suptitle("Pooled out-of-fold AUROC by task and ligand-only representation.  "
             "Blue = real labels (bar/line = median across units); "
             "red dashed = permuted-label null.", fontsize=9.5, x=0.012, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig(os.path.join(PAN, "panel4_task_vs_representation.png"), dpi=200)
plt.close(fig)

# ---------------- panel 5: per-pair AUROC, by backbone stratum ----------------
fig, axes = plt.subplots(1, 2, figsize=(13.0, 5.0),
                         gridspec_kw={"width_ratios": [1.45, 1]})
ax = axes[0]
sub = pair[(pair.labels == "real") & (pair.representation == "ecfp")].copy()
sub = sub.sort_values("auroc")
colmap = {"DNA-DNA": "#2d5f8a", "RNA-RNA": "#4f9c6e", "DNA-RNA": "#b5423a"}
ax.barh(range(len(sub)), sub.auroc - 0.5, left=0.5,
        color=[colmap[s] for s in sub.stratum], height=0.82)
pm = perm.reindex(sub.unit)
ax.plot(pm.auroc.values, range(len(sub)), ".", color="k", ms=2.5)
ax.axvline(0.5, color="k", lw=0.8)
ax.axvline(0.60, color=GREY, lw=1.2, ls="--")
ax.text(0.603, 2, "pre-registered threshold 0.60", fontsize=7.5, color="#555", rotation=90)
ax.set_yticks([]); ax.set_xlim(0.30, 0.78)
ax.set_xlabel("AUROC, ECFP4 (mean of 10 seeds)")
ax.set_ylabel("the 91 quadruplex pairs, sorted")
ax.set_title("Per-pair within-fold discrimination from the ligand alone", fontsize=10, loc="left")
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
ax.legend(handles=[Patch(color=c, label=s) for s, c in colmap.items()] +
          [Line2D([], [], marker=".", ls="", color="k", ms=5, label="permuted-label null")],
          fontsize=8, loc="lower right", frameon=False)
ax.spines[["top", "right"]].set_visible(False)

ax = axes[1]
order = ["DNA-DNA", "RNA-RNA", "DNA-RNA"]
data = [sub[sub.stratum == s].auroc.values for s in order]
bp = ax.boxplot(data, tick_labels=[f"{s}\n(n={len(d)})" for s, d in zip(order, data)],
                widths=0.55, showfliers=False, medianprops=dict(color="k", lw=1.8))
for i, (s, d) in enumerate(zip(order, data), 1):
    ax.scatter(np.full(len(d), i) + np.random.default_rng(1).normal(0, 0.06, len(d)), d,
               s=16, color=colmap[s], alpha=0.6, edgecolors="none")
ax.axhline(0.5, color=GREY, lw=0.8)
ax.set_ylabel("AUROC, ECFP4")
ax.set_title("Per-pair within-fold AUROC by backbone stratum\n"
             "(post-hoc; not a pre-registered comparison)", fontsize=10, loc="left")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(PAN, "panel5_pair_auroc.png"), dpi=200)
plt.close(fig)

# ---------------- panel 6: per-target, all binders vs monogamous subset ----------------
t_all = ok[(ok.task == "W-target") & (ok.representation == "ecfp") &
           (ok.labels == "real")].set_index("unit")
t_perm = ok[(ok.task == "W-target") & (ok.representation == "ecfp") &
            (ok.labels == "permuted")].set_index("unit")
t_mono = ok[(ok.task == "W-target-mono")].set_index("unit")
# Every one of the 15 ROBIN quadruplexes gets a slot, MYCN included. An absent target read as
# "we chose not to show it"; a greyed slot says the screen could not power it. Likewise a target
# with too few monogamous binders is marked n.d. rather than left blank, because a blank gap in a
# dot plot reads as zero.
ORANGE, META = "#c98a2b", "#6B6B6B"
EXCLUDED = "MYCN"                       # screened on 5,756 compounds against 21k-24.5k
order = sorted(DNA + [EXCLUDED]) + RNA  # DNA block alphabetical, then the RNA block
units = [t for t in order if t in t_all.index]
mu = [u for u in units if u in t_mono.index]
no_mono = [u for u in units if u not in mu]
x = np.arange(len(order))
XI = {t: i for i, t in enumerate(order)}

# Two different quantities share this panel, and they disagree: the dots are the per-target
# task, the block annotations are the per-pair task of panel 5. Both medians are printed under
# each block header so the pairwise number is not read as a summary of the dots above it.
_e = pair[(pair.labels == "real") & (pair.representation == "ecfp")]
med_dd = _e[_e.stratum == "DNA-DNA"].auroc.median()
med_rr = _e[_e.stratum == "RNA-RNA"].auroc.median()
tgt_dd = t_all.loc[[u for u in DNA if u in t_all.index], "auroc"].median()
tgt_rr = t_all.loc[[u for u in RNA if u in t_all.index], "auroc"].median()

fig, ax = plt.subplots(figsize=(11.0, 6.0))
ax.errorbar([XI[u] - 0.15 for u in units], t_all.loc[units, "auroc"],
            yerr=[t_all.loc[units, "auroc"] - t_all.loc[units, "auroc_min"],
                  t_all.loc[units, "auroc_max"] - t_all.loc[units, "auroc"]],
            fmt="o", color=BLUE, ms=7, capsize=3, lw=1.4, zorder=3,
            label="all G4 binders (n=759)")
ax.errorbar([XI[u] + 0.15 for u in mu], t_mono.loc[mu, "auroc"],
            yerr=[t_mono.loc[mu, "auroc"] - t_mono.loc[mu, "auroc_min"],
                  t_mono.loc[mu, "auroc_max"] - t_mono.loc[mu, "auroc"]],
            fmt="s", color=ORANGE, ms=6, capsize=3, lw=1.4, zorder=3,
            label="monogamous binders only (n=474)")
ax.plot([XI[u] for u in units], t_perm.loc[units, "auroc"], "_", color=RED, ms=15, mew=1.8,
        zorder=4, label="permuted-label null")

YLO, YHI = 0.20, 0.86
ax.axhline(0.5, color=GREY, lw=0.9, zorder=1)
for u in no_mono:
    ax.text(XI[u] + 0.15, YLO + 0.012, "n.d.", ha="center", va="bottom", fontsize=9,
            color=ORANGE, style="italic", zorder=3)
xe = XI[EXCLUDED]
ax.axvspan(xe - 0.5, xe + 0.5, color="#ececec", zorder=0)
ax.plot([xe], [0.5], marker="o", ms=7, mfc="none", mec=GREY, mew=1.4, zorder=3)
ax.text(xe, 0.455, "not\npowered", ha="center", va="top", fontsize=9, color=META,
        style="italic", linespacing=1.15, zorder=3)

nd = len(DNA) + 1
ax.axvline(nd - 0.5, color="k", lw=1.2, zorder=2)
for cx, head, tmed, pmed in [
        ((nd - 1) / 2, "DNA quadruplexes - gene promoters", tgt_dd, med_dd),
        (nd + (len(RNA) - 1) / 2, "RNA quadruplexes - 5'UTR, telomeric, viral", tgt_rr, med_rr)]:
    ax.text(cx, 0.845, head, ha="center", va="top", fontsize=11, color="k")
    ax.text(cx, 0.790, "per-target median %.3f  -  per-pair median %.3f" % (tmed, pmed),
            ha="center", va="top", fontsize=9, color=META)

ax.set_xticks(x); ax.set_xticklabels(order, rotation=45, ha="right", fontsize=10)
for lab in ax.get_xticklabels():
    if lab.get_text() == EXCLUDED:
        lab.set_color(META); lab.set_style("italic")
ax.set_ylabel("AUROC, ECFP4 (mean of 10 seeds)", fontsize=13)
ax.set_ylim(YLO, YHI); ax.set_xlim(-0.7, len(order) - 0.3)
# Descriptive, not a conclusion: every dot here is a per-target AUROC, and on that quantity
# the DNA and RNA blocks overlap almost completely - the highest point in the figure is CKIT,
# a DNA quadruplex. The 0.461-vs-0.567 contrast that an earlier title asserted is a per-pair
# result and belongs to panel 5.
ax.set_title("Per-target within-fold ranking: all G4 binders against the monogamous subset",
             fontsize=13, loc="left")
ax.tick_params(labelsize=10)
ax.spines[["top", "right"]].set_visible(False)
h, l = ax.get_legend_handles_labels()
fig.legend(handles=h, labels=l, loc="lower left", bbox_to_anchor=(0.055, 0.150), ncol=3,
           frameon=False, fontsize=10, handletextpad=0.6, columnspacing=2.4)
fig.text(0.008, 0.010,
         "All 15 ROBIN G-quadruplex targets. MYCN screened on 5,756 compounds against "
         "21k-24.5k for the rest, so it is excluded from the 14-target primary set.\n"
         "n.d. = too few monogamous binders to fit a per-target ranker. Per-pair medians "
         "are from the pairwise task of panel 5, not from the points above them.\n"
         "ROBIN screened one construct per gene: KRAS and MYC_Pu22 are DNA promoter "
         "quadruplexes, and the dataset contains no RNA form of either.",
         fontsize=9, color=META, va="bottom", linespacing=1.4)
fig.tight_layout(rect=[0, 0.21, 1, 1])
fig.savefig(os.path.join(PAN, "panel6_target_auroc.png"), dpi=200)
plt.close(fig)
print("panels written to", PAN)
