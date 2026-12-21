#!/usr/bin/env python3
"""Phase 2 panels, version 2 — AUPRC with its base rate leading, AUROC beside it.

Why: AUROC is prevalence-invariant, so it is not biased by ROBIN's imbalance, but it flatters.
Task F runs at a base rate of 0.0396, where 0.672 AUROC sounds far stronger than the ranker is.
`panels_v2_spec.md` fixes the reporting rule: a ranking number is AUPRC with its base rate, or
a lift over that base rate, with AUROC beside it — never AUROC alone.

Reads from <tables_dir>: phase2_cells.csv, phase2_gnn_cells_*.csv,
phase2_fold_primary_cells.csv, phase2_fold_task_scores.csv.gz,
phase2_fold_primary_scores.csv.gz. Writes panels 4-7 (v2) to <panels_dir> and the
per-cell metric table the report quotes from.

Run with:
    python3 -I phase2_panels_v2.py <tables_dir> <panels_dir>
"""
import sys, os, glob, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

TAB, PAN = sys.argv[1], sys.argv[2]
os.makedirs(PAN, exist_ok=True)

DNA = ["BCL2", "CKIT", "KRAS", "MTOR", "MYB", "MYC_Pu22", "RB1", "VEGF"]
RNA = ["AKTIP", "EWSR1", "NRAS", "TERRA", "Zika3PrimeUTR", "Zika_NS5"]
BLUE, RED, GREY, ORANGE, META = "#3b6ea5", "#b5423a", "#8a8a8a", "#c98a2b", "#6B6B6B"
REP_ORDER = ["ecfp", "desc", "geom3d", "gnn2d"]
REP_LABEL = {"ecfp": "ECFP4", "desc": "RDKit 2D desc", "geom3d": "3D geometry",
             "gnn2d": "2D GNN"}

df = pd.read_csv(os.path.join(TAB, "phase2_cells.csv"))
for f in sorted(glob.glob(os.path.join(TAB, "phase2_gnn_cells*.csv"))):
    df = pd.concat([df, pd.read_csv(f)], ignore_index=True)
fp = os.path.join(TAB, "phase2_fold_primary_cells.csv")
has_primary = os.path.exists(fp)
if has_primary:
    df = pd.concat([df, pd.read_csv(fp)], ignore_index=True)
df = df.drop_duplicates(subset=["task", "representation", "unit", "labels", "split"],
                        keep="last")
ok = df[df.status == "ok"].copy()
for c in ("ef1", "ef5", "ef10", "auprc_lift"):
    if c not in ok.columns:
        ok[c] = np.nan


def cell(task, rep, labels="real", split="scaffold"):
    r = ok[(ok.task == task) & (ok.representation == rep) &
           (ok.labels == labels) & (ok.split == split)]
    return None if r.empty else r.iloc[0]


def stratum(unit):
    a, b = unit.split("|")
    return "DNA-DNA" if a in DNA and b in DNA else ("RNA-RNA" if a in RNA and b in RNA
                                                    else "DNA-RNA")


pair = ok[ok.task == "W-pair"].copy()
pair["stratum"] = pair.unit.map(stratum)

# ---------------- the metric table the report quotes from ----------------
keep = ["task", "unit", "representation", "labels", "split", "n", "n_pos", "base_rate",
        "auprc", "auprc_min", "auprc_max", "auprc_lift", "auprc_lift_min", "auprc_lift_max",
        "ef1", "ef5", "ef10", "auroc", "auroc_min", "auroc_max", "screen_for_10", "n_seeds"]
ok.reindex(columns=keep).to_csv(os.path.join(TAB, "phase2_cells_v2_metrics.csv"), index=False)

# ---------------- panel 4: task x representation, both metrics ----------------
FOLD_TASKS = [("F-RNA-primary", "Fold, primary\n6 RNA G4 vs 21 non-G4 RNA"),
              ("F", "Fold, secondary\n14 G4, backbone-mixed"),
              ("F_random", "Fold, secondary\nrandom split")]
WITHIN = [("W-target", "Within-fold\nper target (14)"),
          ("W-pair", "Within-fold\nper pair (91)")]
TASKS = [t for t in FOLD_TASKS if (t[0] == "F_random") or (t[0] in set(ok.task))] + WITHIN

fig, axes = plt.subplots(2, 1, figsize=(11.0, 8.2), sharex=True,
                         gridspec_kw={"height_ratios": [1, 1], "hspace": 0.12})
width, gap = 0.18, 0.55
xticks, xlabels = [], []
minor_x, minor_lab = [], []
for ti, (task, label) in enumerate(TASKS):
    reps = [r for r in REP_ORDER if cell(task, r,
                                         split="random" if task == "F_random" else "scaffold")
            is not None]
    base = ti * (len(REP_ORDER) * width + gap)
    xticks.append(base + (len(REP_ORDER) - 1) * width / 2)
    sp = "random" if task == "F_random" else "scaffold"
    br = None
    for ri, rep in enumerate(reps):
        x = base + ri * width
        minor_x.append(x); minor_lab.append(REP_LABEL[rep])
        for ax, col, lo, hi in ((axes[0], "auprc_lift", "auprc_lift_min", "auprc_lift_max"),
                                (axes[1], "auroc", "auroc_min", "auroc_max")):
            vals = ok[(ok.task == task) & (ok.representation == rep) &
                      (ok.labels == "real") & (ok.split == sp)]
            if task in ("W-target", "W-pair"):
                v = vals[col].median()
                err = None
            else:
                v, err = vals[col].iloc[0], (vals[col].iloc[0] - vals[lo].iloc[0],
                                             vals[hi].iloc[0] - vals[col].iloc[0])
            ax.bar(x, v, width * 0.92, color=BLUE, zorder=2)
            if err:
                ax.errorbar(x, v, yerr=[[err[0]], [err[1]]], fmt="none", ecolor="k",
                            capsize=2.5, lw=1.0, zorder=3)
            p = ok[(ok.task == task) & (ok.representation == rep) &
                   (ok.labels == "permuted") & (ok.split == sp)]
            if not p.empty:
                pv = p[col].median()
                ax.bar(x, pv, width * 0.92, facecolor="none", edgecolor=RED, hatch="////",
                       lw=0.9, zorder=4)
        br = vals["base_rate"].median()
    xlabels.append("%s\nbase rate %.3f" % (label, br))

axes[0].axhline(1.0, color="k", lw=1.0, zorder=1)
axes[0].set_ylabel("AUPRC \u00f7 base rate", fontsize=12)
axes[0].set_title("Phase 2 ligand-only rankers, version 2: enrichment over each task's own "
                  "base rate, with AUROC beneath", fontsize=12.5, loc="left")
axes[1].axhline(0.5, color="k", lw=1.0, zorder=1)
axes[1].set_ylabel("AUROC", fontsize=12)
axes[1].set_ylim(0.40, 0.75)
axes[1].set_xticks(xticks); axes[1].set_xticklabels(xlabels, fontsize=9)
axes[1].set_xticks(minor_x, minor=True)
axes[1].set_xticklabels(minor_lab, minor=True, fontsize=7.5, rotation=90, color=META)
axes[1].tick_params(axis="x", which="minor", length=0, pad=2)
axes[1].tick_params(axis="x", which="major", length=0, pad=62)
for ax in axes:
    ax.spines[["top", "right"]].set_visible(False)
axes[0].legend(handles=[Patch(color=BLUE, label="real labels (solid)"),
                        Patch(facecolor="white", edgecolor=RED, hatch="////",
                              label="permuted-label null"),
                        Line2D([0], [0], color="k", lw=1.0,
                               label="1.0 = the unit's own base rate")],
               fontsize=9, frameon=False, loc="upper right")
fig.text(0.008, 0.012,
         "Bars for the fold tasks are single cells with the 10-seed min-max; bars for the "
         "within-fold tasks are the median over their 14 or 91 units.\nAUPRC is not comparable "
         "across units with different base rates,\nso every axis here is a lift over the unit's "
         "own base rate. The random-split fold cell has no permuted counterpart.",
         fontsize=8.5, color=META, va="bottom", linespacing=1.5)
fig.subplots_adjust(left=0.085, right=0.985, top=0.93, bottom=0.27, hspace=0.12)
fig.savefig(os.path.join(PAN, "panel4_task_vs_representation_v2.png"), dpi=200)
plt.close(fig)

# ---------------- panel 5: per-pair, sorted by lift ----------------
real = pair[(pair.labels == "real") & (pair.representation == "ecfp")].sort_values("auprc_lift")
perm = pair[(pair.labels == "permuted") & (pair.representation == "ecfp")].set_index("unit")
colmap = {"DNA-DNA": "#2d5f8a", "RNA-RNA": "#4f9c6e", "DNA-RNA": "#b5423a"}
fig, axes = plt.subplots(1, 2, figsize=(13.0, 5.2), gridspec_kw={"width_ratios": [1.5, 1]})
ax = axes[0]
pm = perm.reindex(real.unit)
ax.axvspan(pm.auprc_lift.quantile(0.05), pm.auprc_lift.quantile(0.95), color="#e8e8e8",
           zorder=0, label="permuted-label null, 5th-95th centile")
ax.barh(range(len(real)), real.auprc_lift - 1.0, left=1.0,
        color=[colmap[s] for s in real.stratum], height=0.82, zorder=2)
ax.axvline(1.0, color="k", lw=1.0, zorder=3)
ax.set_yticks([]); ax.set_xlabel("AUPRC \u00f7 base rate, ECFP4 (mean of 10 seeds)")
ax.set_ylabel("the 91 quadruplex pairs, sorted")
ax.set_title("Per-pair within-fold enrichment over each pair's own base rate", fontsize=10.5,
             loc="left")
ax.legend(handles=[Patch(color=c, label=s) for s, c in colmap.items()] +
          [Patch(color="#e8e8e8", label="permuted null, 5th-95th centile")],
          fontsize=8.5, loc="lower right", frameon=False)
ax.spines[["top", "right"]].set_visible(False)

ax = axes[1]
order = ["DNA-DNA", "RNA-RNA", "DNA-RNA"]
data = [real[real.stratum == s].auprc_lift.values for s in order]
ax.boxplot(data, tick_labels=["%s\n(n=%d)" % (s, len(d)) for s, d in zip(order, data)],
           widths=0.55, showfliers=False, medianprops=dict(color="k", lw=1.8))
for i, (s, dd) in enumerate(zip(order, data), 1):
    ax.scatter(np.full(len(dd), i) + np.random.default_rng(1).normal(0, 0.06, len(dd)), dd,
               s=16, color=colmap[s], alpha=0.6, edgecolors="none")
ax.axhline(1.0, color="k", lw=1.0)
ax.set_ylabel("AUPRC \u00f7 base rate, ECFP4")
ax.set_title("By backbone stratum\n(post-hoc; not a pre-registered comparison)", fontsize=10.5,
             loc="left")
ax.spines[["top", "right"]].set_visible(False)
n_above = int((real.auprc_lift > 1.0).sum())
fig.text(0.008, 0.012,
         "%d of 91 pairs sit above lift 1.0, but the permuted-label series has median lift "
         "%.3f, so \"above 1.0\" is not evidence: the comparison is against the null band, "
         "not against 1.0." % (n_above, perm.auprc_lift.median()),
         fontsize=8.5, color=META, va="bottom")
fig.tight_layout(rect=[0, 0.055, 1, 1])
fig.savefig(os.path.join(PAN, "panel5_pair_discrimination_v2.png"), dpi=200)
plt.close(fig)

# ---------------- panel 6: per target, lift over AUROC ----------------
t_all = ok[(ok.task == "W-target") & (ok.representation == "ecfp") &
           (ok.labels == "real")].set_index("unit")
t_perm = ok[(ok.task == "W-target") & (ok.representation == "ecfp") &
            (ok.labels == "permuted")].set_index("unit")
t_mono = ok[ok.task == "W-target-mono"].set_index("unit")
EXCLUDED = "MYCN"
order6 = sorted(DNA + [EXCLUDED]) + RNA
XI = {t: i for i, t in enumerate(order6)}
units = [t for t in order6 if t in t_all.index]
mu = [u for u in units if u in t_mono.index]
no_mono = [u for u in units if u not in mu]

fig, axes = plt.subplots(2, 1, figsize=(11.0, 8.0), sharex=True,
                         gridspec_kw={"height_ratios": [1.15, 1], "hspace": 0.1})
for ax, col, lo, hi, ref, name in (
        (axes[0], "auprc_lift", "auprc_lift_min", "auprc_lift_max", 1.0,
         "AUPRC \u00f7 base rate"),
        (axes[1], "auroc", "auroc_min", "auroc_max", 0.5, "AUROC")):
    ax.errorbar([XI[u] - 0.15 for u in units], t_all.loc[units, col],
                yerr=[t_all.loc[units, col] - t_all.loc[units, lo],
                      t_all.loc[units, hi] - t_all.loc[units, col]],
                fmt="o", color=BLUE, ms=6.5, capsize=3, lw=1.3, zorder=3,
                label="all G4 binders (n=759)")
    ax.errorbar([XI[u] + 0.15 for u in mu], t_mono.loc[mu, col],
                yerr=[t_mono.loc[mu, col] - t_mono.loc[mu, lo],
                      t_mono.loc[mu, hi] - t_mono.loc[mu, col]],
                fmt="s", color=ORANGE, ms=5.5, capsize=3, lw=1.3, zorder=3,
                label="monogamous binders only (n=474)")
    ax.plot([XI[u] for u in units], t_perm.loc[units, col], "_", color=RED, ms=14, mew=1.7,
            zorder=4, label="permuted-label null")
    ax.axhline(ref, color=GREY, lw=0.9, zorder=1)
    ax.axvspan(XI[EXCLUDED] - 0.5, XI[EXCLUDED] + 0.5, color="#ececec", zorder=0)
    ax.set_ylabel(name, fontsize=12)
    ax.spines[["top", "right"]].set_visible(False)
    for u in no_mono:
        ax.text(XI[u] + 0.15, ax.get_ylim()[0], "n.d.", ha="center", va="bottom", fontsize=8.5,
                color=ORANGE, style="italic", zorder=3)
axes[0].text(XI[EXCLUDED], axes[0].get_ylim()[0], "not\npowered", ha="center", va="bottom",
             fontsize=8.5, color=META, style="italic", zorder=3)
axes[0].set_title("Per-target within-fold ranking: all G4 binders against the monogamous "
                  "subset, on both metrics", fontsize=12.5, loc="left")
axes[0].legend(fontsize=9, frameon=False, ncol=3, loc="upper right")
axes[1].set_xticks(range(len(order6)))
axes[1].set_xticklabels(order6, rotation=45, ha="right", fontsize=10)
for lab in axes[1].get_xticklabels():
    if lab.get_text() == EXCLUDED:
        lab.set_color(META); lab.set_style("italic")
nd = len(DNA) + 1
for ax in axes:
    ax.axvline(nd - 0.5, color="k", lw=1.1, zorder=2)
fig.text(0.008, 0.012,
         "All 15 ROBIN G-quadruplex targets; DNA block then RNA block. MYCN screened on 5,756 "
         "compounds against 21k-24.5k for the rest, so it is not powered.\n"
         "n.d. = too few monogamous binders to fit a per-target ranker. Each target's base rate "
         "is its share of the 759 binders and differs\nbetween targets, which is why the top "
         "axis is a lift and not a raw AUPRC.",
         fontsize=8.5, color=META, va="bottom", linespacing=1.5)
fig.subplots_adjust(left=0.085, right=0.985, top=0.93, bottom=0.30, hspace=0.15)
fig.savefig(os.path.join(PAN, "panel6_target_discrimination_v2.png"), dpi=200)
plt.close(fig)

# ---------------- panel 7: precision-recall for the fold tasks ----------------
def pr_from_scores(path, task, rep="ecfp", labels="real"):
    """Out-of-fold PR curve, averaged over seeds on a common recall grid."""
    if not os.path.exists(path):
        return None
    sc = pd.read_csv(path)
    sc = sc[(sc.task == task) & (sc.representation == rep) & (sc.labels == labels)]
    if sc.empty:
        return None
    from sklearn.metrics import precision_recall_curve
    grid = np.linspace(0.01, 1.0, 200)
    curves = []
    for _, g in sc.groupby("seed"):
        p, r, _ = precision_recall_curve(g.y_true.values, g.score.values)
        curves.append(np.interp(grid, r[::-1], p[::-1]))
    return grid, np.mean(curves, axis=0), float(sc.y_true.mean())


fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8))
panels = [("F-RNA-primary", os.path.join(TAB, "phase2_fold_primary_scores.csv.gz"),
           "Primary fold task (backbone-matched)\n6 RNA quadruplexes vs the 21 non-G4 RNA targets"),
          ("F", os.path.join(TAB, "phase2_fold_task_scores.csv.gz"),
           "Secondary fold task\n14 quadruplexes, backbone-mixed, vs the whole library")]
for ax, (task, path, title) in zip(axes, panels):
    got = pr_from_scores(path, task)
    if got is None:
        ax.text(0.5, 0.5, "scores for this task were not saved", ha="center", va="center",
                fontsize=10, color=META, transform=ax.transAxes)
        ax.set_title(title, fontsize=10, loc="left")
        continue
    grid, prec, base = got
    ax.plot(grid, prec, color=BLUE, lw=2.0, label="ECFP4, real labels")
    pnull = pr_from_scores(path, task, labels="permuted")
    if pnull is not None:
        ax.plot(pnull[0], pnull[1], color=RED, lw=1.4, ls="--", label="permuted-label null")
    ax.axhline(base, color="k", lw=1.0)
    ax.annotate("base rate %.3f" % base, xy=(0.99, base), xycoords=ax.get_yaxis_transform(),
                xytext=(0, 7), textcoords="offset points", fontsize=8.5, va="bottom",
                ha="right", color=META)
    c = cell(task, "ecfp")
    if c is not None and not np.isnan(c.get("ef10", np.nan)):
        top = c["ef10"] * base
        ax.plot([0.10], [top], "o", color="k", ms=6, zorder=5)
        ax.annotate("top 10%% of the ranked list\nis %.1f%% binders (%.1fx)"
                    % (100 * top, c["ef10"]), (0.10, top), textcoords="offset points",
                    xytext=(14, 10), fontsize=8.5, color="k")
    ax.set_xlabel("recall"); ax.set_ylabel("precision")
    ax.set_xlim(0, 1); ax.set_ylim(0, max(0.35, float(np.nanmax(prec)) * 1.15))
    ax.set_title(title, fontsize=10, loc="left")
    ax.legend(fontsize=8.5, frameon=False, loc="upper right")
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle("What the fold model actually does: precision against recall, out of fold",
             fontsize=12, x=0.008, ha="left")
fig.tight_layout(rect=[0, 0, 1, 0.93])
fig.savefig(os.path.join(PAN, "panel7_fold_task_pr_v2.png"), dpi=200)
plt.close(fig)

# ---------------- headline numbers ----------------
summary = {}
for task in ("F-RNA-primary", "F-RNA-vs-silent", "F", "F_random"):
    c = cell(task, "ecfp", split="random" if task == "F_random" else "scaffold")
    if c is not None:
        summary[task] = {k: (None if pd.isna(c.get(k, np.nan)) else float(c[k]))
                         for k in ("n", "n_pos", "base_rate", "auprc", "auprc_lift", "ef1",
                                   "ef5", "ef10", "auroc")}
        summary[task]["top_decile_precision"] = (
            None if pd.isna(c.get("ef10", np.nan)) else round(float(c["ef10"] * c["base_rate"]), 4))
for task in ("W-target", "W-pair", "W-target-mono"):
    g = ok[(ok.task == task) & (ok.representation == "ecfp") & (ok.labels == "real")]
    p = ok[(ok.task == task) & (ok.representation == "ecfp") & (ok.labels == "permuted")]
    summary[task] = {"units": int(len(g)),
                     "median_base_rate": round(float(g.base_rate.median()), 4),
                     "median_auprc_lift": round(float(g.auprc_lift.median()), 4),
                     "median_auroc": round(float(g.auroc.median()), 4),
                     "permuted_median_auprc_lift":
                         None if p.empty else round(float(p.auprc_lift.median()), 4)}
summary["W_pair_by_stratum"] = {
    s: {"pairs": int(len(g)), "median_auprc_lift": round(float(g.auprc_lift.median()), 4),
        "median_auroc": round(float(g.auroc.median()), 4)}
    for s, g in real.groupby("stratum")}
with open(os.path.join(TAB, "phase2_summary_v2.json"), "w") as f:
    json.dump(summary, f, indent=2)
print(json.dumps(summary, indent=2))
print("panels written to", PAN)
