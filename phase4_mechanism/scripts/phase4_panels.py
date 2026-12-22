#!/usr/bin/env python3
"""Phase 4 and 4b panels.  Reads only the committed tables and fits nothing.

    python3 -I phase4_panels.py <phase4_tables_dir> <phase4b_tables_dir> <panels_dir>

    phase4_panel_ablation.png   core-versus-loop ablation, and the same under
                                permuted region labels
    phase4_panel_geometry.png   where the poses sit, hits against non-hits, and
                                every structure term against ligand size
    phase4b_panel_rungs.png     rungs P1-P4 under the scaffold split and
                                leave-one-target-out, and the 2'-OH ablation

Reporting rule in force (`phase2_ligand_only_baselines/panels_v2_spec.md` section 6):
a ranking number is AUPRC with its base rate, or a lift over it, with AUROC
beside it -- never AUROC alone.  Titles describe what the panel shows; no title
here carries a mechanism claim, because `../prereg.md` section 0 bars one.
"""
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from matplotlib.patches import Patch

import glob as _glob
import pathlib
_plugins = os.environ.get("CS_PLUGINS") or (os.environ["CS_WORKDIR"].rpartition("/claude-science-work/")[0] if os.environ.get("CS_WORKDIR") else os.environ.get("HOME", "")) + "/.claude/plugins/synced/*"
try:
    _helper_files = [f for g in ("", "~g*") for f in _glob.glob(_plugins + "/claude-science" + g + "/skills/sci-core-figure-style/kernel.py") if os.path.isfile(f) and os.access(f, os.R_OK) and (_plugins == os.environ.get("CS_PLUGINS") or os.name == "posix" and all(not s.st_mode & (0o22 if s.st_gid else 2) and s.st_uid in (0, os.getuid()) for s in map(os.stat, [f, *list(pathlib.Path(f).parents)[:8]])))]
    exec(pathlib.Path(max(_helper_files, key=os.path.getctime) if len({f.rpartition("/claude-science")[0] for f in _helper_files}) == 1 else "/helpers-not-found").read_text(encoding="utf-8"))
except OSError:
    print("figure helpers not loaded")
    apply_figure_style = lambda **k: None
    set_frame = panel_letter = goodness_arrow = check_figure = lambda *a, **k: None
    panel_crops = lambda *a, **k: {}
    render_check = lambda *a, **k: dict.fromkeys(("overlaps", "outside", "cut", "small", "on_data"), ())

FOCAL = "#1F6FB4"
MUTED = "#9AA3AB"
WARM = "#C2622A"
META = "#6B6B6B"
RED = "#B03A2E"

BLOCKS = [("ligand_only", "ligand only"),
          ("core_only", "core only"),
          ("loop_only", "loop only"),
          ("core_plus_loop", "core + loop"),
          ("structure_all", "all structure"),
          ("ligand_plus_structure", "ligand + structure")]
# Evidence grade per target, from Phase 4x audit A2; printed on every per-target
# figure, as `phase4_mechanism/README.md` requires.
GRADE = {"KRAS": "E2", "TERRA": "E2", "CKIT": "E3"}


def rd(path):
    if not os.path.exists(path):
        return []
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def num(v, default=np.nan):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def cell_label(job, target, pdb):
    return f"{target}\n{pdb}"


def panel_ablation(tdir, out):
    cells = [r for r in rd(os.path.join(tdir, "phase4_cells.csv"))
             if r["model"] == "gbm"]
    if not cells:
        print("no phase4_cells.csv rows; ablation panel skipped")
        return
    # One column per CELL, not per target: CKIT has two docked structures and
    # TERRA's ligand set was also docked into the non-quadruplex decoy, so a
    # column keyed on the target name would silently show one cell's numbers
    # under another cell's label.
    obs = [r for r in cells if r["partition"] == "obs"]
    quad = [r for r in obs if r["receptor_pdb"] != "1CSL"]
    jobs = sorted({(r["job_id"], r["target"], r["receptor_pdb"]) for r in quad},
                  key=lambda t: (t[1], t[2]))
    cols = [(j, cell_label(*j)) for j in jobs] + [
        (None, "MYC_Pu22\n(none)")]
    fig = plt.figure(figsize=(7.2, 4.0))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.85, 1.0], wspace=0.3,
                          left=0.085, right=0.985, top=0.80, bottom=0.14)
    ax = fig.add_subplot(gs[0, 0])
    colour = {"ligand_only": WARM, "core_only": FOCAL, "loop_only": "#7FB3D9",
              "core_plus_loop": "#13456B", "structure_all": MUTED,
              "ligand_plus_structure": "#C9CED3"}
    hatches = {"loop_only": "///", "ligand_plus_structure": "..."}
    w = 0.82 / len(BLOCKS)
    for bi, (key, lab) in enumerate(BLOCKS):
        xs, ys, los, his = [], [], [], []
        for ti, (job, _lab) in enumerate(cols):
            if job is None:
                continue
            row = next((r for r in quad if r["job_id"] == job[0]
                        and r["feature_set"] == key), None)
            if row is None:
                continue
            xs.append(ti + bi * w - 0.41 + w / 2)
            ys.append(num(row["auprc_lift"]))
            los.append(num(row.get("auprc_lift_min"), num(row["auprc_lift"])))
            his.append(num(row.get("auprc_lift_max"), num(row["auprc_lift"])))
        if not xs:
            continue
        ax.bar(xs, ys, width=w * 0.9, color=colour[key], hatch=hatches.get(key),
               edgecolor="white", linewidth=0.4, label=lab, zorder=2)
        ax.vlines(xs, los, his, color="#333333", linewidth=0.7, zorder=3)
    ax.axhline(1.0, color=RED, linewidth=0.9, linestyle="--", zorder=1)
    ax.annotate("no MYC\nconstruct\nstructure:\n6YY4 is a\nclose sequence\nvariant,\nnot MYC",
                (len(cols) - 1, 0.06), ha="center", va="bottom", fontsize=7,
                color=META, linespacing=1.25)
    ax.bar([len(cols) - 1], [0.02], width=0.8, color="none", edgecolor=META,
           hatch="xx", linewidth=0.6, zorder=2)
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([l for _, l in cols], fontsize=7)
    ax.set_ylim(0, 1.75)
    ax.set_ylabel("AUPRC ÷ base rate (out-of-fold)\ndashed line 1.0 = this cell's own base rate")
    ax.set_title("No structure block separates from the ligand-only\n"
                 "block beyond the spread across seeds", loc="left")
    ax.legend(fontsize=7, ncol=3, handlelength=1.1, columnspacing=0.9,
              loc="lower left", bbox_to_anchor=(0.0, 1.14), frameon=False)
    panel_letter(ax, "a", dx=-0.09)
    goodness_arrow(ax, "higher = better")

    # --- observed against permuted region labels, per cell --------------------
    ax2 = fig.add_subplot(gs[0, 1])
    keys = [(k, l) for k, l in BLOCKS if k != "ligand_only"]
    pairs = []
    for key, lab in keys:
        o = [num(r["auprc_lift"]) for r in quad if r["feature_set"] == key]
        p = [num(r["auprc_lift"]) for r in cells
             if r["partition"].startswith("perm") and r["feature_set"] == key
             and r["receptor_pdb"] != "1CSL"]
        if o and p:
            pairs.append((lab, float(np.mean(o)), float(np.mean(p)),
                          float(np.min(p)), float(np.max(p))))
    if pairs:
        y = np.arange(len(pairs))
        ax2.barh(y + 0.19, [p[1] for p in pairs], height=0.34, color=FOCAL,
                 label="region labels as found", zorder=3)
        ax2.hlines(y - 0.19, [p[3] for p in pairs], [p[4] for p in pairs],
                   color=MUTED, linewidth=4.5, zorder=2,
                   label="scrambled: range over 5 draws")
        ax2.plot([p[2] for p in pairs], y - 0.19, "D", color="#333333",
                 markersize=4, zorder=4, label="scrambled: mean")
        ax2.set_yticks(y)
        ax2.set_yticklabels([p[0] for p in pairs], fontsize=7)
        ax2.axvline(1.0, color=RED, linewidth=0.9, linestyle="--", zorder=1)
        ax2.set_xlabel("AUPRC ÷ base rate, mean over cells")
        ax2.set_title("Scrambling which residue is core\ncosts nothing", loc="left")
        ax2.legend(fontsize=7, handlelength=1.1, loc="lower left",
                   bbox_to_anchor=(0.0, 1.14), frameon=False)
        ax2.set_xlim(0, max(max(p[1], p[4]) for p in pairs) * 1.12)
    panel_letter(ax2, "b", dx=-0.22)
    fig.savefig(out)
    print(check_figure(fig, out, final_width_in=7.2, min_pt=7) or "")
    plt.close(fig)
    print(f"wrote {out}")


def panel_geometry(tdir, out):
    occ = rd(os.path.join(tdir, "phase4_occupancy.csv"))
    size = rd(os.path.join(tdir, "phase4_size_confound.csv"))
    if not occ and not size:
        print("no geometry tables; panel skipped")
        return
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 4.0),
                             gridspec_kw={"wspace": 0.3, "top": 0.86,
                                          "bottom": 0.30, "left": 0.085,
                                          "right": 0.985})
    ax = axes[0]
    regs = [("terminal_tetrad", "terminal tetrad", "o"),
            ("internal_tetrad", "internal tetrad", "s"),
            ("loop", "loop", "^"), ("flank", "flank", "v"),
            ("groove_backbone", "groove / backbone", "D")]
    recs = sorted({r["receptor"] for r in occ})
    rcol = {"terminal_tetrad": FOCAL, "internal_tetrad": "#4C3B8F",
            "loop": WARM, "flank": "#2E7D5B", "groove_backbone": META}
    pts = []
    for rec in recs:
        h = next((r for r in occ if r["receptor"] == rec and r["class"] == "hit"), None)
        n = next((r for r in occ if r["receptor"] == rec and r["class"] == "non-hit"), None)
        if h is None or n is None:
            continue
        for key, lab, mk in regs:
            yv, xv = num(h.get(key, 0), 0.0), num(n.get(key, 0), 0.0)
            if yv == 0.0 and xv == 0.0:
                continue
            pts.append((rec, key, lab, mk, xv, yv))
    ax.plot([0, 1], [0, 1], color=RED, linewidth=0.9, linestyle="--", zorder=1)
    for rec, key, lab, mk, xv, yv in pts:
        ax.scatter([xv], [yv], s=30, marker=mk, color=rcol.get(key, META),
                   linewidths=0.4, edgecolors="white", zorder=3)
    worst = sorted(pts, key=lambda t: -abs(t[5] - t[4]))[:2]
    for rec, key, lab, mk, xv, yv in worst:
        ax.annotate(f"{rec} {lab.split(' ')[0]} {100 * (yv - xv):+.0f} pp",
                    (xv, yv), xytext=(0, 15) if yv > xv else (24, -20),
                    textcoords="offset points", fontsize=7, color=META,
                    ha="center" if yv > xv else "left",
                    arrowprops=dict(arrowstyle="-", color=META,
                                    linewidth=0.5, shrinkA=0, shrinkB=3))
    mks = [Line2D([0], [0], marker=mk, color="none", markerfacecolor=rcol[key],
                  markeredgecolor="white", markeredgewidth=0.4, markersize=5,
                  label=lab)
           for key, lab, mk in regs if any(p[1] == key for p in pts)]
    mks.append(Line2D([0], [0], color=RED, linewidth=0.9, linestyle="--",
                      label="no difference"))
    ax.legend(handles=mks, fontsize=7, ncol=3, handlelength=1.3,
              columnspacing=0.7, loc="upper left",
              bbox_to_anchor=(0.0, -0.20), frameon=False)
    ax.set_xlabel("fraction among non-hits")
    ax.set_ylabel("fraction among hits\ndashed line = no difference")
    ax.set_title("Hit and non-hit poses land in the same\n"
                 "regions, to within 10 pp, on all five cells",
                 loc="left")
    ax.set_xlim(-0.06, 1.06)
    ax.set_ylim(-0.06, 1.14)
    panel_letter(ax, "a", dx=-0.22, dy=1.06)

    ax2 = axes[1]
    if size:
        rows = [r for r in size if r["feature"] != "n_ligand_heavy (the confound itself)"]
        x = [abs(num(r["spearman_with_heavy_atoms"], 0.0)) for r in rows]
        y = [num(r["univariate_auroc"], 0.5) for r in rows]
        ax2.scatter(x, y, s=12, color=MUTED, alpha=0.75, linewidths=0, zorder=2)
        hv = [r for r in size if r["feature"].startswith("n_ligand_heavy")]
        if hv:
            ax2.scatter([1.0] * len(hv), [num(r["univariate_auroc"], 0.5) for r in hv],
                        s=34, color=WARM, marker="D", zorder=4,
                        label="ligand heavy-atom count itself, one point per cell")
        ax2.axhline(0.5, color=RED, linewidth=0.9, linestyle="--", zorder=1)
        ax2.set_xlabel("|Spearman| with ligand heavy-atom count")
        ax2.set_ylabel("AUROC of that one term alone")
        ax2.set_title("Each structure term, against how\nmuch of it is ligand size", loc="left")
        h2, l2 = ax2.get_legend_handles_labels()
        h2.append(Line2D([0], [0], color=RED, linewidth=0.9, linestyle="--"))
        l2.append("0.5 = no ranking at all")
        ax2.legend(h2, l2, fontsize=7, handlelength=1.3, loc="upper left",
                   bbox_to_anchor=(0.0, -0.20), frameon=False)
        ax2.margins(0.08)
    panel_letter(ax2, "b", dx=-0.18, dy=1.10)
    fig.savefig(out)
    print(check_figure(fig, out, final_width_in=7.2, min_pt=7) or "")
    plt.close(fig)
    print(f"wrote {out}")


def panel_rungs(bdir, out):
    rows = rd(os.path.join(bdir, "phase4b_rungs.csv"))
    if not rows:
        print("no phase4b_rungs.csv; rung panel skipped")
        return
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 4.2),
                             gridspec_kw={"width_ratios": [1.15, 1.0],
                                          "wspace": 0.42, "top": 0.84,
                                          "bottom": 0.34, "left": 0.085,
                                          "right": 0.985})
    ax = axes[0]
    short = {"P1_named_terms": "P1  named terms",
             "P2_region_labels_scrambled": "P2  regions scrambled",
             "P3_ecfp4_frozen_SUBSTITUTED_for_unimol": "P3  frozen ECFP4",
             "P4_named_plus_learned_residual": "P4  named + residual",
             "thick_named_plus_target_onehot": "thick: + target one-hot"}
    rungs = [r for r in short if any(x["rung"] == r for x in rows)]
    xs = np.arange(len(rungs))
    for ci, (exp, col, hatch, lab) in enumerate(
            (("rungs_scaffold_cv", FOCAL, None, "scaffold GroupKFold(5)"),
             ("leave_one_target_out", MUTED, "///",
              "leave-one-target-out (3 held-out targets)"))):
        vals, los, his = [], [], []
        for s_ in rungs:
            v = [num(r["auprc_lift"]) for r in rows if r["experiment"] == exp
                 and r["rung"] == s_ and r["model"] == "gbm"]
            lo = [num(r.get("auprc_lift_min"), np.nan) for r in rows
                  if r["experiment"] == exp and r["rung"] == s_
                  and r["model"] == "gbm"]
            hi = [num(r.get("auprc_lift_max"), np.nan) for r in rows
                  if r["experiment"] == exp and r["rung"] == s_
                  and r["model"] == "gbm"]
            vals.append(float(np.nanmean(v)) if v else np.nan)
            los.append(float(np.nanmin(lo)) if lo else np.nan)
            his.append(float(np.nanmax(hi)) if hi else np.nan)
        pos = xs + (ci - 0.5) * 0.4
        ax.bar(pos, vals, width=0.38, color=col, hatch=hatch,
               edgecolor="white", linewidth=0.4, label=lab, zorder=2)
        ax.vlines(pos, los, his, color="#333333", linewidth=0.7, zorder=3)
    ax.axhline(1.0, color=RED, linewidth=0.9, linestyle="--", zorder=1)
    ax.set_xticks(xs)
    ax.set_xticklabels([short[s_] for s_ in rungs], fontsize=7, rotation=28,
                       ha="right")
    ax.set_ylabel("AUPRC ÷ base rate")
    ax.set_title("A frozen ligand fingerprint beats the named\n"
                 "terms, which sit at their own base rate", loc="left")
    hs, ls = ax.get_legend_handles_labels()
    hs.append(Line2D([0], [0], color=RED, linewidth=0.9, linestyle="--"))
    ls.append("1.0 = the base rate of the evaluated rows")
    ax.legend(hs, ls, fontsize=7, handlelength=1.4, loc="upper left",
              bbox_to_anchor=(-0.02, -0.30), frameon=False)
    ax.margins(y=0.14)
    panel_letter(ax, "a", dx=-0.16, dy=1.06)

    ax2 = axes[1]
    exps = [("ablation_2OH_pooled_hit_task", "pooled hit task\n(4 cells, base 0.276)"),
            ("ablation_2OH_backbone_readout", "is the target RNA?\n(base 0.522)"),
            ("ablation_2OH_within_RNA", "within RNA, both cells\n(base 0.218)"),
            ("ablation_2OH_within_RNA_quadruplex_only",
             "within the RNA quadruplex\nalone (base 0.395)")]
    exps = [e for e in exps if any(r["experiment"] == e[0] for r in rows)]
    y = np.arange(len(exps))
    for ci, (rung, col, hatch, lab) in enumerate(
            (("with_2OH", FOCAL, None, "2'-OH terms kept"),
             ("without_2OH", MUTED, "///", "2'-OH terms ablated"))):
        vals, los, his = [], [], []
        for key, _ in exps:
            r = next((x for x in rows if x["experiment"] == key
                      and x["rung"] == rung), None)
            vals.append(num(r["auprc_lift"]) if r else np.nan)
            los.append(num(r.get("auprc_lift_min"), np.nan) if r else np.nan)
            his.append(num(r.get("auprc_lift_max"), np.nan) if r else np.nan)
        pos = y + (0.5 - ci) * 0.38
        ax2.barh(pos, vals, height=0.36, color=col, hatch=hatch,
                 edgecolor="white", linewidth=0.4, label=lab, zorder=2)
        ax2.hlines(pos, los, his, color="#333333", linewidth=0.7, zorder=3)
    ctl_handle = None
    ctl = next((r for r in rows
                if r["experiment"] == "control_receptor_onehot_only"), None)
    pooled = next((k for k, (key, _) in enumerate(exps)
                   if key == "ablation_2OH_pooled_hit_task"), None)
    if ctl and pooled is not None:
        v = num(ctl["auprc_lift"])
        ax2.vlines(v, pooled - 0.46, pooled + 0.46, color=WARM, linewidth=1.4,
                   linestyle=":", zorder=5)
        ctl_handle = Line2D([0], [0], color=WARM, linewidth=1.4,
                            linestyle=":",
                            label="receptor identity alone on the pooled "
                                  f"hit task: {v:.2f}")
    ax2.set_yticks(y)
    ax2.set_yticklabels([l for _, l in exps], fontsize=7)
    ax2.axvline(1.0, color=RED, linewidth=0.9, linestyle="--", zorder=1)
    ax2.set_xlabel("AUPRC ÷ base rate of that read-out")
    ax2.set_title("Removing the 2'-OH terms changes\nnone of the four read-outs",
                  loc="left")
    h3, l3 = ax2.get_legend_handles_labels()
    if ctl_handle is not None:
        h3.append(ctl_handle)
        l3.append(ctl_handle.get_label())
    ax2.legend(h3, l3, fontsize=7, handlelength=1.4, loc="upper left",
               bbox_to_anchor=(-0.42, -0.14), frameon=False)
    ax2.set_xlim(0, 2.35)
    panel_letter(ax2, "b", dx=-0.42, dy=1.06)
    fig.savefig(out)
    print(check_figure(fig, out, final_width_in=7.2, min_pt=7) or "")
    plt.close(fig)
    print(f"wrote {out}")


def main(tdir, bdir, pdir):
    apply_figure_style()
    os.makedirs(pdir, exist_ok=True)
    panel_ablation(tdir, os.path.join(pdir, "phase4_panel_ablation.png"))
    panel_geometry(tdir, os.path.join(pdir, "phase4_panel_geometry.png"))
    panel_rungs(bdir, os.path.join(pdir, "phase4b_panel_rungs.png"))
    return 0


if __name__ == "__main__":
    if len(sys.argv) < 4:
        raise SystemExit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2], sys.argv[3]))
