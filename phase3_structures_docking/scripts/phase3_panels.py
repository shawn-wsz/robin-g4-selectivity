#!/usr/bin/env python3
"""Phase 3 re-run panels: the rDock arm, pose geometry, Phase 4b region tags.

Reads only the committed tables, fits nothing, and draws three figures:

    phase3_panel_rdock.png       cavity detection, the gate under rDock, agreement
    phase3_panel_pose.png        top-pose region occupancy and its stability
    phase3_panel_phase4b.png     region occupancy of hits against non-hits

Reporting rule in force (phase2 panels_v2_spec.md section 6): a ranking number is
AUPRC with its base rate, or a lift over it, with AUROC beside it -- never AUROC
alone.  Titles are descriptive: a per-cell figure never carries a per-target
claim, and nothing here is evidence for a mechanism.

    python3 -I phase3_panels.py <tables_dir> <panels_dir> [rdock_dir]
"""
import csv
import glob
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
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

TAB = sys.argv[1]
PAN = sys.argv[2]
RDOCK = sys.argv[3] if len(sys.argv) > 3 else os.path.join(os.path.dirname(TAB), "rdock")
os.makedirs(PAN, exist_ok=True)

# The palette Phase 2's panels use, kept so the board reads as one piece.
BLUE, RED, GREY, ORANGE, META = "#3b6ea5", "#b5423a", "#8a8a8a", "#c98a2b", "#6B6B6B"
GREEN, PURPLE = "#4f7d4a", "#6a5a8c"
REGIONS = ["terminal_tetrad", "internal_tetrad", "loop", "groove_backbone",
           "flank", "non_quadruplex"]
REGION_LABEL = {"terminal_tetrad": "terminal tetrad face",
                "internal_tetrad": "internal tetrad", "loop": "loop",
                "groove_backbone": "groove / backbone", "flank": "5'/3' flank",
                "non_quadruplex": "no tetrad in receptor"}
REGION_COLOR = {"terminal_tetrad": BLUE, "internal_tetrad": PURPLE,
                "loop": ORANGE, "groove_backbone": GREY, "flank": GREEN,
                "non_quadruplex": "#cfcfcf"}
CELL_LABEL = {"terra_3ibk": "TERRA\n3IBK", "ckit_2o3m": "CKIT\n2O3M",
              "ckit_4wo2": "CKIT\n4WO2", "kras_7x8m": "KRAS\n7X8M",
              "kras_6t2g": "KRAS\n6T2G", "terra_2m18": "TERRA\n2M18",
              "terra_1csl": "TERRA\n1CSL", "ckit_1csl": "CKIT\n1CSL",
              "kras_1csl": "KRAS\n1CSL"}


def rows(path):
    if not os.path.exists(path):
        return []
    return list(csv.DictReader(open(path, newline="")))


def f(r, k, d=float("nan")):
    try:
        return float(r[k])
    except (KeyError, TypeError, ValueError):
        return d


def cell_key(job_id):
    p = job_id.split("_")
    return "%s_%s" % (p[0], p[1])


def is_repeat(job_id):
    """True for a cell that repeats another with one thing changed (a second
    seed, or the 50-runs-per-ligand convergence cell).  A repeat shares its
    cell_key with the cell it repeats, so without this test it would silently
    overwrite it in any dict keyed that way, and would be counted as a seventh
    independent cell in any count of rows."""
    return job_id.endswith("_s2") or "_n50_" in job_id


# ----------------------------------------------------------------- figure 1
def fig_rdock():
    cav = rows(os.path.join(RDOCK, "phase3_rdock_cavities.csv"))
    gate_r = rows(os.path.join(TAB, "phase3_rdock_gate.csv"))
    gate_v = rows(os.path.join(TAB, "phase3_score_validation.csv"))
    agree = rows(os.path.join(TAB, "phase3_rdock_agreement.csv"))
    ctl = rows(os.path.join(TAB, "phase3_rdock_controls.csv"))
    size_auroc = {cell_key(r["job_id"]): f(r, "auroc") for r in ctl
                  if r["score"] == "heavy_atoms_negated"
                  and not is_repeat(r["job_id"])}
    if not gate_r:
        print("no rDock gate table yet -- figure 1 skipped")
        return None

    # Three rows: the two narrow panels share the top row, and the two panels
    # with one column per cell take a full width each -- with the decoy cells in,
    # eight two-line tick labels do not fit in half a page width.
    fig = plt.figure(figsize=(7.1, 8.1))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.05, 1.05])
    ax1 = fig.add_subplot(gs[0, 0])      # (a) cavity volume per receptor
    ax4 = fig.add_subplot(gs[0, 1])      # (b) what each score agrees with
    ax2 = fig.add_subplot(gs[1, :])      # (c) AUROC per cell against its bar
    ax3 = fig.add_subplot(gs[2, :])      # (d) the same cells as enrichment

    # (a) cavity volume per receptor, quadruplex against the non-quadruplex decoy
    probe = rows(os.path.join(RDOCK, "phase3_rdock_cavity_probe.csv"))
    order = [r["receptor"] for r in probe]
    vals = [f(r, "total_volume_A3", 0.0) for r in probe]
    isq = [r["is_quadruplex"] == "1" for r in probe]
    tgt = [r["target"] for r in probe]
    cols = [BLUE if q else RED for q in isq]
    ax1.bar(range(len(order)), vals, color=cols, width=0.68)
    nzero = 0
    for i, v in enumerate(vals):
        if v == 0:
            nzero += 1
            ax1.plot([i - 0.34, i + 0.34], [0, 0], color=BLUE, lw=2.2,
                     solid_capstyle="butt")
            ax1.annotate("none", (i, 40), ha="center", va="bottom",
                         fontsize=7, color=META)
    ax1.set_xticks(range(len(order)))
    # one line, slanted: seven two-line labels in half a page width put "TERRA"
    # straight against "TERRA" on the row above the axis
    ax1.set_xticklabels(["%s  %s" % ("decoy" if t.startswith("non-G4") else t, p_)
                         for p_, t in zip(order, tgt)], fontsize=7,
                        rotation=35, ha="right", rotation_mode="anchor")
    ax1.set_ylabel("detected cavity volume (Å$^3$)")
    ax1.set_title("No cavity on %d of %d quadruplexes"
                  % (nzero, sum(1 for q in isq if q)))
    ax1.set_ylim(0, max(vals) * 1.18 if vals else 1.0)
    panel_letter(ax1, "a", dx=-0.26)

    # (b) AUROC per cell: rDock beside the Vina-family cell on the same receptor
    def gate_points(gr, gv):
        pts = []
        for r in gr:
            if is_repeat(r["job_id"]):
                continue
            pts.append((cell_key(r["job_id"]), "rDock", f(r, "auroc"),
                        f(r, "auroc_ci_lo"), f(r, "auroc_ci_hi"),
                        f(r, "perm_null_lo"), f(r, "perm_null_hi"),
                        f(r, "phase2_auroc_seed_max"), f(r, "auprc_lift"),
                        f(r, "phase2_lift_at_this_base_rate"), r.get("gate", "")))
        have = {p[0] for p in pts}
        seen = set()
        for r in gv:
            k = cell_key(r["job_id"])
            # one Vina cell per receptor: the seed-1 cell of the first scoring
            # function listed, so the two arms are compared like for like.
            if k not in have or k in seen:
                continue
            seen.add(k)
            pts.append((k, "Vina family", f(r, "auroc"),
                        f(r, "auroc_ci_lo"), f(r, "auroc_ci_hi"),
                        f(r, "auroc_perm_p05"), f(r, "auroc_perm_p95"),
                        float("nan"), f(r, "auprc_lift"), float("nan"),
                        ""))
        return pts

    pts = gate_points(gate_r, gate_v)
    # the repeat cells, drawn beside the cell they repeat rather than as cells
    # of their own
    reps = [(cell_key(r["job_id"]), f(r, "auroc"), f(r, "auprc_lift"),
             "D" if "_n50_" in r["job_id"] else "o")
            for r in gate_r if is_repeat(r["job_id"])]
    keys = []
    for k, *_ in pts:
        if k not in keys:
            keys.append(k)
    keys = [k for k in keys if not k.endswith("1csl")] + \
           [k for k in keys if k.endswith("1csl")]
    xpos = {k: i for i, k in enumerate(keys)}
    off = {"rDock": -0.17, "Vina family": 0.17}
    mk = {"rDock": "o", "Vina family": "s"}
    for k, prog, a, lo, hi, nlo, nhi, thr, lift, lthr, g in pts:
        x = xpos[k] + off[prog]
        c = RED if prog == "rDock" else BLUE
        ax2.plot([x, x], [nlo, nhi], color="#d8d8d8", lw=5,
                 solid_capstyle="butt", zorder=1)
        ax2.plot([x, x], [lo, hi], color=c, lw=1.1, zorder=2)
        ax2.plot([x], [a], mk[prog], color=c, ms=5, zorder=3,
                 markeredgecolor="white", markeredgewidth=0.5)
        if prog == "rDock" and thr == thr:
            ax2.plot([xpos[k] - 0.36, xpos[k] + 0.36], [thr, thr], color=META,
                     lw=1.0, ls=(0, (3, 2)), zorder=2)
        if prog == "rDock" and g == "PASS":
            ax2.annotate("passes", (x, hi), ha="center", va="bottom",
                         xytext=(0, 4), textcoords="offset points",
                         fontsize=7, color=RED)
    for k, a, lift, marker in reps:
        if k in xpos:
            ax2.plot([xpos[k] + off["rDock"] - 0.15], [a], marker, ms=5,
                     markerfacecolor="none", markeredgecolor=RED,
                     markeredgewidth=1.1, zorder=3)
    for k in keys:
        if k in size_auroc:
            ax2.plot([xpos[k]], [size_auroc[k]], "v", color=ORANGE, ms=5,
                     zorder=3, markeredgecolor="white", markeredgewidth=0.5)
    ax2.axhline(0.5, color=META, lw=0.7, ls=":")
    ax2.set_xticks(range(len(keys)))
    ax2.set_xticklabels([CELL_LABEL.get(k, k) + ("*" if k.endswith("1csl") else "")
                         for k in keys], fontsize=7)
    if any(k.endswith("1csl") for k in keys):
        ax2.set_xlabel("* non-quadruplex decoy receptor", fontsize=7, color=META)
    ax2.set_ylabel("AUROC, ROBIN hit vs non-hit\n(dotted line, 0.5 = chance)")
    # Gate cells only: a decoy cell is scored against a receptor that is not a
    # quadruplex, so it was never a candidate to clear the gate, and a repeat is
    # not a cell of its own.  Counting either here would understate the pass.
    cells = [r for r in gate_r
             if not is_repeat(r["job_id"]) and r.get("role") == "gate"]
    npass = sum(1 for r in cells if r.get("gate") == "PASS")
    ax2.set_title("%d of %d rDock gate cells clears its threshold"
                  % (npass, len(cells)) if npass
                  else "No gate cell reaches its threshold")
    ax2.legend(handles=[
        Line2D([], [], marker="o", color=RED, ls="none", ms=5, label="rDock"),
        Line2D([], [], marker="s", color=BLUE, ls="none", ms=5, label="Vina family"),
        Line2D([], [], color=META, lw=1.0, ls=(0, (3, 2)),
               label="Phase 2 threshold"),
        Line2D([], [], color="#d8d8d8", lw=5, label="null, 95%"),
        Line2D([], [], marker="v", color=ORANGE, ls="none", ms=5,
               label="prefer smaller molecules"),
        Line2D([], [], marker="o", color=RED, ls="none", ms=5,
               markerfacecolor="none", markeredgewidth=1.1,
               label="same cell, 2nd seed"),
        Line2D([], [], marker="D", color=RED, ls="none", ms=5,
               markerfacecolor="none", markeredgewidth=1.1,
               label="same cell, 50 runs/ligand"),
    ], loc="upper left", fontsize=7, ncol=3, handlelength=1.2, columnspacing=0.8)
    ax2.set_ylim(0.25, 1.06)
    panel_letter(ax2, "c", dx=-0.14)

    # (c) the same cells as enrichment over their own base rate
    for k, prog, a, lo, hi, nlo, nhi, thr, lift, lthr, g in pts:
        x = xpos[k] + off[prog]
        c = RED if prog == "rDock" else BLUE
        ax3.plot([x], [lift], mk[prog], color=c, ms=5,
                 markeredgecolor="white", markeredgewidth=0.5, zorder=3)
        if prog == "rDock" and lthr == lthr:
            ax3.plot([xpos[k] - 0.36, xpos[k] + 0.36], [lthr, lthr], color=META,
                     lw=1.0, ls=(0, (3, 2)), zorder=2)
    for k, a, lift, marker in reps:
        if k in xpos and lift == lift:
            ax3.plot([xpos[k] + off["rDock"] - 0.15], [lift], marker, ms=5,
                     markerfacecolor="none", markeredgecolor=RED,
                     markeredgewidth=1.1, zorder=3)
    ax3.axhline(1.0, color=META, lw=0.7, ls=":")
    _lv = [v for _, _, _, _, _, _, _, _, lv, lt, _ in pts for v in (lv, lt) if v == v]
    if _lv:
        ax3.set_ylim(min(_lv) - 0.03, max(_lv) + 0.03)
    ax3.set_xticks(range(len(keys)))
    ax3.set_xticklabels([CELL_LABEL.get(k, k) + ("*" if k.endswith("1csl") else "")
                         for k in keys], fontsize=7)
    if any(k.endswith("1csl") for k in keys):
        ax3.set_xlabel("* non-quadruplex decoy receptor", fontsize=7, color=META)
    ax3.set_ylabel("enrichment, AUPRC ÷ base rate\n(dotted line, 1.0 = no enrichment)")
    _lifts = [lv for _, _, _, _, _, _, _, _, lv, _, _ in pts if lv == lv]
    ax3.set_title("Enrichment spans %.2fx to %.2fx" % (min(_lifts), max(_lifts))
                  if _lifts else "Enrichment over the base rate")
    panel_letter(ax3, "d", dx=-0.13)

    # (d) what each score agrees with
    labs, rr, rh, vh = [], [], [], []
    for r in agree:
        k = cell_key(r["rdock_job"])
        if k.endswith("1csl") or is_repeat(r["rdock_job"]):
            continue
        labs.append(CELL_LABEL.get(k, k))
        rr.append(f(r, "rho_rdock_vs_vina"))
        rh.append(f(r, "rho_rdock_vs_heavy_atoms"))
        vh.append(f(r, "rho_vina_vs_heavy_atoms"))
    idx = range(len(labs))
    w = 0.26
    ax4.bar([i - w for i in idx], rr, w, color=PURPLE, label="rDock vs Vina")
    ax4.bar(list(idx), rh, w, color=RED, label="rDock vs heavy atoms")
    ax4.bar([i + w for i in idx], vh, w, color=BLUE, label="Vina vs heavy atoms")
    ax4.set_xticks(list(idx))
    ax4.set_xticklabels(labs, fontsize=7)
    ax4.axhline(0.0, color="#444", lw=0.8)
    for i, (a_, b_) in enumerate(zip(rr, vh)):
        if a_ != a_ or b_ != b_:          # no matched Vina cell on this receptor
            ax4.annotate("no Vina\ncell here", (i, 0.0), ha="center", va="bottom",
                         xytext=(0, 3), textcoords="offset points",
                         fontsize=7, color=META)
    ax4.set_ylabel("Spearman ρ between rankings")
    ax4.set_title("The two rankings disagree")
    ax4.legend(loc="upper left", fontsize=7, handlelength=1.2)
    lim = max([abs(v) for v in rr + rh + vh if v == v] + [0.5])
    ax4.set_ylim(-lim * 1.15, lim * 1.45)
    panel_letter(ax4, "b", dx=-0.31)

    for ax in (ax1, ax2, ax3, ax4):
        ax.margins(x=0.06)
    fig.tight_layout(h_pad=2.6, w_pad=2.8)
    p = os.path.join(PAN, "phase3_panel_rdock.png")
    fig.savefig(p)
    check_figure(fig, p, final_width_in=7.2, min_pt=7)
    plt.close(fig)
    return p


# ----------------------------------------------------------------- figure 2
def fig_pose():
    occ = [r for r in rows(os.path.join(TAB, "phase3_region_occupancy.csv"))
           if r["class"] == "all"]
    stab = rows(os.path.join(TAB, "phase3_pose_stability.csv"))
    if not occ:
        print("no occupancy table -- figure 2 skipped")
        return None
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.9, 3.3),
                                   gridspec_kw={"width_ratios": [1.5, 1.0]})

    keys = [cell_key(r["job_id"]) for r in occ]
    g4 = [i for i, k in enumerate(keys) if not k.endswith("1csl")]
    dec = [i for i, k in enumerate(keys) if k.endswith("1csl")]
    order = g4 + dec
    bottom = [0.0] * len(order)
    for reg in REGIONS:
        vals = [f(occ[i], reg, 0.0) for i in order]
        if sum(vals) == 0:
            continue
        ax1.bar(range(len(order)), vals, bottom=bottom, width=0.7,
                color=REGION_COLOR[reg], label=REGION_LABEL[reg],
                edgecolor="white", linewidth=0.4)
        for j, v in enumerate(vals):
            if v >= 0.30:
                ax1.annotate("%.0f%%" % (100 * v), (j, bottom[j] + v / 2),
                             ha="center", va="center", fontsize=7,
                             color="white" if reg != "non_quadruplex" else "#444")
        bottom = [b + v for b, v in zip(bottom, vals)]
    ax1.set_xticks(range(len(order)))
    ax1.set_xticklabels([CELL_LABEL.get(keys[i], keys[i]) for i in order],
                        fontsize=7)
    ax1.set_ylabel("share of ligands' top poses")
    ax1.set_ylim(0, 1.04)
    ax1.set_title("Where the top pose lands, per receptor")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), fontsize=7,
               ncol=3, handlelength=1.2)
    panel_letter(ax1, "a", dy=1.06)

    labs, obs, nul = [], [], []
    for r in stab:
        if "n_shared" not in r or not r.get("agreement"):
            continue
        labs.append("%s vs\n%s" % (r.get("receptor_a", "?"),
                                   r.get("receptor_b", "?")))
        obs.append(f(r, "agreement"))
        nul.append(f(r, "null_median"))
    if labs:
        idx = range(len(labs))
        ax2.bar([i - 0.18 for i in idx], obs, 0.34, color=BLUE,
                label="observed")
        ax2.bar([i + 0.18 for i in idx], nul, 0.34, color=GREY,
                label="ligand labels shuffled")
        ax2.set_xticks(list(idx))
        ax2.set_xticklabels(labs, fontsize=7)
        ax2.set_ylim(0, 1.0)
    ax2.set_ylabel("top poses tagged to the same region")
    ax2.set_title("Agreement between two receptors")
    ax2.legend(loc="upper right", fontsize=7, handlelength=1.2)
    panel_letter(ax2, "b", dx=-0.30, dy=1.06)

    fig.tight_layout(w_pad=3.0)
    p = os.path.join(PAN, "phase3_panel_pose.png")
    fig.savefig(p)
    check_figure(fig, p, final_width_in=7.2, min_pt=7)
    plt.close(fig)
    return p


# ----------------------------------------------------------------- figure 3
def fig_phase4b():
    occ = rows(os.path.join(TAB, "phase3_region_occupancy.csv"))
    occ = [r for r in occ if r["class"] in ("hit", "non-hit")
           and r["receptor"] != "1CSL"]
    if not occ:
        print("no occupancy table -- figure 3 skipped")
        return None
    cells = []
    for r in occ:
        k = cell_key(r["job_id"])
        if k not in cells:
            cells.append(k)
    fig, ax = plt.subplots(figsize=(7.2, 3.0))
    regs = [g for g in REGIONS
            if any(f(r, g, 0.0) > 0.02 for r in occ)]
    width = 0.8 / (len(cells) * 2)
    for ci, k in enumerate(cells):
        for hi, cls in enumerate(("hit", "non-hit")):
            r = next((x for x in occ if cell_key(x["job_id"]) == k
                      and x["class"] == cls), None)
            if r is None:
                continue
            xs = [i + (ci * 2 + hi) * width - 0.4 + width / 2
                  for i in range(len(regs))]
            ax.bar(xs, [f(r, g, 0.0) for g in regs], width,
                   color=[BLUE, RED, ORANGE][ci % 3],
                   alpha=1.0 if cls == "hit" else 0.45,
                   edgecolor="white", linewidth=0.3,
                   label="%s, %s (n=%s)" % (CELL_LABEL.get(k, k).replace("\n", " "),
                                            cls, r["n"]))
    for i, g in enumerate(regs):
        for ci, k in enumerate(cells):
            h = next((x for x in occ if cell_key(x["job_id"]) == k
                      and x["class"] == "hit"), None)
            n = next((x for x in occ if cell_key(x["job_id"]) == k
                      and x["class"] == "non-hit"), None)
            if h is None or n is None:
                continue
            d = 100 * (f(h, g, 0.0) - f(n, g, 0.0))
            if abs(d) >= 2.0:
                x = i + (ci * 2 + 0.5) * width - 0.4 + width / 2
                y = max(f(h, g, 0.0), f(n, g, 0.0))
                # one decimal, because rounding 10.4 to 10 would hide that the
                # largest gap EXCEEDS the 10-point bound E-C5 pre-registered
                ax.annotate("%+.1f pp" % d, (x, y), ha="center", va="bottom",
                            fontsize=7, color=META)
    ax.set_xticks(range(len(regs)))
    ax.set_xticklabels([REGION_LABEL[g] for g in regs], fontsize=7)
    ax.set_ylabel("share of that class's top poses")
    ax.set_ylim(0, 1.08)
    gaps = []
    for g in regs:
        for k in cells:
            h = next((x for x in occ if cell_key(x["job_id"]) == k
                      and x["class"] == "hit"), None)
            nn = next((x for x in occ if cell_key(x["job_id"]) == k
                       and x["class"] == "non-hit"), None)
            if h is not None and nn is not None:
                gaps.append(abs(f(h, g, 0.0) - f(nn, g, 0.0)))
    # Descriptive, not a bound: at 10.4 points the largest gap is just over the
    # 10 points E-C5 predicted, so a title saying "to within 10" would be false
    # of the very bar it sits above.
    ax.set_title("Hits and non-hits land in the same regions; largest gap "
                 "%.1f percentage points" % (100 * max(gaps) if gaps else 0))
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18), fontsize=7,
              ncol=3, handlelength=1.1)
    ax.annotate("Phase 4b hypothesis generator, not evidence",
                (0.985, 0.97), xycoords="axes fraction", ha="right", va="top",
                fontsize=7, color=META)
    fig.tight_layout()
    p = os.path.join(PAN, "phase3_panel_phase4b.png")
    fig.savefig(p)
    check_figure(fig, p, final_width_in=7.2, min_pt=7)
    plt.close(fig)
    return p


if __name__ == "__main__":
    apply_figure_style(sizes=(9, 8, 7))
    for fn in (fig_rdock, fig_pose, fig_phase4b):
        out = fn()
        if out:
            print("drew", out)
