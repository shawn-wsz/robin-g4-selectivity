#!/usr/bin/env python3
"""Phase 5b — the three panels, one per experiment.

    python3 -I phase5b_panels.py <tables_dir> <panels_dir>

Reads only the CSV and JSON the three experiment scripts wrote; refits nothing.
Panel titles are descriptive, not conclusions: a per-target figure must not carry a
per-pair claim (the lesson of PR #4).
"""
import sys, os, re, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe

IN, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)

try:  # load Claude Science's figure helpers
    exec(open(os.environ["CS_PLUGINS"] + "/claude-science/skills/sci-core-figure-style/kernel.py", "rb").read())
except (KeyError, OSError):
    print("figure helpers not loaded")
    apply_figure_style = set_frame = panel_letter = goodness_arrow = check_figure = render_check = panel_crops = lambda *a, **k: {}

apply_figure_style(sizes=(9, 8, 7))
FOCAL = "#1F6FB4"      # the cross-backbone arm / the external pair / the applicability floor
COMP = "#9AA6B2"       # comparator grey-blue
ALARM = "#C0392B"
META = "#6B6B6B"
W = 7.2                # full page width


# ============================ panel 9a — 5b-1 ================================================
def panel_9a():
    df = pd.read_csv(os.path.join(IN, "phase5b_transfer_label.csv"))
    s = json.load(open(os.path.join(IN, "phase5b_transfer_label_summary.json")))
    df["oe_lo"] = df["null_ci95_hi"].rdiv(df["observed"])      # wide null -> low O/E
    df["oe_hi"] = df["null_ci95_lo"].rdiv(df["observed"])
    within = df[df["arm"] == "within_backbone_reference"].sort_values("oe")
    cross = df[df["arm"] == "cross_backbone"].sort_values("oe")
    pw = df[df["arm"] == "within_backbone_reference_pooled"].iloc[0]
    pc = df[df["arm"] == "cross_backbone_pooled"].iloc[0]

    fig, ax = plt.subplots(figsize=(W * 0.80, 3.8))
    ypos, labels, colors, fills, marks = [], [], [], [], []
    y = 0
    for _, r in cross.iterrows():
        ypos.append(y); labels.append(r["target"]); colors.append(FOCAL)
        fills.append(r["q_bh"] < 0.05); marks.append("o"); y += 1
    ypos.append(y); labels.append("pooled: any RNA G4"); colors.append(FOCAL)
    fills.append(pc["p_two_sided"] < 0.05); marks.append("D"); y += 1.8
    for _, r in within.iterrows():
        ypos.append(y); labels.append(r["target"]); colors.append(COMP)
        fills.append(r["q_bh"] < 0.05); marks.append("s"); y += 1
    ypos.append(y); labels.append("pooled: any other DNA G4"); colors.append(COMP)
    fills.append(pw["p_two_sided"] < 0.05); marks.append("D")

    rows = pd.concat([cross, pd.DataFrame([pc]), within, pd.DataFrame([pw])])
    ax.axvline(1.0, color=META, lw=0.8, ls=":", zorder=1)
    ax.axvline(0.80, color=ALARM, lw=0.9, ls="--", zorder=1)
    for yy, (_, r), c, fl, mk in zip(ypos, rows.iterrows(), colors, fills, marks):
        ax.plot([r["oe_lo"], r["oe_hi"]], [yy, yy], color=c, lw=1.1, solid_capstyle="round",
                zorder=2)
        ax.plot(r["oe"], yy, mk, ms=5.5, color=c, mfc=c if fl else "white", mew=1.1, zorder=3)
    ax.set_yticks(ypos); ax.set_yticklabels(labels); ax.invert_yaxis()
    ax.set_xlabel("overlap with the KRAS promoter hit set, observed / null mean")
    ax.set_title("KRAS promoter binders: where they land,\nagainst a both-margins-preserving null")
    ax.margins(y=0.06)
    ax.set_xlim(0.25, max(2.6, float(rows["oe_hi"].max()) * 1.05))
    fig.text(0.015, 0.018,
             f'Dashed line: Phase 1\'s aggregate dual-backbone O/E, 0.80. Filled marker:\n'
             f'q < 0.05 (pooled rows, p). RNA = cross-backbone,\n'
             f'other DNA = within-backbone reference. n = {s["n_compounds"]:,} compounds,\n'
             f'{s["kras_hits"]} KRAS hits, {s["null"]["draws"]:,} curveball draws.',
             fontsize=7, color=META, ha="left", va="bottom", linespacing=1.35)
    fig.subplots_adjust(left=0.27, bottom=0.30, top=0.88, right=0.985)
    p = os.path.join(OUT, "panel9a_cross_backbone_transfer.png")
    fig.savefig(p)
    print(check_figure(fig, p, final_width_in=W * 0.80, min_pt=7))
    plt.close(fig)


# ============================ panel 9b — 5b-2 ================================================
def panel_9b():
    df = pd.read_csv(os.path.join(IN, "phase5b_control_audit.csv"))
    s = json.load(open(os.path.join(IN, "phase5b_control_audit_summary.json")))
    wt = df[df["name"] == "KRAS_5UTR_41mer_WT"].iloc[0]
    mu = df[df["name"] == "KRAS_5UTR_41mer_G4mut"].iloc[0]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(W * 0.93, 2.9),
                                   gridspec_kw=dict(width_ratios=[1.35, 1.0]))

    # (a) where the guanines are, along both 41-mers
    for row, (seq, lab, col) in enumerate([
            (wt["sequence"], f'wild type\n{wt["n_G"]} G', FOCAL),
            (mu["sequence"], f'G4-disrupted\n{mu["n_G"]} G', COMP)]):
        y = 1 - row
        for m in re.finditer("G+", seq):
            n = len(m.group())
            ax1.add_patch(plt.Rectangle((m.start(), y - 0.28), n, 0.56,
                                        facecolor=col, edgecolor="none",
                                        hatch=None if row == 0 else "///", lw=0))
        ax1.add_patch(plt.Rectangle((0, y - 0.28), len(seq), 0.56, facecolor="none",
                                    edgecolor=META, lw=0.6))
    ax1.set_xlim(-0.5, 41.5); ax1.set_ylim(-0.75, 1.75)
    ax1.set_yticks([1, 0]); ax1.set_yticklabels([f'wild type\n{wt["n_G"]} G',
                                                f'G4-disrupted\n{mu["n_G"]} G'])
    ax1.set_xlabel("position in the published 41-mer (nt)")
    ax1.set_title("Guanine runs in the published control pair")
    ax1.text(20.5, 1.52, f'longest run {wt["max_G_run"]} nt, {wt["n_tracts_G2"]} runs of 2+',
             fontsize=7, color=META, ha="center", va="bottom")
    ax1.text(20.5, -0.72, f'longest run {mu["max_G_run"]} nt, {mu["n_tracts_G2"]} runs of 2+',
             fontsize=7, color=META, ha="center", va="bottom")
    ax1.set_yticks([1, 0])
    for sp in ("top", "right", "left"):
        ax1.spines[sp].set_visible(False)
    ax1.tick_params(axis="y", length=0)

    # (b) G4Hunter: the external pair against ROBIN's own constructs
    g4 = df[df["group"] == "ROBIN_G4"]
    ng4 = df[df["group"] == "ROBIN_non_G4"]
    rng = np.random.default_rng(0)
    for xs, vals, c, mk, lab in [
            (0, ng4["g4hunter"].to_numpy(), "#C9D1D9", "o", f"ROBIN non-G4 (n={len(ng4)})"),
            (1, g4["g4hunter"].to_numpy(), COMP, "s", f"ROBIN G-quadruplex (n={len(g4)})")]:
        ax2.plot(xs + rng.uniform(-0.11, 0.11, vals.size), vals, mk, ms=4, color=c,
                 mfc=c, alpha=0.85, lw=0, label=lab)
        ax2.plot([xs - 0.22, xs + 0.22], [np.median(vals)] * 2, color=META, lw=1.6)
    ax2.plot([2, 2], [wt["g4hunter"], mu["g4hunter"]], color=FOCAL, lw=0.9, zorder=2)
    ax2.plot(2, wt["g4hunter"], "^", ms=7, color=FOCAL, mfc=FOCAL, zorder=3,
             label="external KRAS 41-mer, wild type")
    ax2.plot(2, mu["g4hunter"], "v", ms=7, color=FOCAL, mfc="white", mew=1.3, zorder=3,
             label="external KRAS 41-mer, G4-disrupted")
    ax2.axhline(1.2, color=ALARM, lw=0.9, ls="--")
    ax2.text(2.42, 1.23, "G4Hunter 1.2", color=ALARM, fontsize=7, ha="right", va="bottom")
    ax2.set_xticks([0, 1, 2])
    ax2.set_xticklabels(["ROBIN\nnon-G4", "ROBIN\nG-quadruplex", "external\nKRAS pair"])
    ax2.set_ylabel("G4Hunter score")
    ax2.set_title("The external pair on the project's own scale")
    ax2.set_xlim(-0.5, 2.6); ax2.margins(y=0.08)

    panel_letter(ax1, "a"); panel_letter(ax2, "b", dx=-0.22)
    fig.subplots_adjust(left=0.13, right=0.985, bottom=0.26, top=0.84, wspace=0.42)
    p = os.path.join(OUT, "panel9b_mutant_control_audit.png")
    fig.savefig(p)
    print(check_figure(fig, p, final_width_in=W, min_pt=7))
    plt.close(fig)


# ============================ panel 9c — 5b-3 ================================================
def panel_9c():
    df = pd.read_csv(os.path.join(IN, "phase5b_ligand_domain.csv"))
    s = json.load(open(os.path.join(IN, "phase5b_ligand_domain_summary.json")))
    nn = pd.read_csv(os.path.join(IN, "phase5b_library_nn_tanimoto.csv")
                 )["nn_tanimoto"].to_numpy()
    FLOOR = s["applicability_floor"]

    res = df[df["status"] == "resolved"].sort_values("max_tanimoto", ascending=False)
    unres = df[df["status"] != "resolved"]
    fig, ax = plt.subplots(figsize=(W * 0.98, 3.6))

    # the library's own nearest-neighbour similarity, as the scale these numbers sit in
    lo, hi = np.percentile(nn, 5), np.percentile(nn, 95)
    ax.axvspan(lo, hi, color="#EDF1F5", zorder=0)
    ax.axvline(float(np.median(nn)), color=COMP, lw=1.0, zorder=1)
    ax.axvline(FLOOR, color=ALARM, lw=1.0, ls="--", zorder=1)

    y = 0; ypos = []; labels = []
    for _, r in res.iterrows():
        inlib = r["in_library"] == 1
        c = FOCAL if r["in_domain"] == 1 else COMP
        ax.plot([0, r["max_tanimoto"]], [y, y], color=c, lw=0.9, zorder=2)
        ax.plot(r["max_tanimoto"], y, "o", ms=6, color=c, mfc=c if inlib else "white",
                mew=1.2, zorder=3)
        txt = f'{r["max_tanimoto"]:.3f}'
        if inlib:
            txt += f'  in library, {int(r["n_g4_hits"])} of {int(r["n_g4_screened"])} G4 hits'
        # A ligand sitting just under the floor puts its label across the floor line
        # (pyridostatin 0.364 and PhenDC3 0.352 do). A white halo keeps the digits legible
        # without moving the label away from its own marker, whatever the values turn out to be.
        ax.annotate(txt, (r["max_tanimoto"], y), textcoords="offset points", xytext=(7, 0),
                    va="center", fontsize=7, color=FOCAL if inlib else META, zorder=4,
                    path_effects=[pe.withStroke(linewidth=2.2, foreground="white")])
        ypos.append(y); labels.append(r["ligand"]); y += 1
    for _, r in unres.iterrows():
        ax.plot(0.02, y, "x", ms=5, color=META, zorder=3)
        ax.annotate("n.d.", (0.02, y), textcoords="offset points", xytext=(7, 0),
                    va="center", fontsize=7, color=META)
        ypos.append(y); labels.append(r["ligand"]); y += 1

    ax.set_yticks(ypos); ax.set_yticklabels(labels); ax.invert_yaxis()
    ax.set_xlabel("highest ECFP4 Tanimoto to any ROBIN library compound")
    ax.set_title("Published G-quadruplex ligands against this project's applicability floor")
    # Put the floor on the library's own scale, so the figure answers "why 0.4, and is it
    # strict?" without anyone having to ask. Computed, never hard-coded.
    pct_floor = float((nn < FLOOR).mean() * 100)
    ax.text(FLOOR + 0.015, -0.95,
            f"applicability floor {FLOOR:g} = the library's own {pct_floor:.1f}th percentile",
            color=ALARM, fontsize=7, ha="left", va="bottom")
    ax.set_ylim(len(ypos) - 0.4, -1.35)
    ax.set_xlim(0, 1.95)
    fig.text(0.015, 0.015,
             f'Shaded band and line: the library\'s own 5th-95th percentile and median '
             f'nearest-neighbour similarity ({s["library_nn_tanimoto"]["p05"]:.2f}-'
             f'{s["library_nn_tanimoto"]["p95"]:.2f}, median '
             f'{s["library_nn_tanimoto"]["median"]:.2f}; n={s["library_nn_tanimoto"]["n_sampled"]:,} '
             f'sampled of {s["library_n"]:,}), so only {pct_floor:.1f}% of the library\'s own '
             f'compounds would fail the floor against their\nnearest neighbour: the gate is '
             f'permissive, not strict. Filled circle: the compound is itself in the library, '
             f'so its Tanimoto is 1.000 and its own\nROBIN hit calls are shown. '
             f'n.d.: no public structure resolved.',
             fontsize=7, color=META, ha="left", va="bottom", wrap=True)
    fig.subplots_adjust(left=0.17, right=0.985, bottom=0.30, top=0.88)
    p = os.path.join(OUT, "panel9c_published_ligand_domain.png")
    fig.savefig(p)
    print(check_figure(fig, p, final_width_in=W, min_pt=7))
    plt.close(fig)


for name, fn in [("9a", panel_9a), ("9b", panel_9b), ("9c", panel_9c)]:
    try:
        fn(); print(f"[ok] panel {name}")
    except FileNotFoundError as e:
        print(f"[skip] panel {name}: {e}")
