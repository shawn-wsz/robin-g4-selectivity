#!/usr/bin/env python3
"""Plan v7 T1 - the screening panel.

One sentence: the tool enriches quadruplex binders among compounds like the ones it was
fitted on and not among compounds ROBIN screened only partially, and the two declared fold
cells disagree about which approved drugs look like quadruplex ligands.

  a  measured top-decile lift with its bootstrap interval, three cells, with the number of
     compounds to screen to find ten binders printed on each bar
  b  where the nine published quadruplex ligands fall in the approved-drug score
     distribution, under each of the two declared cells

    python3 -I t1_panel.py <tables_dir> <out_png>
"""
import json
import os
import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

TABLES, OUT_PNG = sys.argv[1], sys.argv[2]
os.makedirs(os.path.dirname(os.path.abspath(OUT_PNG)), exist_ok=True)

try:  # load Claude Science's figure helpers
    exec(open(os.environ["CS_PLUGINS"]
              + "/claude-science/skills/sci-core-figure-style/kernel.py", "rb").read())
except (KeyError, OSError):
    print("figure helpers not loaded")
    apply_figure_style = set_frame = panel_letter = goodness_arrow = check_figure = \
        render_check = panel_crops = lambda *a, **k: {}


def main():
    pub = pd.read_csv(os.path.join(TABLES, "t1_published_placement.csv"))
    xfer = json.load(open(os.path.join(TABLES, "t1_label_transfer.json")))
    rexc = json.load(open(os.path.join(TABLES, "t1_summary_robin_excluded.json")))
    held = rexc["measured_on_labelled_subset"]["restricted_rule"]["in_domain_only"]

    bars = [
        ("6 quadruplexes,\nfully screened",
         xfer["silent_label_on_complete_case"]),
        ("3 quadruplexes,\nfully screened",
         xfer["restricted_label_on_complete_case"]),
        ("3 quadruplexes,\npartly screened",
         held),
    ]

    # ---- the numbers this figure states, printed before it is drawn --------------------
    for lab, b in bars:
        print(f"{lab.replace(chr(10), ' ')}: n={b['n']} pos={b['n_pos']} "
              f"base={b['base_rate']:.5f} lift={b['lift']:.3f} "
              f"[{b['lift_lo']:.3f}, {b['lift_hi']:.3f}] "
              f"screen10={b['screen_to_find_10_ranked']:.0f} vs "
              f"{b['screen_to_find_10_random']:.0f} at random")
    print(f"published ligands in the top quartile: "
          f"primary {int((pub.pct_primary >= 75).sum())} of {len(pub)}, "
          f"silent {int((pub.pct_silent >= 75).sum())} of {len(pub)}")

    apply_figure_style(sizes=(9, 8, 7))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.78, 3.6), layout="constrained",
                                   gridspec_kw={"width_ratios": [1.0, 1.18]})

    # ---------------------------------------------------------------- panel a: lift ----
    FOCAL, MUTED = "#1F4E79", "#9AA7B1"
    y = np.arange(len(bars))[::-1]
    lifts = [b["lift"] for _, b in bars]
    lo = [b["lift"] - b["lift_lo"] for _, b in bars]
    hi = [b["lift_hi"] - b["lift"] for _, b in bars]
    # every bar is the same shipped F-RNA-vs-silent model, so every bar takes that
    # cell's colour; the dashed line and the intervals carry the message, not the hue
    ax1.barh(y, lifts, height=0.52, color=FOCAL, zorder=2)
    ax1.errorbar(lifts, y, xerr=[lo, hi], fmt="none", ecolor="#333333",
                 elinewidth=1.1, capsize=3, zorder=3)
    ax1.axvline(1.0, color="#B03A2E", lw=1.0, ls="--", zorder=1)
    ax1.text(1.10, y[0] + 0.42, "no enrichment", color="#B03A2E", fontsize=7,
             va="center", ha="left")
    for yy, (_, b) in zip(y, bars):
        s = b["screen_to_find_10_ranked"]
        ax1.text(b["lift_hi"] + 0.14, yy,
                 ("none in top decile" if not np.isfinite(s)
                  else f"screen {s:.0f} to find 10"),
                 fontsize=7, va="center", ha="left", color="#4A4A4A")
    ax1.set_yticks(y, [lab for lab, _ in bars], fontsize=7)
    ax1.set_xlabel("Top-decile lift over the base rate")
    ax1.set_xlim(0, 6.9)
    ax1.set_ylim(-0.6, len(bars) - 0.25)
    ax1.set_title("Enrichment holds only where ROBIN\nscreened the compound in full")
    set_frame(ax1, "open")
    panel_letter(ax1, "a", dx=-0.42, dy=1.03)

    # ------------------------------------------------- panel b: published ligands ------
    p = pub.sort_values("pct_silent").reset_index(drop=True)
    yy = np.arange(len(p))
    ax2.axvspan(75, 100, color="#E8EEF4", zorder=0)
    ax2.text(87.5, -0.62, "top quartile", fontsize=7, ha="center",
             va="center", color="#4A4A4A")
    for i in yy:
        ax2.plot([p.pct_primary[i], p.pct_silent[i]], [i, i], color="#C8CDD2",
                 lw=0.9, zorder=2)
    ax2.plot(p.pct_primary, yy, "o", ms=5, color=MUTED, zorder=3,
             label="F-RNA-primary, negatives bind another RNA")
    ax2.plot(p.pct_silent, yy, "D", ms=5, color=FOCAL, zorder=4,
             label="F-RNA-vs-silent, negatives bind nothing")
    lab = [n + ("" if ind else "  (refused)") for n, ind in zip(p.name, p.in_domain)]
    ax2.set_yticks(yy, lab, fontsize=7)
    ax2.set_xlim(-3, 103)
    ax2.set_ylim(-1.15, len(p) - 0.4)
    ax2.set_xlabel("Percentile of the 1,228 in-domain approved drugs")
    ax2.set_title("Published quadruplex ligands rank high in\none declared cell and low in the other")
    set_frame(ax2, "open")
    panel_letter(ax2, "b", dx=-0.30, dy=1.03)

    fig.legend(loc="outside lower center", ncols=2, fontsize=7, frameon=False)
    fig.savefig(OUT_PNG, dpi=400)
    check_figure(fig, OUT_PNG, final_width_in=7.2, min_pt=7)
    plt.close(fig)
    print("wrote", OUT_PNG)


if __name__ == "__main__":
    main()
