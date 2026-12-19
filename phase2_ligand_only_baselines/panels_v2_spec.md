# Phase 2 panels, version 2 — specification

Written 2026-12-16. Reason: AUROC is insensitive to class imbalance, and Task F runs at a
positive-class base rate of **0.0396** (759 binders in 19,190 compounds), so 0.672 AUROC
flatters a ranker that is far weaker than it sounds. This file says what to plot instead, what
has to be re-run, and — just as important — **what does not need redoing**.

Nothing here changes a pre-registered threshold. The Phase 2 prereg fixed median pairwise AUROC
≥ 0.60 as the test for within-fold discrimination; that test was run, it failed, and it stays
reported as AUROC. Version 2 adds the metric that should have led, it does not replace the
registered one.

---

## 1. What has to be re-run

**One model fit is genuinely missing, and it is the primary one.** Amendment 1 re-specified the
fold task over the **6 RNA quadruplexes against the 21 non-G4 RNA targets** — backbone-matched —
and made that the primary fold axis; Amendment 2 confirmed it as the headline axis. No such cell
is in `tables/phase2_cells.csv`: its only fold unit is `any_G4`, the 14-target backbone-mixed
task. So the primary fold number **does not exist yet**, and `2.78×` is the secondary task's
number. Until the backbone-matched task is fitted on the same splits and seeds:

- Panel 4 carries `2.78×` labelled **"14 targets, backbone-mixed (secondary)"**, with a stated
  gap where the primary number will go. It is not captioned as the primary fold result.
- The same label travels with the number in the session context, the frame plan and any talk.
- Fitting it is one run of `scripts/phase2_baselines.py` with the unit restricted to the 6 RNA
  quadruplexes and the negative pool to the 21 non-G4 RNA targets — cheap, and it should be done
  before the panels are final rather than after.

Everything below is about what the **existing** cells already support.

### Apart from that: almost nothing

`tables/phase2_cells.csv` already carries, for **every** cell of every task
(F, F_random, W-pair ×91, W-target ×14, W-target-mono ×14) × representation (ecfp, desc, geom3d)
× label condition (real, permuted):

`n`, `n_pos`, `base_rate`, `auroc` + per-seed min/max, **`auprc` + per-seed min/max**,
**`auprc_lift`** (= AUPRC ÷ base rate), `ef10`, `screen_for_10`, `n_seeds`.

So **panels 4, 5 and 6 are re-plotted from the committed tables with no model refitted.** Only
the aggregation script changes: `scripts/phase2_aggregate_panels.py`.

Two exceptions:

1. **The GNN leg** is in `tables/phase2_gnn_cells_W-target_W-pair_F.csv`. Check it carries
   `auprc` and `base_rate` before plotting it. If it does not, recompute from
   `tables/phase2_gnn_seedrows.csv` if the per-seed scores are there; if they are not, drop the
   GNN series from the AUPRC panels and say on the panel that it is absent, rather than leaving
   a gap for a reader to misread.
2. **Precision–recall curves need per-compound scores, which Phase 2 did not save.** This is the
   one thing worth a re-run, and only the cheap legs (ECFP4 and descriptors, not the GNN). Add a
   flag to `scripts/phase2_baselines.py` that writes, for real-label cells only:
   `compound_id, task, unit, representation, seed, fold, y_true, score`. That one file unlocks
   the PR curve, calibration, a top-k table and compounds-to-screen at any chosen recall, and it
   is the artefact Phase 7's benchmark should deposit anyway.

## 2. What does *not* need redoing

- **Panels 1, 2 and 3 are not ranking panels.** Panel 1 is observed/expected overlap, panel 2 is
  hits per compound, panel 3 is the two-axis selectivity map. None reports AUROC, so the
  imbalance argument does not reach them. Do not regenerate them for this reason.
- Panel 1's one real defect — the hard-coded DNA/RNA block boundary that mislabelled AKTIP in the
  MYCN-excluded table — was fixed on 2026-12-16; the figure itself was already correct. The
  standing requirement is unchanged: the marginal-independence panel (O/E 32.6) and the
  curveball panel (0.93) always appear side by side, never apart.
- Panel 3 needs one caption line, not a redraw: every axis is computed over screened targets
  only, and no known quadruplex ligand in the library clears the 0.4 Tanimoto gate.

## 3. The metric rules for version 2

**AUPRC is not comparable across units with different base rates.** W-pair base rates run from
0.124 to 0.787 across the 91 pairs. An AUPRC of 0.45 is excellent at a base rate of 0.12 and
below chance at 0.79. So:

1. **Plot AUPRC ÷ base rate ("lift") whenever units are compared on one axis**, with a reference
   line at 1.0 labelled in words on the panel: *1.0 = the unit's own base rate*.
2. **Plot raw AUPRC only within a single unit**, and then draw that unit's base rate as a
   horizontal line on the same axis and print its value.
3. **Print n, n_pos and base rate for every unit**, on the panel or in a strip beneath it. A
   reader cannot interpret either metric without them.
4. **Keep AUROC as a second series or second sub-panel, do not drop it.** Its permuted null sits
   at 0.5 whatever the base rate, which is exactly why it is still worth showing beside a lift.
5. **Error bars are the min–max across the 10 seeds**, as stored. Not a standard error: the
   seed-to-seed spread is the quantity the project's standing rule cares about.
6. **The permuted-label cells go on the same axes**, hatched or as a shaded band — never in a
   separate figure. On a lift axis the permuted series sits at about 1.0 and that is the picture
   the whole argument rests on.

## 4. Panel by panel

### Panel 4 — task × representation (`panel4_task_vs_representation_v2.png`)
Two sub-panels sharing the x axis: **(a) AUROC**, **(b) AUPRC ÷ base rate**. Grouped bars by
representation, real solid and permuted hatched. Base rate printed under each task label. Task F
and F_random adjacent, so the scaffold-split cost is visible on both metrics.

Values already in the tables for ECFP4, real labels, scaffold split:

| Task | base rate | AUROC | AUPRC | AUPRC ÷ base | EF10 |
|---|---|---|---|---|---|
| F (binds any G4 — 14 targets, **backbone-mixed, secondary**) | 0.0396 | 0.672 | **0.110** | **2.78** | 3.13 |
| F (6 RNA G4s vs 21 non-G4 RNA — **primary**) | — | — | — | — | — |
| F, permuted | 0.0396 | 0.501 | 0.040 | 1.01 | 1.00 |
| F, random split | 0.0396 | 0.692 | 0.130 | 3.28 | 3.37 |
| W-pair, median of 91 | 0.393 | 0.522 | 0.427 | **1.08** | — |
| W-pair, permuted median | 0.393 | 0.486 | 0.390 | 1.01 | — |
| W-target, median of 14 | 0.117 | 0.533 | 0.149 | **1.16** | — |
| W-target, permuted median | 0.117 | 0.490 | 0.127 | 1.03 | — |

All `[VERIFIED]`, read from `tables/phase2_cells.csv`. The empty row is the backbone-matched
primary fold task of Amendment 1, which has no cell in that file and has not been fitted. Draw it
as an explicit gap, labelled "not yet run", rather than leaving it out.

### Panel 5 — per-pair (`panel5_pair_auroc_v2.png`, rename to `panel5_pair_discrimination_v2.png`)
91 pairs sorted by AUPRC lift, bar or dot per pair, coloured by stratum. Reference line at 1.0.
The permuted distribution as a shaded band behind the real series. Inset with stratum medians:

| Stratum | pairs | AUROC median | AUPRC ÷ base median |
|---|---|---|---|
| RNA–RNA | 15 | 0.567 | 1.088 |
| DNA–RNA | 48 | 0.547 | 1.169 |
| DNA–DNA | 28 | 0.461 | 0.976 |

Caption must carry the count that stops the panel being over-read: **62 of 91 pairs sit above
lift 1.0, but the permuted series has median lift 1.012**, so "above 1.0" is not evidence. The
comparison is against the permuted band, not against 1.0.

### Panel 6 — per-target (`panel6_target_auroc_v2.png`)
All 14 powered targets, RNA block then DNA block, keeping the 2026-12-16 revision's decision to
show every quadruplex. Two series per target: all binders, and monogamous binders only. Plot
AUPRC lift, with AUROC as a second sub-panel.

**TERRA has no monogamous cell** — the `W-target-mono` row for TERRA is empty in
`phase2_cells.csv`. Draw it as an explicit gap with the reason, and never take a median across
that column without stating that it is over 13 targets, not 14. A pandas median skips it
silently, which is how a reader gets a number that is not what the axis says it is.

### Panel 7 — new, Task F precision–recall (`panel7_fold_task_pr_v2.png`)
Needs the scores from §1. Out-of-fold PR curve for Task F, ECFP4, real and permuted, with the
base rate as a horizontal line at 0.0396 and the top-decile point marked. Annotate in plain
words: *the top 10 % of the ranked library is about 12 % binders, against 4 % at random.* That
figure is `ef10` × base rate = 3.129 × 0.0396 = **0.124**, the precision at the top decile — it
is **not** the AUPRC, which is 0.110 and is the area under the whole curve. The two are close
here and must not be swapped. This is the single most honest picture of what the fold model does
and it belongs on the board wherever the fold claim appears.

## 5. What changes in the conclusions, honestly

**It changes the fold story's presentation and not the within-fold conclusion.**

- Task F's 0.672 AUROC becomes **AUPRC 0.110 at a base rate of 0.0396 — 2.78× the base rate**,
  **for the 14-target backbone-mixed task** (§1). The model is a weak enrichment tool, not a
  classifier, and the AUPRC says so where the AUROC does not. Every statement of the fold result
  should lead with the lift, the base rate **and which fold task it is**.
- The within-fold tasks are **not** heavily imbalanced: W-pair median base rate 0.393, W-target
  0.117. AUROC was not misleading there. Across the 91 pairs, Spearman between AUROC and AUPRC
  lift is **+0.891** (p = 2.5 × 10⁻³²); across the 14 targets, **+0.758** (p = 0.0017). Switching
  metric reorders almost nothing and rescues nothing. `[VERIFIED]`
- So the honest sentence is: *the imbalance correction makes the fold result smaller and the
  within-fold result exactly as weak as it already looked.*

## 6. Rules carried forward

Add to the project's standing rules: **a ranking number is reported as AUPRC with its base rate,
or as a lift over that base rate, with AUROC beside it — never AUROC alone, and never AUPRC
without the base rate it is measured against.**
