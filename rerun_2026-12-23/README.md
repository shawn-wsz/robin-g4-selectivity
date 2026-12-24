# Plan v5 overnight run — 2026-12-23

One night, one machine (Ryzen 7 9800X3D, 16 threads, 60 GB, RTX 5080), run unattended against
[`../rerun_plan_2026-12-22/plan_v5.md`](../rerun_plan_2026-12-22/plan_v5.md). Every item's
pre-registration is dated and committed before the numbers it governs existed, with **one disclosed
exception** (§1, see below). Every number carries a provenance tag. What failed is reported as
plainly as what worked.

## The seven results, shortest form

| item | result | where |
|---|---|---|
| **§0 ΔZ refit** | **ΔZ does not open; the binary stands.** The declared failure branch, with the mechanism identified. | [`results_s0_deltaZ.md`](results_s0_deltaZ.md) |
| **§1 spine** | **17 size-normalised shape terms beat 207 descriptors** where size is matched out, and the explainable model beats the black box. | [`results_s1_spine.md`](results_s1_spine.md) |
| **§2 xTB bet** | **Lost on its own terms.** Electronic structure beats geometry and adds nothing to 2D descriptors. | [`results_s2_xtb.md`](results_s2_xtb.md) |
| **Decoy benchmark** | **Scoring cannot tell a quadruplex receptor from another structured RNA** — and 39 of 44 cells are at chance. | [`results_decoy_benchmark.md`](results_decoy_benchmark.md) |
| **Item E** | **The licence claim survives 50 partitions** at +0.0133; the model choice is the larger effect; and **tuning pays only on the 19k × 2048 cell, by +0.0315**. | [`results_e_replication.md`](results_e_replication.md) |
| **Item F** | **Generation would add exactly one target.** Gates fixed, scorer verified, sequences listed. | [`prereg_f_structure_generation.md`](prereg_f_structure_generation.md) |
| **Item G** | **GerNA-Bind is trained on ROBIN**, so it cannot check this project. | [`results_g_external_predictors.md`](results_g_external_predictors.md) |

Two follow-ups requested by shawnwang on 2026-12-23, after the run:

| follow-up | result | where |
|---|---|---|
| **Error bars** | **The published bar measured a library setting** — turn off early stopping and it is exactly 0.0000. Convention fixed, poster figure drawn. | [`results_error_bars.md`](results_error_bars.md) |
| **State of the art** | **The leading co-folding model scores 0.530 on ROBIN zero-shot; we reach 0.6969 with the feature set chosen inside the CV loop, and 0.7062 on the 19k cell with a pre-specified block.** The 2026 review also ran our decoy benchmark independently and agrees. | [`results_sota_comparison.md`](results_sota_comparison.md) |

## What changed about how this project should be read

**1. ΔZ is a better label and a worse training target, and ROBIN's threshold denoises rather than
merely coarsens.** Scored directly as a ranker, `dz_fold` reaches AUROC 0.9004 on the primary cell.
Trained on, it loses 0.0940. The mechanism is that `max` is an extreme-value statistic: among
label-negative compounds the sd of the max-difference is **1.682** against **0.352** for the
mean-difference, and the mean-difference version loses only 0.0182. §0 also found that **607 of 2,621
`Z_final ≥ 3` measurements (23.2 %) are single-replicate artefacts at `CV > 130`**, which is the floor
every other item in this run then ran into.

**2. The ceiling is the label, not the method.** Two independent descriptor classes failed the same
way. Phase 4's 45 extensive terms failed because heavy-atom count reproduced them. §2's 14
mostly-intensive GFN2 terms failed *despite* not being heavy-atom count — the size control showed the
block is genuinely electronic and the descriptors already knew what it knew. A redundancy result at
~0.69 AUROC is what a well-specified feature set hitting a noisy label looks like.

**3. Structure-based scoring is at chance here, and that is a measurement, not a gap.** **39 of 44**
docking cells have a bootstrap CI containing 0.5. One real quadruplex receptor out of ten clears
chance; a non-quadruplex RNA manages it too; three real receptors *anti*-rank ROBIN's hits. The decoy
win rate is 0.560 (0.371–0.733) on the pre-registered 25 comparisons, and **0 of 45 comparisons have
a gap exceeding their own cells' CI widths** — so the win rate sits at chance because almost nothing
is informative, not because real and decoy receptors are equally informative. The receptor is not
being ignored either: swapping one in changes the ranking substantially (ρ ≈ 0.29) and none of that
change tracks binding.

**4. The interpretable model is the accurate one on its own feature block, on both cells.** Paired on identical partitions and
identical rows, the EBM on 207 descriptors beats HistGradientBoosting on the same block by
**+0.0386** on the 438-row primary cell and **+0.0408** on the 19,032-row variant, **10 of 10
partitions each** — and on the primary cell 17 shape terms in an additive model beat 2048 fingerprint
bits in a boosting machine by **+0.0509**. §1's licence claim (fingerprints over descriptors) is true
within a model class, confirmed at +0.0133 over 50 partitions, and **smaller than the cost of using
the wrong model class to measure it**. The one term the model leans on that is readable as chemistry
is planarity: `pbf` is rank 5 of 224 and its curve falls monotonically, scoring flat molecules up and
switching sign at 0.76 Å of out-of-plane deviation. **E2 qualifies this**: against a *tuned*
opponent the EBM still wins every same-block comparison on both cells, and on the primary cell it
beats a tuned fingerprint machine too — but on the 19k cell a tuned fingerprint machine edges it by
**0.006**. That is the price of 224 readable curves there, and zero on the cell that matters.

**5. Structure generation is worth one target, so Gate 3 is the only gate that matters.** The
published loop-length rules call 7 of 15 ROBIN constructs **NOT BUILDABLE** as intramolecular
quadruplexes from G3 tracts and 4 **UNASSIGNED**; of the 4 assignable, 3 already have deposited
receptors. Only AKTIP is new. The question is no longer coverage but whether swapping a model in for
an experimental receptor moves a docking score.

## Reproduction checks, run before anything was trusted

| check | result |
|---|---|
| Phase 2 featurisation rebuild | **exact** — 19,190 complete-case, 19,187 with 3D, 9,693 scaffolds, 759 binders, 207 descriptors, all 14 per-target hit counts |
| Phase 3 cavity probe, 7 committed receptors | **exact**, cavity volumes included |
| Phase 3 committed decoy table, 5 rows | **exact to 4 dp on both sides of every comparison** |
| Benchmark ligand sets, 7 targets | **exact** hit counts against Phase 2 |
| `phase2_fold_primary.py`, `F-RNA-vs-silent` | reproduces within 0.004 |
| `phase2_fold_primary.py`, `F-RNA-primary`/`desc` | **FAILED** — 0.6173 against committed 0.6653, non-overlapping |

**That failure turned into Amendment 1 and is the most useful thing the night produced.** Diagnosed in
stages: everything upstream reproduces exactly; the fit is deterministic with `early_stopping=False`
(seed spread 0.0000); **the cause is the fold partition** — 190 of the cell's 246 scaffold groups are
singletons, so `GroupKFold`'s assignment turns on group-size ties. Across 50 random scaffold
partitions the same deterministic fit spans **0.0728 for `desc`**, and both the committed and the
local value sit inside that range. **Plan v5 §1's licence claim survives on better evidence; its
stated error bar — the seed range — is wrong, and the partition range replaces it everywhere in this
run.**

## Pre-registration status, honestly

| item | pre-registered before its numbers existed? |
|---|---|
| §0 ΔZ refit | **yes** — [`prereg_s0_deltaZ.md`](prereg_s0_deltaZ.md) + Amendment 1 |
| §2 xTB bet | **yes** — [`prereg_s2_xtb.md`](prereg_s2_xtb.md) |
| Decoy benchmark | **yes** — [`prereg_decoy_benchmark.md`](prereg_decoy_benchmark.md) + Amendments 1–3 |
| Item E | **yes** — [`prereg_e_replication.md`](prereg_e_replication.md) |
| Item F | **yes** — [`prereg_f_structure_generation.md`](prereg_f_structure_generation.md) + Amendments 1–2 |
| **§1 spine, 110 block cells** | **NO.** `s1_spine.py` was written and launched without one. Disclosed at the top of [`prereg_s1_spine.md`](prereg_s1_spine.md); those cells are reported as exploratory with a code-fixed analysis path. |
| §1 receptor one-hot + retention reading | **yes** — registered in that same file before they ran |

## Scope — what this run was and was not asked to do

In scope and done: plan v5 **§0** (ΔZ refit), **§1** (the spine), **§2** (the xTB bet and the decoy
benchmark), **item E** (replication and nested CV), **item F** (generated structures, preparation
only — no web service was used), **item G** (external predictors, time-boxed and last).

Not in scope, not started: **§4, the G4LDB arm.** `RUN_CORRECTIONS.md` §2 records why it is harder
than it looks — every target in G4LDB is a quadruplex, so it supplies **no non-quadruplex negative
class** and cannot test the fold label as this project defines it. What it can test is enrichment of
known binders among ranked compounds, a weaker and different claim. That distinction is recorded, not
acted on.

`RUN_CORRECTIONS.md` §1 was applied throughout: the reported quantity is the win rate, no individual
gap is described as a defeat, and **0 of 40 comparisons have a gap exceeding their own cells' CI
widths** — the correction's point, now measured across the whole benchmark rather than the five rows
it was written about.

## Plan v5 §7, the validity cuts — not started, as instructed

No MD as an energetics arm. No atom-pair features built on docking scores. No claim about where on a
quadruplex a compound binds. Nothing in this run reopens any of them.

## Layout

```
prereg_*.md        pre-registrations, each with its amendments
results_*.md       write-ups, one per item
scripts/           every driver, all resumable, all with --resume-by-checkpoint behaviour
tables/            per-cell CSVs: s0_deltaZ_cells, s1_spine_cells, s2_xtb_cells,
                   e1_replication_cells, e2_nested_cells, benchmark_comparisons,
                   benchmark_winrate, s1_receptor_onehot_cells, s1_loto
structure_generation/   item F: topology table, reference set, gate sample,
                        and f3_sequences_to_submit.md — what a human must paste where
```
