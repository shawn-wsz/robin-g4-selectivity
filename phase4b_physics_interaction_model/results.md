# Phase 4b — Physics-term interaction model: results

Run 2026-12-22 on branch `claude/project-thread-keqkfa`, immediately after Phase 4 and on the
same region partition. Pre-registered in [`prereg.md`](prereg.md), committed before anything in
this file existed.

Provenance tags as in Phase 4: **[VERIFIED]** computed here, **[INHERITED]** from an earlier
phase, **[INFERRED]** a judgement.

**The one-line verdict.** A frozen ligand fingerprint that never sees the target outscores the
45 named physics terms by a wide margin, the named terms sit at their own base rate, and a
model given nothing but *which receptor a row came from* recovers almost all of what the named
terms achieve. The pre-registered 2′-OH ablation changes none of the four read-outs.

---

## 1. What the model is

Rows are (ligand, target) pairs pooled across cells, 702 rows and 252 positives at base rate
0.3590 for the rung ladder, from the three quadruplex cells that carry one structure per target
(KRAS 7X8M, TERRA 3IBK, CKIT 2O3M) [VERIFIED]. The target enters **only** through the region
tags on its own contacts. This is not a cross-attention model and no such model was built.

Same protocol as Phase 2 and Phase 4: Murcko-scaffold `GroupKFold(5)`, 10 seeds, out-of-fold
pooled predictions, rankers only. 45 named terms.

## 2. The rungs

GBM, AUPRC ÷ base rate, mean over seeds, [seed min–max]; logistic regression beside it
[VERIFIED, `tables/phase4b_rungs.csv`]:

| rung | what it is | GBM lift | AUROC | logreg lift |
|---|---|---|---|---|
| P1 | the 45 named terms | 1.069 [0.970–1.135] | 0.536 | 1.015 |
| P2 | the same terms, region labels scrambled | **1.129** [1.052–1.217] | 0.566 | 1.188 |
| P3 | frozen ECFP4, ligand only, no target at all | **1.401** [1.357–1.459] | 0.650 | 1.467 |
| P4 | named terms + learned residual | 1.359 | 0.643 | 1.441 |
| thick | named terms + target one-hot | 1.070 | 0.537 | 1.023 |

**P2 ≥ P1 under both models.** Destroying the region labels does not cost the model anything;
it gains 0.06 lift under GBM and 0.17 under logistic regression. The prereg's §5 says what
follows and it is binding: the mechanism section is written as *the named region terms carry no
signal of their own*, and **Phase 4c must not be built on terms P2 has shown to be
region-independent**.

**P3 beats P1 by 0.33 lift and 0.11 AUROC.** A fingerprint that cannot see the target ranks
these labels better than 45 terms computed from the docked pose. P4 (1.359) sits *below* P3
(1.401), so adding the named terms to the learned representation does not help either.

**Uni-Mol was not reachable and the pre-registered fallback applies.** `unimol_tools` fetches
its weights from `huggingface.co` or `hf-mirror.com`; neither host is on this environment's
allowlist, and the prereg declared frozen ECFP4 as the substitute for exactly this case. Every
row of the output names it `P3_ecfp4_frozen_SUBSTITUTED_for_unimol` so the substitution travels
with the number. P3 is a control either way, never a deliverable model.

## 3. Leave-one-target-out

Fit on two targets, evaluate on the third, GBM [VERIFIED]:

| rung | held out CKIT (base 0.3119) | held out KRAS (0.3644) | held out TERRA (0.3952) |
|---|---|---|---|
| P1 named terms | 0.985 | 1.024 | 1.120 |
| P2 scrambled | 1.014 | 1.238 | 1.084 |
| P3 frozen ECFP4 | 1.925 | 1.863 | 1.683 |
| P4 named + residual | 1.588 | 1.554 | 1.509 |
| thick | 0.985 | 1.024 | 1.120 |

**P1 does not transfer, exactly as pre-registered**: all three held-out targets sit at their own
base rate. The pre-registered prediction of no transfer is the one prediction in this phase that
held.

**P3 transfers better than it cross-validates** (1.68–1.93 against 1.40). That is not a target
effect: ligand-only rows for one target are a cleaner single-task problem than the pooled task,
whose positives come from three different assays at three different base rates.

## 4. Thin versus thick — the prediction is contradicted

The prereg predicted the thick model (named terms + target one-hot) would beat the thin one,
because a one-hot per target at least gives the model the per-target base rate. It does not:
thick **1.0704** against thin **1.0695** under GBM, and the leave-one-target-out rows are
identical to P1 **to four decimal places** on all three folds [VERIFIED]. With the held-out
target's one-hot column constant, the tree simply never splits on it. Reported as contradicted.

## 5. The control that reframes the phase

Added after the rungs were fitted, and labelled here as post hoc: a model given **nothing but a
one-hot code for which receptor the row came from**, on the pooled four-cell hit task
(950 rows, 262 positives, base 0.2758).

| what the model sees | lift | AUROC |
|---|---|---|
| receptor identity alone | **1.282** | 0.652 |
| all 45 named terms | 1.394 | 0.661 |

[VERIFIED]. A lookup table of per-receptor hit rates recovers 92% of the lift and 99% of the
AUROC of the full named-term matrix. Whatever the pooled model is doing, it is almost entirely
reading which assay a row came from. Any pooled number in this phase has to be quoted with this
control beside it, which is why it is drawn on the figure rather than buried here.

## 6. The 2′-OH ablation — the pre-registered backbone test

Amendment 2 made this the pre-registered test of how much of the project's fold-axis signal
rides on the sugar backbone: all 21 non-G4 ROBIN targets are RNA, so a DNA quadruplex's fold
task can be solved by preferring DNA. Four cells, 950 rows: 1CSL (248, base 0.0403), 2O3M (218,
0.3119), 3IBK (248, 0.3952), 7X8M (236, 0.3644).

Removing every 2′-OH hydrogen-bond and ribose-contact term [VERIFIED]:

| read-out | n | base | with 2′-OH | without |
|---|---|---|---|---|
| pooled hit task | 950 | 0.2758 | 1.3942 | 1.3952 |
| is the target RNA? | 950 | 0.5221 | 1.9150 (AUROC **1.000**) | 1.9150 (AUROC **1.000**) |
| within RNA, both cells | 496 | 0.2177 | 1.7795 | 1.7707 |
| within the RNA quadruplex alone | 248 | 0.3952 | 1.0418 | 1.0555 |

**No read-out changes.** The backbone read-out is perfect with the 2′-OH terms *and* perfect
without them, which is the interpretable half of the result: the remaining terms identify the
backbone through everything else that differs between an RNA and a DNA receptor — residue
counts, region vocabulary, contact geometry — so the ablation cannot isolate the sugar. The
prereg named this collinearity limit in advance and it is what happened.

**The honest reading, stated as the prereg requires:** this ablation does **not** clear the
fold-axis backbone confound. It shows the confound is not carried by the 2′-OH terms
specifically. The fix for the headline remains the backbone-matched fold task already fitted in
Phase 2 (primary lift 1.45×) [INHERITED], not this ablation.

**Within the RNA quadruplex alone the model is at its base rate** (1.0418 → 1.0555), while
"within RNA, both cells" is at 1.78 — and the only thing separating those two read-outs is
whether the non-quadruplex RNA cell is in the pool. The 1.78 is the model telling quadruplex
rows from non-quadruplex rows, not telling binders from non-binders.

## 7. Predictions, scored

| prereg prediction | outcome |
|---|---|
| P1 does not transfer across targets | **held** [VERIFIED] |
| thick beats thin | **contradicted**; identical to 4 dp |
| P2 below P1 (region labels carry signal) | **contradicted**; P2 ≥ P1 under both models |
| the 2′-OH ablation moves the backbone read-out | **contradicted**; AUROC 1.000 either way |

Three of four pre-registered expectations failed, and the consequences written into §5 of the
prereg are in force rather than being renegotiated now that the numbers are in.

## 8. What this does not establish

- Three targets in the rung ladder, four cells in the ablation. Nothing here is a statement
  about quadruplex recognition in general.
- P3 is frozen ECFP4, not Uni-Mol. The claim "a ligand-only representation beats the named
  physics" is tested against the representation that was reachable; a 3D pretrained encoder
  might land anywhere.
- Every term is computed on one docked pose, inheriting Phase 3's E-C4 finding that pose
  placement does not reproduce across two structures of one target [INHERITED].
- The receptor-identity control is post hoc. It was added because the pooled lift looked
  implausible beside the per-cell numbers, and it is labelled post hoc wherever it is quoted.

## 9. Files

| file | what it holds |
|---|---|
| `tables/phase4b_rungs.csv` | every rung × model × experiment row, with seed ranges |
| `panels/phase4b_panel_rungs.png` | the rung ladder and the 2′-OH ablation |

The term matrices themselves are Phase 4's `phase4_terms_<cell>.csv`; this phase adds no new
descriptor, by design. Script: `scripts/phase4b_rungs.py <phase4_tables_dir> <robin_repo_dir>
<out_dir>`, checkpointed per (experiment, rung, model, held-out) row.

## 10. Phase 4c

**Phase 4c does not start in this thread**, and §5 of this prereg now constrains what it may
start from: not the named region terms, which P2 showed to be region-independent.
