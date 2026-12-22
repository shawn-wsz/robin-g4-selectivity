# Pre-registration — plan v5 item E, replication and nested cross-validation

**Written 2026-12-23, before any replication or nested-CV number existed.** The §1 spine was still
running when this was written; none of its controls had been read, and no nested fit had been made.

## Why this item changed shape before it ran

Plan v5 item E asks for *"50-seed replication and nested cross-validation for anything tuned"*. Two
things found earlier tonight change what that should mean, and both are recorded here rather than
applied silently.

**1. Seeds are the wrong axis.** §0 Amendment 1 established, on 50 random scaffold partitions, that
the `F-RNA-primary` cell's partition-to-partition spread is **0.0728 for `desc`** and 0.0461 for
`ecfp`, while the seed-to-seed spread with `early_stopping=False` is **exactly 0.0000** — the fit is
deterministic. A 50-seed replication of a deterministic fit measures nothing. **Item E's replication
axis is therefore 50 random scaffold partitions, not 50 seeds.** This is a correction of the plan's
instrument, not a weakening of it: the partition axis is 0.07 wide where the seed axis is 0.00, so it
is the harder test.

**2. Nothing in this project has actually been tuned.** Every model in Phase 2, §0, §1 and §2 was fit
at library defaults — `HistGradientBoostingClassifier()` and `ExplainableBoostingClassifier()` with
no hyperparameter search anywhere, and no requirements file pinning versions. So nested CV has no
tuning loop to wrap. Rather than declare the item inapplicable, it is **inverted**: a tuning loop is
added where none existed, so the question becomes the one that matters for every number this project
has published — *would tuning have changed the conclusion?*

## What runs

### E1 — 50-partition replication of the licence claim

The claim plan v5 §1 rests on is that a ligand-only fingerprint beats a 2D descriptor block on the
fold task by about 0.009 AUROC. §0 Amendment 1 measured this on 20 partitions and got **+0.0084**.
E1 re-measures it on **50** partitions, paired, with the deterministic fit.

- **Reported:** mean paired difference, its sd, its sd/√50 standard error, and the fraction of
  partitions on which each block leads.
- **Pre-registered reading:** the claim survives if the paired mean stays within one sd of the
  20-partition value and the sign is unchanged. It does **not** require the difference to be
  distinguishable from zero — a difference of 0.009 against a partition sd of 0.05 cannot be, and
  saying so is the point.

### E2 — nested cross-validation, outer 5 × inner 4, both grouped on scaffold

An inner `GroupKFold(4)` on the outer training fold selects hyperparameters by mean inner AUROC; the
outer fold is scored once with the selected setting and never otherwise touched. Repeated over 10
random scaffold partitions. The grid, fixed now, 12 points:

| hyperparameter | values |
|---|---|
| `learning_rate` | 0.03, 0.1 |
| `max_leaf_nodes` | 15, 31, 63 |
| `l2_regularization` | 0.0, 1.0 |

`max_iter=300`, `early_stopping=False`, `min_samples_leaf=20`, everything else at library default.
Run on both cells and on the two blocks the project's conclusions rest on, `desc207+intensive` and
`ecfp`.

- **Reported:** the nested AUROC beside the flat default-hyperparameter AUROC on the same
  partitions, paired; and how often each grid point was selected, which says whether the inner loop
  found a stable optimum or was choosing noise.
- **Pre-registered reading, both branches declared:**
  - **Nested ≈ flat (within one paired sd).** Every number this project has published at library
    defaults stands as-is, and the absence of a tuning search is not a limitation. This is the
    expected outcome and it is a *result*, not a null.
  - **Nested > flat by more than one paired sd.** Every AUROC in this project is an underestimate by
    roughly that margin. The headline comparisons are re-run under the selected setting before any
    of them is quoted again, and this file says so in advance so that the re-run cannot look like
    result-chasing.
  - **Nested < flat.** Tuning on this data overfits the inner loop, which is itself worth reporting,
    and library defaults are confirmed as the right choice.

### E3 — the control that makes E2 interpretable

The same nested procedure on the **permutation null** — labels shuffled within partition. A nested
loop that returns above 0.5 on shuffled labels has leaked, and no E2 number means anything. This is
a pass/fail check, not a reported quantity.

## What is deliberately not done

- No tuning result is used to re-fit and re-quote a headline number **in this run**. E2 measures
  whether tuning matters; acting on the answer is a separate, dated step.
- No hyperparameter is selected on the evaluation fold, which is the error nested CV exists to
  prevent and the reason the inner loop is grouped on scaffold too.
- The ΔZ arm is not re-opened. §0 closed it on its own declared branch and E does not reverse that.

## Cost, declared before running

12 grid points × 4 inner folds × 5 outer folds × 10 partitions × 2 blocks × 2 cells = 9,600 fits on
the 19k cell and the 438-row cell. At the observed ~2 s per 19k-row fit this is the night's most
expensive item after docking, and it is budgeted to run while the benchmark finishes.
