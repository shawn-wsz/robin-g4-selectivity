# Results — plan v5 item E, replication and nested cross-validation

**Run 2026-12-23.** Pre-registered in [`prereg_e_replication.md`](prereg_e_replication.md), committed
before any number here existed. E1 is complete on the cell that carries the claim, and reduced to 3
partitions on the variant by Amendment 1, a cost decision recorded at the moment it was taken. E2/E3 are complete on both cells, both blocks, with all
four shuffled-label controls.

## E1 — the licence claim survives 50 partitions, and the model choice outweighs it

`F-RNA-primary`, n = 438, 143 positives, `HistGradientBoostingClassifier` on **every** block so the
comparison is model-matched, `early_stopping=False` so each fit is deterministic, 50 random scaffold
partitions, paired.

| block | features | mean AUROC | sd | min | max |
|---|---|---|---|---|---|
| `ecfp` | 2048 | **0.6525** | 0.0136 | 0.6208 | 0.6812 |
| `desc207` | 207 | 0.6392 | 0.0180 | 0.5922 | 0.6753 |
| `desc+intensive` | 224 | 0.6377 | 0.0180 | 0.5920 | 0.6878 |

| paired comparison | difference | sd | se | leads |
|---|---|---|---|---|
| **`ecfp` − `desc207`** | **+0.0133** | 0.0220 | 0.0031 | 36/50 |
| `ecfp` − `desc+intensive` | +0.0148 | 0.0223 | 0.0032 | 36/50 |
| `desc+intensive` − `desc207` | −0.0014 | 0.0119 | 0.0017 | 23/50 |

**Verdict against the pre-registered reading: the claim survives.** §1's licence rests on a
fingerprint beating a descriptor block by about 0.009; §0 Amendment 1 measured +0.0084 on 20
partitions; E1 measures **+0.0133 on 50**. Same sign, and the difference between the two estimates
(0.0049) is a fifth of the partition sd. The prereg did not require the difference to be
distinguishable from zero — at a partition sd of 0.022 a 0.013 effect barely is, though across 50
partitions its standard error is 0.0031, so it is about four standard errors from zero *as a mean
across partitions*. That is a statement about the average over partitions, not about any one cell,
and it should never be quoted as though a single cell's 0.013 were resolvable.

### The result E1 was not designed to find, and it is larger than the claim

The intensive terms are worth **nothing** under HistGradientBoosting (−0.0014, 23/50) and **+0.0108
on 10 of 10 partitions** under the EBM. Chasing that down gives the number that matters. Paired on
identical partitions and identical rows:

| comparison, `F-RNA-primary` | difference | sd | leads |
|---|---|---|---|
| EBM `desc207` − HistGB `desc207` | +0.0386 | 0.0199 | 10/10 |
| EBM `desc207` − HistGB `ecfp` | **+0.0278** | 0.0142 | **10/10** |
| EBM `desc+intensive` − HistGB `ecfp` | **+0.0386** | 0.0145 | **10/10** |
| **EBM `intensive` (17 terms) − HistGB `ecfp` (2048 bits)** | **+0.0509** | 0.0104 | **10/10** |

**Seventeen interpretable, size-normalised shape terms in an additive model beat 2048 fingerprint
bits in a gradient-boosting machine by 0.051 AUROC, on every one of ten partitions.**

So the licence claim is true and it is also the smaller effect. Within a model class, fingerprints
beat descriptors by +0.013. Choosing the model class is worth +0.028 to +0.051 in the other
direction. **Plan v5 §1 asked whether an explainable model could be afforded; on this cell the
explainable model is simply better, and the fingerprint advantage it was worried about is an
artefact of comparing both blocks under the weaker model for this data.**

### It replicates on the second cell

The first caution written here was that this was one cell. It is not. The same paired comparison on
the 19,032-row variant, 10 partitions, identical rows:

| cell | comparison | difference | sd | leads |
|---|---|---|---|---|
| `F-RNA-primary` | EBM `desc207` − HistGB `desc207` | +0.0386 | 0.0199 | 10/10 |
| **`F-RNA-vs-silent`** | EBM `desc207` − HistGB `desc207` | **+0.0408** | **0.0079** | **10/10** |

**Both cells, same direction, same magnitude, every partition.** The variant's figure is the tighter
of the two (sd 0.0079 against 0.0199), as its 44× larger sample should give. So *"the explainable
additive model is more accurate than the boosting machine on the descriptor block"* is a two-cell
result, not a 438-row curiosity.

The `intensive` block does not replicate and was never expected to: on the variant, EBM `intensive` −
HistGB `ecfp` is **−0.0465** (0/3), the mirror of its +0.0509 on the primary cell. That is the same
size-matching story §1 tells, and it is why the headline above is about `desc207`, where both cells
agree, rather than about the 17-term block, where they do not.

**One caution remains, and E2 is the test for it.** The two models were not given equal tuning effort:
both ran at library defaults except that E1's HistGB carries `max_iter=300` (the prereg's fixed
setting) against the library's 100. If anything that favours HistGB, so it does not explain the gap —
but a tuning budget might, and E2 is the control that settles it.

### Variant-cell sanity check on the licence claim, n = 3

Per Amendment 1 the variant arm was cut to 3 partitions, so these carry no useful error bar and no
claim is made from them. They are reported because they agree:

| comparison, `F-RNA-vs-silent` | difference | leads |
|---|---|---|
| `ecfp` − `desc207` | **+0.0131** | 3/3 |
| `desc+intensive` − `desc207` | +0.0051 | 3/3 |

`+0.0131` against the primary cell's `+0.0133` on 50 partitions. **The licence claim holds on both
cells under a matched model**, which is the one thing the cut arm was kept for.

## E2 and E3 — nested cross-validation

Outer 5 × inner 4, both grouped on scaffold, a 12-point grid over learning rate, leaf count and L2,
on `F-RNA-primary`. The flat arm is HistGradientBoosting at library defaults on the same outer folds,
so flat and nested are scored on identical held-out rows.

### The answer: tuning pays only where there are both rows and features

| cell | block | flat (defaults) | nested (tuned) | difference | nested wins |
|---|---|---|---|---|---|
| `F-RNA-primary` (438) | `desc+intensive` | 0.6368 | 0.6283 | **−0.0085** (sd 0.0129) | 3 / 10 |
| `F-RNA-primary` (438) | `ecfp` | 0.6504 | 0.6515 | +0.0010 (sd 0.0074) | 5 / 10 |
| `F-RNA-vs-silent` (19,032) | `desc+intensive` | 0.6681 | 0.6708 | +0.0028 (sd 0.0231) | 5 / 10 |
| **`F-RNA-vs-silent` (19,032)** | **`ecfp`** | 0.6775 | **0.7119** | **+0.0343** (sd 0.0096) | **10 / 10** |

Three of the four cells say tuning is worth nothing: −0.0085, +0.0010, and +0.0028 against an sd of
0.0231. **The fourth says it is worth 0.0315, on every partition.** The difference between them is
not subtle — it is 19,032 rows and 2048 sparse features against 438 rows or 207 dense ones.

**E3 passes on all four cells, including the one that matters most.** On shuffled labels every arm
sits at chance:

| cell | block | flat | nested | nested − flat |
|---|---|---|---|---|
| `F-RNA-primary` | `desc+intensive` | 0.4903 | 0.4982 | +0.0079 |
| `F-RNA-primary` | `ecfp` | 0.4953 | 0.4899 | −0.0054 |
| `F-RNA-vs-silent` | `desc+intensive` | 0.4931 | 0.5020 | +0.0089 |
| **`F-RNA-vs-silent`** | **`ecfp`** | **0.5034** | **0.4936** | **−0.0098 (0 / 3)** |

The last row is the one this run was missing when the section was first written, and it is the one
that mattered: `F-RNA-vs-silent` × `ecfp` is the single cell where tuning helps, so a leak in the
inner loop was the live alternative explanation for its +0.0343. **With the labels shuffled the same
tuning loop gives −0.0098, not +0.03.** The gain is not a leak.

Two notes on how that control was obtained. It was run as three concurrent processes
([`scripts/j2_perm_control.py`](scripts/j2_perm_control.py)) calling item E's own `flat_oof` and
`nested_oof`, because the sequential job needed ~15 h to reach it; the sequential job then reached
the same cells independently and produced **identical** numbers, which is a determinism check neither
run was designed to provide.

### The selections explain both halves

| axis | `F-RNA-primary`, 100 selections | `F-RNA-vs-silent`, 80 selections |
|---|---|---|
| `max_leaf_nodes` | **15 in 100 of 100 — unanimous** | 15 in 52, **63 in 19**, 31 in 9 |
| `learning_rate` | 0.03 in 74, 0.1 in 26 | **0.03 in 77 (96 %)** |
| `l2_regularization` | 0.0 in 60, 1.0 in 40 | **1.0 in 77 (96 %)** |

**The inner loop is noisy exactly where tuning fails and stable exactly where it succeeds.** On the
438-row cell the grid finds one reproducible thing — *use less capacity than the library default of
31* — and selects the other two axes near-randomly; no two partitions produce the same sequence of
five selections. On the 19,032-row cell the grid finds a coherent prescription, *go slow and
regularise*, at 96 % on both axes, and it can afford more capacity in some folds (63 leaves in 19 of
80). Tuning pays when the selections are reproducible and costs when they are not, which is the
mechanism rather than the number.

This also retro-justifies a choice nobody in this project made deliberately: every model in Phases 1–4
ran at library defaults because no one searched. On the backbone-matched cell that was right. **On
the 19k cell with fingerprints it was leaving 0.03 AUROC on the table** — the largest single
improvement found anywhere tonight, and it comes from a tuning loop, not a descriptor.

### The qualification this forces on §1

The §1 headline — that the explainable model beats the boosting machine — now has to be stated at the
right scope. Paired against the **tuned** HistGB:

| comparison | difference | EBM leads |
|---|---|---|
| `F-RNA-primary`: EBM `desc207` − tuned HistGB `desc+intensive` | +0.0500 | 10 / 10 |
| `F-RNA-primary`: EBM `desc207` − tuned HistGB `ecfp` | +0.0268 | 9 / 10 |
| `F-RNA-primary`: EBM `intensive` − tuned HistGB `ecfp` | +0.0499 | 10 / 10 |
| `F-RNA-vs-silent`: EBM `desc207` − tuned HistGB `desc+intensive` | +0.0353 | 9 / 10 |
| **`F-RNA-vs-silent`: EBM `desc207` − tuned HistGB `ecfp`** | **−0.0062** | **1 / 6** |
| **`F-RNA-vs-silent`: EBM `intensive` − tuned HistGB `ecfp`** | **−0.0837** | **0 / 6** |

*(the last two rows are over the 6 partitions shared with the spine's 10; the tuned arm has since
completed all 10 at 0.7119)*

So, precisely:

- **On the same feature block, the EBM wins everywhere** — both cells, tuned or untuned opponent,
  9 or 10 of 10 every time. That claim survives intact.
- **On the primary cell the EBM is the best model available, full stop**, beating even a tuned
  fingerprint machine by +0.0268.
- **On the variant cell it is not.** A tuned fingerprint boosting machine reaches 0.7104 against the
  EBM's 0.7062 on `desc207` and 0.7073 on `desc+intensive` — it wins by **0.006**, in 5 of 6 shared
  partitions.

**0.006 AUROC is the price of 224 readable curves on the large cell, and nothing at all on the small
one.** That is a defensible trade to make and it is also a real loss; §1's write-up has been amended
to say so rather than left reading as though the EBM won outright everywhere.

## Provenance

- `[VERIFIED]` every E1 number was computed in this run from `data/cache/phase2_features.npz` and
  `data/cache/s1_intensive.npz`, on the same 438 rows §1 used.
- `[VERIFIED]` the EBM figures are §1's own cells, read from `tables/s1_spine_cells.csv`; the pairing
  is legitimate because both scripts build folds with the same `partition(groups, r)` on the same
  index set, so partition *r* is the same partition in both.
- `[INHERITED]` the +0.0084 / 20-partition and +0.009 reference values, from §0 Amendment 1 and plan
  v5 §1 respectively.
- `[VERIFIED]` every E2/E3 number is from `tables/e2_nested_cells.csv`, written by
  `scripts/e_replication.py` in this run, with the selected settings recorded per outer fold.
- **Not claimed:** that EBMs beat boosting machines in general. The claim is about these two cells
  and this feature set — and it now holds both at library defaults and against a tuned opponent.
- `[VERIFIED]` all four permutation controls now pass at chance, the variant's `ecfp` cell included,
  from [`tables/e2_nested_cells.csv`](tables/e2_nested_cells.csv) and reproduced independently in
  [`tables/e2_perm_control_variant_ecfp.csv`](tables/e2_perm_control_variant_ecfp.csv).
- **Not claimed:** that the EBM is the most accurate model on the variant cell. It is not; a tuned
  fingerprint machine beats it by 0.006 there, and that is stated in §1 as well as here.
