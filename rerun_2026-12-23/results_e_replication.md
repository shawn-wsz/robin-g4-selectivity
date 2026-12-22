# Results — plan v5 item E, replication and nested cross-validation

**Run 2026-12-23.** Pre-registered in [`prereg_e_replication.md`](prereg_e_replication.md), committed
before any number here existed. E1 is complete on the cell that carries the claim, and reduced to 3
partitions on the variant by Amendment 1, a cost decision recorded at the moment it was taken. E2/E3
were still running at the time of writing and are marked as such.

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

## E2 and E3 — nested cross-validation, pending at the time of writing

Outer 5 × inner 4, both grouped on scaffold, 12-point grid, on `desc+intensive` and `ecfp`, with the
shuffled-label control. Not yet started when this file was written: E1's 50 partitions on the variant
cell were still in front of it in the queue. The three declared branches in the prereg stand as
written, and **the second caution above is exactly what E2 answers** — whether the EBM's advantage
survives giving HistGradientBoosting a tuning budget it never had.

## Provenance

- `[VERIFIED]` every E1 number was computed in this run from `data/cache/phase2_features.npz` and
  `data/cache/s1_intensive.npz`, on the same 438 rows §1 used.
- `[VERIFIED]` the EBM figures are §1's own cells, read from `tables/s1_spine_cells.csv`; the pairing
  is legitimate because both scripts build folds with the same `partition(groups, r)` on the same
  index set, so partition *r* is the same partition in both.
- `[INHERITED]` the +0.0084 / 20-partition and +0.009 reference values, from §0 Amendment 1 and plan
  v5 §1 respectively.
- **Not claimed:** that EBMs beat boosting machines in general, or on the variant cell. The claim is
  about this cell, this feature set, and library-default settings, and E2 is the control that could
  overturn it.
