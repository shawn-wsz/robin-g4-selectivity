# Pre-registration — plan v5 §0, the ΔZ refit

**Written 2026-12-23, before any model in this item was fitted.** Plan v5 §0 is the first item of
the overnight run and the one that scopes everything after it. Nothing below was chosen after
seeing a result; the two descriptive facts in §1 were established before this document and are the
reason §2 is specified the way it is.

Governing documents: [`plan_v5.md`](../rerun_plan_2026-12-22/plan_v5.md) §0 and §8,
[`RUN_CORRECTIONS.md`](../rerun_plan_2026-12-22/RUN_CORRECTIONS.md), and both amendments to
[`phase2_ligand_only_baselines/prereg.md`](../phase2_ligand_only_baselines/prereg.md).

---

## 1. Two facts about the label, established before specifying the fit

Both read off `data/ROBIN/SMM_full_results/SMM_Zscore_CV.csv` against `SMM_Target_Hits.csv`,
merged on `Name`, 24,572 rows, on the 14-target primary set. Both are `[VERIFIED]` here and
neither was known to the earlier phases.

**1.1 The hit rule is recoverable, and it is not a threshold on Z alone.**

`hit == (Z_final >= 3) AND (CV_treated <= 130)` reproduces ROBIN's published binary call with
**142 mismatches in 330,979 scored measurements (0.043 %)**. Every labelled hit satisfies it — the
count of hits with `Z_final < 3` is **0 on all 14 targets** — and all 142 residuals fall in one
direction only: labelled non-hit where the rule says hit, never the reverse. So the rule is
necessary and very nearly sufficient, and the residual is consistent with a further manual or
per-slide QC step in the ROBIN pipeline that the released columns do not carry.

**1.2 Twenty-three per cent of the top of the Z scale is a single-replicate artefact.**

`CV_treated` is a percentage over the two replicate spots. For two values it is bounded by
100·√2 = 141.421356, attained when one replicate is zero: **11,344 measurements sit within 1e-3 of
that bound**. Of the 2,621 measurements with `Z_final >= 3` on the 14 G4 targets, **607 (23.2 %)
have `CV_treated > 130`**, i.e. the compound responded on one spot of two. These are the
measurements ROBIN excluded, and they are concentrated at the very top of the Z scale — the
highest `Z_final` among BCL2 non-hits is 34.4, against a maximum of 34.4 for the whole column.

**Why this governs the design.** A regression fitted on raw `Z_final` puts its strongest gradient
on exactly the measurements the screen discarded as noise. That is a silent failure of the class
this project has hit twice before, and it is why §2.1 below applies ROBIN's own replicate filter to
the continuous target in the primary analysis, with raw Z kept as a declared sensitivity arm rather
than as the headline.

---

## 2. What is fitted

Features, splits and estimator family are held identical to Phase 2 so that **the training label is
the only thing that changes**. Features: the committed `phase2_features.npz` cache, which
reproduces Phase 2's featurisation log exactly (19,190 complete-case compounds, 19,187 with 3D,
9,693 scaffolds, 207 descriptors). Splits: `GroupKFold(5)` on Bemis-Murcko scaffold. Seeds: 10,
`range(10)`. Representations: `desc` (207 RDKit 2D) primary, `ecfp` (Morgan r=2, 2048 b) reported
beside it.

### 2.1 The continuous quantities

`Z_filt` is `Z_final` with the measurement set missing wherever `CV_treated > 130` — ROBIN's own
replicate-quality filter, per §1.2. All 36 `_Z_final` columns are available, so the 21 non-G4 RNA
targets carry a Z as well as the 15 quadruplexes.

| name | definition | defined on |
|---|---|---|
| `zfold` | `max` of `Z_filt` over the 6 RNA quadruplexes | the OR in the binary fold label, on the Z scale |
| `zoff` | `max` of `Z_filt` over the 21 non-G4 RNA targets | the negative pool, on the Z scale |
| **`dz_fold`** | `zfold − zoff` | **the fold contrast; primary continuous fold target** |
| **`dz_pair(A,B)`** | `Z_filt(A) − Z_filt(B)` | **primary continuous within-fold target**, every compound screened against both |

`max` rather than `mean` because the binary fold label is an OR over targets: a compound that binds
one quadruplex strongly is a positive, and a mean would dilute it. Mean is a declared secondary and
is reported, not substituted.

### 2.2 Fold axis

Two cells, both already committed in binary form so the reference numbers exist:
`F-RNA-primary` (n = 438, 143 positives, the backbone-matched primary of Amendment 1) and
`F-RNA-vs-silent` (n = 19,035, 604 positives, the declared variant).

- **Binary arm** — `HistGradientBoostingClassifier(early_stopping=True)` on the binary label. This
  is Phase 2's committed fit and must reproduce it before anything else is read.
- **Continuous arm** — `HistGradientBoostingRegressor` on `dz_fold`, *same rows, same folds, same
  seeds, same features*.

**Primary metric: AUROC against the held-out binary label, pooled out-of-fold, for both arms.**
Both arms are asked to rank the same compounds for the same thing; only what they were trained on
differs. Secondary: Spearman ρ of the out-of-fold prediction against held-out `dz_fold`, for both.

### 2.3 Within-fold axis

91 target pairs. Per pair (A, B):

- **Binary arm** — the XOR-discordant cell of Phase 2: compounds hitting exactly one of A and B,
  94–222 per pair, label = hits A.
- **Continuous arm** — `dz_pair(A,B)` over **every compound screened against both members**,
  thousands per pair.

Folds are assigned once per pair on the scaffold groups of the **union** set, and the XOR evaluation
subset inherits its compounds' fold assignment, so no scaffold in an evaluation fold is ever in the
continuous arm's training set. **Primary metric: AUROC on the same held-out XOR cell for both
arms**, so the 0.522 median has a like-for-like comparator. Secondary: Spearman ρ against held-out
`dz_pair` on the wide set.

**Strata, per Amendment 1.** The **15 RNA–RNA pairs are the primary**. DNA–DNA (28) and DNA–RNA
(48) are declared secondary strata and are reported separately; **no number pools them**. Per
Amendment 2, KRAS and MYC_Pu22 appear by name in the primary table.

---

## 3. The decision rule, fixed now

Plan v5 §0: *"ΔZ must beat the binary by more than the seed spread."* Operationally, with
`spread = max_seeds − min_seeds` of the binary arm on the same cell:

- **Fold axis — ΔZ wins iff** `mean_seeds(AUROC_cont) − mean_seeds(AUROC_bin) > spread(AUROC_bin)`
  on `F-RNA-primary`.
- **Within-fold axis — ΔZ wins iff** the **median over the 15 RNA–RNA pairs** of
  `(AUROC_cont − AUROC_bin)` exceeds the **median over those pairs** of `spread(AUROC_bin)`.

Declared in advance: the binary seed spread on `F-RNA-primary` is **0.0479** for `desc`
(0.6358–0.6837) and **0.0301** for `ecfp` (0.6595–0.6896), read from the committed
`phase2_fold_primary_cells.csv`. The bar is therefore known before the continuous arm is fitted.

**Both branches are reportable and both will be reported.**

- **If ΔZ opens**, the headline becomes *selectivity between individual quadruplexes is predictable,
  and the field's own thresholding convention hid it.*
- **If ΔZ does not open**, the binary stands, thresholding cost nothing, and the 0.522 bound
  converts from a possible artefact into a measurement. Plan v5 names this as the failure branch
  and as itself a result; it is not a null to be re-run until it moves.

## 4. Sensitivity arms, declared now, reported whatever they show

1. **Raw Z** — the whole of §2 repeated with `Z_final` unfiltered, i.e. with the 23.2 % of
   single-replicate measurements at the top of the scale left in. Tests whether §1.2 matters.
2. **Mean instead of max** in `zfold` and `zoff`.
3. **Rank-transformed Z** within target before differencing, against the raw difference, since
   per-target Z distributions have different spreads (maxima 16.8 to 55.8).

## 5. What would make this item wrong

The continuous arm beating the binary arm because it is a regressor rather than because its label
is finer. The control for that is in the design — identical features, rows, folds and seeds, with
only the label changed — but it is not perfect, because regression and classification do not share
a loss. A continuous arm that wins is therefore checked once more before anything is claimed, by
**binarising `dz_fold` at its own median and fitting the classifier on that**: if a classifier on a
coarsened continuous label also beats the published binary, the gain is the label's, not the loss
function's.

---

# Amendment 1 — the error bar, 2026-12-23

**Written before the continuous arm was fitted, after the mandatory reproduction check and
because of what it found.** §3 above specifies the decision bar as the binary arm's *seed* spread,
following plan v5 §0's wording. The reproduction check shows that for the 438-row cell the seed
spread is the wrong error bar, and a pre-registered rule built on it would be too easy to clear.

## What the reproduction check found

Phase 2's committed `F-RNA-primary` cell does not reproduce in this environment, and the way it
fails is informative.

| cell | representation | committed | here | verdict |
|---|---|---|---|---|
| `F-RNA-primary` (n = 438) | `ecfp` | 0.6744 (0.6595–0.6896) | 0.6633 (0.6522–0.6790) | overlaps |
| `F-RNA-primary` (n = 438) | `desc` | 0.6653 (0.6358–0.6837) | **0.6173 (0.5954–0.6355)** | **no overlap** |
| `F-RNA-vs-silent` (n = 19,035) | `ecfp` | 0.7026 | 0.7067 | reproduces |
| `F-RNA-vs-silent` (n = 19,035) | `desc` | 0.6833 | 0.6847 | reproduces |

Everything upstream of the fit reproduces exactly: 19,190 complete-case compounds, 19,187 with 3D,
9,693 scaffolds, 207 descriptors, all 14 per-target hit counts, and n/n_pos/base_rate on every
cell. The 19,035-row `desc` cell reproduces to 0.0014. So neither the featurisation nor the task
construction is at fault, and the discrepancy is confined to the 438-row cell.

It is not early stopping. With `early_stopping=False` the fit is fully deterministic — seed spread
0.0000 — and lands at `desc` 0.6144, `ecfp` 0.6697, so the 438-row `desc` gap survives removing the
only stochastic component.

**It is the fold partition.** `GroupKFold` is deterministic given the groups, but 190 of the 246
scaffold groups in this cell have a single member, so group-size ties dominate and the assignment
depends on library internals rather than on anything the script fixes. Re-running the same
deterministic fit over 20 random scaffold partitions of the same 438 rows:

| representation | mean | min | max | spread |
|---|---|---|---|---|
| `desc` | 0.6503 | 0.6003 | 0.6727 | **0.0724** |
| `ecfp` | 0.6587 | 0.6402 | 0.6863 | **0.0461** |

Both the committed 0.6653 and this environment's 0.6144 lie inside that range. The cell is
reproducible; the single number quoted from it is not.

## What this does to §1's licence claim

Plan v5 §1 states the licence as *"0.6653 against 0.6744, a 0.009 difference inside overlapping seed
ranges."* The partition spread is 0.046 to 0.072, five to eight times the difference being
interpreted, so **seed range is not an error bar that can carry that claim**.

The claim itself survives, on better evidence. Averaged over partitions, `ecfp − desc` is
**+0.0084** — within rounding of the 0.009 already quoted — ranging −0.0254 to +0.0560, and
**`desc` is ahead of `ecfp` in 7 of 20 partitions**. "The 207 named descriptors match ECFP4 on the
backbone-matched primary fold task" is therefore supported, and supported more strongly by the
paired partition comparison than by one partition's seed range. §1 should be restated to quote the
paired difference across partitions, not the seed range.

## The amended rule

The pre-registered bar in §3 is **kept as declared**, and reported, so nothing is moved after the
fact. A second bar is added and is **primary** for the fold axis:

- **Fold axis, primary — ΔZ wins iff** the mean over ≥ 20 random scaffold partitions of
  `(AUROC_cont − AUROC_bin)`, **paired within partition**, exceeds the standard deviation across
  partitions of that paired difference. Pairing within partition removes the partition variance
  that is common to both arms, which is the whole reason the single-partition comparison was
  unsafe.
- **Fold axis, secondary** — the §3 seed-spread rule, reported beside it.
- **Within-fold axis** — unchanged from §3. The per-pair cells are larger and there are 91 of
  them, so the median across pairs already averages over the partition noise that §3's bar
  mishandles for a single 438-row cell.

`early_stopping=False` is used wherever a partition comparison is made, so the only thing varying
between arms is the label.
