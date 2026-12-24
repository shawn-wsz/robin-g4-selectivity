# Results — plan v5 §1, the spine

**Run 2026-12-23.** Read [`prereg_s1_spine.md`](prereg_s1_spine.md) first: its opening paragraph
discloses that the 110 block-comparison cells below were fitted **before** a pre-registration existed
for them, so they are exploratory measurements with a code-fixed analysis path, not registered
results. The receptor one-hot control and the retention reading were registered before they ran.

## The headline, and it is not the one §1 expected

**Seventeen intensive shape and planarity terms beat 207 two-dimensional descriptors on the
backbone-matched primary cell** — 0.7014 against 0.6782, paired, descriptors losing on **0 of 10**
partitions. On the 19,032-row variant the ordering reverses and descriptors win by a wide margin
(0.7062 against 0.6281, 10 of 10). The same seventeen terms are the best block on one cell and a
distant fourth on the other.

That is not a contradiction, it is the backbone matching doing its job, and the size-only control
says so in one number: on the primary cell heavy-atom count scores **0.4161 — below chance**, a
retention of **−44 %**. The primary cell was built so that size cannot help; on that cell the
descriptor block loses the part of its signal that was size, and intensive shape terms, which are
size-normalised by construction, do not. **On the variant, size is worth something (12 % retention)
and the descriptor block banks it.**

## 1. Blocks, both cells, 10 scaffold partitions, paired

`F-RNA-vs-silent`: n = 19,032, 604 positives. `F-RNA-primary`: n = 438, 143 positives — exactly
Amendment 1's primary cell. (The variant is 19,032 rather than the declared 19,035 because three
compounds have no usable conformer for the intensive block; they are dropped listwise from every
block so all five blocks see the same rows.)

| block | features | `F-RNA-vs-silent` | sd | `F-RNA-primary` | sd |
|---|---|---|---|---|---|
| `desc+intensive` | 224 | **0.7073** | 0.0054 | 0.6890 | 0.0127 |
| `desc207` | 207 | 0.7062 | 0.0060 | 0.6782 | 0.0129 |
| `ecfp` | 2048 | 0.6973 | 0.0053 | 0.6558 | 0.0122 |
| `intensive` | 17 | 0.6281 | 0.0050 | **0.7014** | 0.0081 |
| `size_only` | 1 | 0.5249 | 0.0127 | 0.4161 | 0.0315 |

Paired differences across the same partitions, which is the right way to read these:

| comparison | `F-RNA-vs-silent` | sd | wins | `F-RNA-primary` | sd | wins |
|---|---|---|---|---|---|---|
| `desc+intensive` − `desc207` | +0.0011 | 0.0016 | 7/10 | **+0.0108** | 0.0027 | **10/10** |
| `desc207` − `intensive` | **+0.0780** | 0.0064 | 10/10 | **−0.0231** | 0.0109 | 0/10 |
| `ecfp` − `desc207` | −0.0089 | 0.0064 | 1/10 | −0.0224 | 0.0162 | 1/10 |
| `desc+intensive` − `size_only` | +0.1824 | 0.0145 | 10/10 | +0.2730 | 0.0336 | 10/10 |

**Adding the intensive terms is worth +0.011 on the primary cell and wins every partition.** That is
small in absolute terms and it is the most reliable positive difference in the table: ten of ten,
against a paired sd of 0.0027.

### What this says about §1's licence claim — and what it cannot say

The spine's `ecfp` row loses to both descriptor blocks on both cells. **That is not evidence against
the licence claim, because the spine's ECFP cell is confounded**: ECFP is fitted with
`HistGradientBoosting` while the descriptor blocks use the EBM, so the comparison varies the model
and the block together. The prereg names this confound and hands the question to item E1, which
fits `HistGradientBoosting` on *both* blocks across 50 partitions. **E1's number carries the claim;
this table's does not** — and E1 confirms it at +0.0133 over 50 partitions, while also showing the
model choice to be the larger effect (§3a). What the spine does establish is narrower and still worth having: **the
explainable additive model pays no accuracy price** — at `interactions=0` and one curve per named
term it reaches 0.7073, above the HistGB `desc` partition mean of 0.6918 from §0 Amendment 1.

### The confound, now split — item E1's question, answered on the primary cell

The paragraph above defers the model/block confound. [Item J1](scripts/j1_block_selection.py) settles
it for `F-RNA-primary`, because it fits **every** block with the EBM, `ecfp` included, on these same
rows and these same folds. That gives the missing cell.

| `F-RNA-primary`, `ecfp` block (2048 bits) | AUROC | *n* |
|---|---|---|
| `HistGradientBoosting` — §1's committed row | 0.6558 | 10 |
| **EBM** — the cell §1 lacked | 0.6376 | 10 |
| **paired model effect, EBM − HistGB** | **−0.0182** (sd 0.0243, 3/10) | 10 |

| block effect, **model held fixed at EBM** | difference | leads |
|---|---|---|
| **`desc207` − `ecfp`** | **+0.0420** (sd 0.0166) | **30 / 30** |
| **`intensive` − `ecfp`** | **+0.0636** (sd 0.0206) | **30 / 30** |

**§1's `ecfp` − `desc207` = −0.0224 was two effects added together**: a block effect of −0.042 and a
model effect of +0.018, the latter being HistGB suiting 2048 sparse binary features slightly better
than an additive model with one curve per bit — which is what one would expect, and which at sd 0.0243
over 3 of 10 partitions is not a difference this run can resolve.

**With the model held fixed, the descriptor blocks beat the fingerprints by 0.042 on 30 of 30
partitions.** That is the licence claim stated without the confound, and it is stronger than §1 could
put it: not "the spine's ECFP cell loses, but the comparison is confounded", but *the same model,
given 207 interpretable descriptors instead of 2048 fingerprint bits, does better on every partition
tried.* The 17 intensive terms beat the fingerprints by 0.064, also 30 of 30.

*(The EBM is bit-exactly reproducible across runs: the three blocks both §1 and J1 fit with it agree
to 0.0000 on all 30 shared cells, and an independent third run reproduced J1's `ecfp` values exactly.
The spine's `ecfp` row differs from J1's only because of the `model = "ebm" if block not in ("ecfp",)
else "hgb"` line in [`scripts/s1_spine.py`](scripts/s1_spine.py).)*

## 2. The four controls, as retention percentages

Retention % = (AUROC − 0.5) / (AUROC_`desc+intensive` − 0.5) × 100.

| control | `F-RNA-vs-silent` | retention | `F-RNA-primary` | retention |
|---|---|---|---|---|
| full model `desc+intensive` | 0.7073 | 100 % | 0.6890 | 100 % |
| `desc207` only | 0.7062 | **99.5 %** | 0.6782 | **94.3 %** |
| `ecfp` | 0.6973 | 95.2 % | 0.6558 | 82.4 % |
| `intensive` only, 17 terms | 0.6281 | 61.8 % | 0.7014 | **106.5 %** |
| **size-only**, heavy-atom count | 0.5249 | **12.0 %** | 0.4161 | **−44.4 %** |
| **permutation null** | 0.4832 | −8.1 % | 0.4732 | −14.2 % |
| **receptor one-hot** | *long form only, §3* | **39.0 %** | *long form only* | |
| leave-one-target-out | *see §4* | | | |

**The permutation null validates the scale**, which the prereg made a precondition: 0.4832 and
0.4732, both within one sd of 0.5 on the relevant cell, so the retention framing is not void and the
other percentages can be read.

**The negative retentions are reported as negative, per the prereg.** A size-only control at −44 %
on the backbone-matched cell is the single strongest piece of evidence in this project that the
matching worked: the cell was constructed so that molecular size cannot discriminate, and on it size
discriminates *backwards*. Phase 4's embarrassment — heavy-atom count reproducing a docking AUROC to
four decimal places — cannot recur on this cell by construction, and now by measurement.

## 3. Receptor one-hot — the registered comparison passes decisively

Long form: 114,192 rows = 19,032 compounds × 6 RNA quadruplex targets, 884 positives, base rate
0.0077, grouped on scaffold so a compound's six rows never straddle the split. Per-target hit rate in
this pool: AKTIP 0.0090, EWSR1 0.0125, NRAS 0.0048, TERRA 0.0051, Zika3PrimeUTR 0.0079,
Zika_NS5 0.0071 — a **2.6-fold spread between EWSR1 and NRAS**, which is exactly why the control is
needed: a model can score above chance on the long form from that spread alone. Five partitions.

| block | features | AUROC | sd | retention | AUPRC lift |
|---|---|---|---|---|---|
| `ligand+receptor` | 230 | **0.7026** | 0.0050 | 100 % | 3.19 |
| `ligand_only` | 224 | 0.6914 | 0.0051 | 94.5 % | 2.80 |
| `receptor_only` | 6 | **0.5791** | 0.0027 | **39.0 %** | 1.30 |

| paired comparison | difference | sd | wins |
|---|---|---|---|
| **`ligand+receptor` − `receptor_only`** | **+0.1235** | 0.0050 | **5/5** |
| `ligand_only` − `receptor_only` | +0.1123 | 0.0044 | 5/5 |
| `ligand+receptor` − `ligand_only` | +0.0112 | 0.0043 | 5/5 |

**Both pre-registered expectations are met, and the decisive one is met by a wide margin.**
`receptor_only` scores 0.5791, above chance as predicted, and **39 % of the full model's retention
comes from target base rates alone** — which is the quantity this control exists to put a number on,
and it is not small. But adding 224 ligand terms to that 6-column one-hot is worth **+0.1235**
against a partition sd of 0.0050, on every partition. That is 25 standard deviations, so on the long
form the spine's performance is chemistry and not base rate, and §1's per-target framing is
supported rather than assumed.

Knowing *which* target, on top of the chemistry, is worth +0.0112 — real (5/5) and an order of
magnitude smaller than the chemistry term. On this data the receptor contributes about a tenth of
what the ligand does.

## 3a. The explainable model is not a compromise — it is the better fit

§1 asked for the descriptor block to be refit as an explainable boosting machine, which normally
means accepting some accuracy cost for readability. Measured on **identical partitions and identical
rows**, there is no cost and the sign is the other way:

| comparison, identical partitions | difference | sd | wins |
|---|---|---|---|
| `F-RNA-primary`: EBM `desc207` − HistGB `desc207` | +0.0386 | 0.0199 | 10/10 |
| **`F-RNA-vs-silent`: EBM `desc207` − HistGB `desc207`** | **+0.0408** | **0.0079** | **10/10** |
| EBM `desc207` − HistGB `ecfp` | **+0.0278** | 0.0142 | **10/10** |
| EBM `desc+intensive` − HistGB `ecfp` | **+0.0386** | 0.0145 | **10/10** |
| **EBM `intensive` (17 terms) − HistGB `ecfp` (2048 bits)** | **+0.0509** | 0.0104 | **10/10** |

The additive model with one curve per named term and no interactions beats the black-box boosting
machine on the descriptor block **on both cells** — +0.0386 and +0.0408, 10 of 10 partitions each —
and on the primary cell **seventeen interpretable shape terms beat 2048 fingerprint bits by 0.051,
on every partition.** (The 17-term block's advantage is primary-cell only and reverses on the
variant, which is the same size-matching story told above; the two-cell result is the `desc207` one.)

**Amended after item E2, which tested this against a tuned opponent.** The claim holds at the scope
it is now stated: *on the same feature block* the EBM wins everywhere, both cells, against library
defaults and against a nested-CV-tuned HistGradientBoosting alike, 9 or 10 of 10 partitions every
time. On `F-RNA-primary` it is the most accurate model available, beating even a tuned fingerprint
machine by +0.0268. **On `F-RNA-vs-silent` it is not:** a tuned fingerprint machine reaches 0.7104
against the EBM's 0.7062, winning 5 of 6 shared partitions by **0.006**. So there is no accuracy
argument against the interpretable model on the backbone-matched cell, and a 0.006 one on the large
cell — see [`results_e_replication.md`](results_e_replication.md) for the full table.

This also resolves §1's licence question in a way §1 did not anticipate. Item E1, which fits
`HistGradientBoosting` on *both* blocks across 50 partitions, confirms the claim within a model class
— `ecfp` − `desc207` = **+0.0133**, the committed figure being +0.009. But the model choice is worth
two to four times that in the other direction. **The fingerprint advantage is real and it is smaller
than the cost of using the wrong model class to measure it.** Full numbers and two cautions in
[`results_e_replication.md`](results_e_replication.md).

## 4. Leave-one-target-out — the spine transfers to every target it never saw

Each of the six RNA quadruplex targets held **entirely out of the training label**, then evaluated on
its own exclusive hits (compounds that hit it and no other quadruplex) against compounds that hit no
quadruplex at all. `desc+intensive`, EBM, five partitions each, min and max over partitions.

| held out | exclusive positives | n eval | AUROC | min | max |
|---|---|---|---|---|---|
| TERRA | 22 | 18,450 | **0.6913** | 0.6756 | 0.7074 |
| Zika3PrimeUTR | 83 | 18,511 | 0.6848 | 0.6787 | 0.6931 |
| AKTIP | 85 | 18,513 | 0.6776 | 0.6735 | 0.6835 |
| EWSR1 | 138 | 18,566 | 0.6768 | 0.6666 | 0.6938 |
| Zika_NS5 | 73 | 18,501 | 0.6246 | 0.6059 | 0.6424 |
| NRAS | 23 | 18,451 | **0.5928** | 0.5789 | 0.6093 |

**All six are above chance, and four of the six are within 0.03 of the pooled fit's 0.7073.** So the
fold axis is not six target-specific models in a trench coat: a model that has never seen a target's
label still ranks that target's exclusive binders.

Two cautions. **This is a transfer measure, not a strict retention percentage** — the evaluation set
differs from the pooled cell's, so dividing by the pooled AUROC would compare different denominators,
and no retention figure is quoted for this control. And **the two weakest targets are not the two
smallest.** NRAS (0.5928) has 23 exclusive positives and TERRA (0.6913, the best) has 22, so the
spread is not a sample-size artefact; whatever makes NRAS and Zika_NS5 harder is about those targets.
NRAS being hardest here is worth noting beside the benchmark's result that NRAS is the one target
whose real receptor beat all five decoys — the two findings point in opposite directions and neither
is strong enough to reconcile the other.

## 4a. The named terms the model actually used — §1's readable output

One EBM on the full variant, 224 terms, `interactions=0`, so every term is a single readable curve.
Importances: [`tables/s1_ebm_term_importance.csv`](tables/s1_ebm_term_importance.csv); the curves
themselves: [`tables/s1_ebm_curves.csv`](tables/s1_ebm_curves.csv).

| rank | term | importance | |
|---|---|---|---|
| 1 | `VSA_EState4` | 0.1307 | surface area by electrotopological state |
| 2 | `MinAbsEStateIndex` | 0.1134 | smallest absolute E-state index |
| 3 | `BCUT2D_CHGHI` | 0.0912 | charge-weighted Burden eigenvalue, high |
| 4 | `SMR_VSA4` | 0.0876 | surface area by molar refractivity |
| **5** | **`pbf`** | **0.0841** | **plane-of-best-fit — planarity, an intensive term** |
| 6 | `VSA_EState3` | 0.0812 | |
| 7 | `PEOE_VSA7` | 0.0808 | surface area by partial charge |
| 8 | `VSA_EState2` | 0.0703 | |
| 9 | `fr_NH2` | 0.0694 | primary amine count |
| 10 | `PEOE_VSA13` | 0.0647 | |

**Two things fall out of this, and the second one closes a loop with §2.**

**1. Planarity is the one intensive term the model leans on hard.** `pbf` is rank 5 of 224 and the
only intensive term in the top 10. Across the top 50, intensive terms appear 7 times against the 3.8
expected from their share of the feature set (17 of 224) — a ~1.8× over-representation. The rest of
the intensive block sits mid-table: `tpsa_per_heavy` 20th, `largest_fused_frac` 33rd, `spherocity`
42nd, and the remaining shape terms from 43rd to 117th. So the block's primary-cell win is not one
term; it is `pbf` plus a long tail.

**2. The top of the table is charge distribution, which is why §2's electronic terms added nothing.**
Of the top 30 terms, **17 are surface-area-partitioned-by-property descriptors** — 8 `VSA_EState`,
5 `PEOE_VSA`, 2 `SMR_VSA`, 2 `SlogP_VSA` — all of which encode how charge, polarisability or
refractivity is distributed over the molecular surface. That is the same physics GFN2-xTB computes
explicitly, and [`results_s2_xtb.md`](results_s2_xtb.md) found 14 explicit electronic terms add
**−0.002** on top of this block. **The two results agree: the descriptor block's leading terms are
already an electronic description, computed cheaply and in two dimensions.** §2's negative is not
that electronic structure is irrelevant; it is that this block had already captured it.

### The planarity curve, read

`pbf` is the plane-of-best-fit distance: 0 Å is a perfectly flat molecule. Its curve is **monotone
decreasing over the whole range** — Spearman of the curve **−0.923**, 85 % of its 1,021 steps
non-increasing — running from **+0.0897 at pbf = 0** to **−0.0481 at pbf = 1.60 Å**, and crossing
zero at **0.758 Å**. In the model's own terms: flat molecules are scored up, non-flat molecules are
scored down, and the switch is at about three-quarters of an ångström of out-of-plane deviation.

Three other intensive curves, by the direction of their endpoints:

| term | low end | high end | reading |
|---|---|---|---|
| `largest_fused_frac` | −0.307 | **+0.462** | more of the molecule in one fused ring system → scored up |
| `tpsa_per_heavy` | **+0.437** | −0.047 | less polar surface per heavy atom → scored up |
| `rotb_per_heavy` | −0.032 | **+0.218** | **more** rotatable bonds per heavy atom → scored up |

**Two of these three agree with the planarity story and the third contradicts it**, which is reported
rather than dropped: a flat, fused, apolar molecule is what `pbf` and `largest_fused_frac` jointly
favour, and `rotb_per_heavy` favouring flexibility cuts against it. Endpoint values are the least
stable part of an EBM curve, so that third row is the weakest of the four, but it is not nothing and
no single mechanism should be read off a set of curves that disagree.

**These are statements about what the fit used, never about mechanism.** `pbf` ranking fifth is
consistent with planarity mattering for π-stacking on a G-tetrad face and is not evidence for it; no
pairwise terms were fitted, so no interaction can be read off these curves either.

## 5. Provenance

- `[VERIFIED]` every AUROC here was computed in this run; the cell sizes 438/143 and 19,032/604 are
  as built from Phase 2's committed featurisation, which reproduced exactly earlier tonight
  (19,190 complete-case, 19,187 with 3D, 9,693 scaffolds, all 14 per-target hit counts).
- `[VERIFIED]` the intensive block's conformer seed is `0xC0FFEE`, the same one Phase 2's `geom3d`
  block used, so the two are computed off the same geometry.
- `[INFERRED]` the explanation that the primary/variant reversal is the backbone matching removing
  size. Supported by the size-only control going negative on exactly the cell where the reversal
  happens, but a direct test — refitting `desc207` with its size-correlated terms removed — was not
  run.
- **Not claimed:** that shape and planarity are the mechanism of quadruplex recognition. The claim is
  that on a cell where size is matched out, size-normalised shape terms carry more of what remains
  than 207 mostly-size-entangled descriptors do. A mechanism claim would need the within-fold axis,
  which §0 closed.
- **Not claimed:** anything from the per-term curves about binding. They record what this fit used.
