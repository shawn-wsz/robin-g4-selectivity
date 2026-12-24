# Plan v5 §0 — the ΔZ refit: result

Run 2026-12-23 under [`prereg_s0_deltaZ.md`](prereg_s0_deltaZ.md) and its Amendment 1, both
committed before the continuous arm was fitted. 729 cells, no errors. Tables:
[`s0_deltaZ_cells.csv`](tables/s0_deltaZ_cells.csv),
[`s0_pair_summary.csv`](tables/s0_pair_summary.csv),
[`s0_deltaZ_summary.md`](tables/s0_deltaZ_summary.md).

## The verdict, by the rule fixed in advance

**ΔZ does not open. The binary stands.** `[VERIFIED]`

That is plan v5 §0's declared failure branch, and §0 says what it converts: the 0.522 within-fold
bound stops being a possible artefact of the field's thresholding convention and becomes a
measurement. It is not a null to be re-run until it moves.

But the two axes fail differently, and the difference is the result.

## 1. Fold axis — the continuous target is worse, decisively

| cell | rep | AUROC binary | AUROC ΔZ | paired diff | sd | verdict |
|---|---|---|---|---|---|---|
| F-RNA-primary (n = 438) | desc | 0.6503 | 0.5563 | **−0.0940** | 0.0312 | ΔZ loses |
| F-RNA-primary | ecfp | 0.6587 | 0.5691 | **−0.0896** | 0.0157 | ΔZ loses |
| F-RNA-vs-silent (n = 19,035) | desc | 0.6918 | 0.5155 | **−0.1763** | 0.0118 | ΔZ loses |
| F-RNA-vs-silent | ecfp | 0.6986 | 0.5454 | **−0.1532** | 0.0113 | ΔZ loses |

Paired across 20 (10 for the large cell) random scaffold partitions, identical rows, folds,
features and estimator family — only the training label differs. The paired standard deviations
are 0.011 to 0.031 against losses of 0.09 to 0.18, so these are not seed or partition noise. The
secondary, as-pre-registered seed bar agrees on every cell.

**Why, and this is the part worth keeping.** The continuous target is *more* informative about the
label than the binary is, not less: scored directly as a ranker, `dz_fold` reaches AUROC 0.9004 on
the primary cell and 0.8157 on the variant. It is nonetheless a worse thing to train on, because
most of its extra resolution is measurement noise rather than extra biology.

The sensitivity arms localise it to the aggregation. `max` is the exact continuous analogue of the
binary's OR over targets, and it is also an extreme-value statistic: among label-negative
compounds the standard deviation of the max-difference is **1.682**, against **0.352** for the
mean-difference — **4.8× the noise**, injected precisely into the compounds that have no real
signal anywhere. Accordingly `mean` loses only 0.0182 where `max` loses 0.0940.

| variant (F-RNA-primary, desc) | paired diff |
|---|---|
| filtered, mean | −0.0182 |
| filtered, rank-transformed | −0.0250 |
| raw Z, max | −0.0889 |
| filtered, max (primary) | −0.0940 |

So **ROBIN's threshold is doing denoising work, not only coarsening.** Plan v5 §0's premise — that
thresholding threw information away — is at best half right on the fold axis: it threw away
resolution that was mostly noise. Note also that the replicate filter of prereg §1.2 changes little
here (−0.0889 raw against −0.0940 filtered); the aggregation, not the filter, is what matters on
this axis.

## 2. Within-fold axis — ΔZ is consistently ahead, and still does not clear the bar

The plan's premise about *n* is confirmed: against 66 to 284 discordant compounds per pair, the
continuous arm trains on **10,433 to 13,015** — 50× to 130× more rows.

| stratum | pairs | median AUROC binary | median AUROC ΔZ | median gain | bar | verdict |
|---|---|---|---|---|---|---|
| **RNA–RNA (primary, Amendment 1)** | 15 | 0.5609 | 0.5811 | **+0.0202** | 0.0576 | does not clear |
| DNA–RNA (secondary) | 48 | 0.5711 | 0.6228 | +0.0476 | 0.0898 | does not clear |
| DNA–DNA (secondary) | 28 | 0.5139 | 0.5509 | +0.0458 | 0.1083 | does not clear |

ΔZ improves the median in **every** stratum and on **61 of 91** pairs, but by less than the
pre-registered bar — the median per-pair spread of the binary arm across partitions — in all three.
By the rule fixed in advance, that is a failure to open, and it is reported as one.

### 2.1 The gain is not regression toward 0.5

The obvious objection is that ΔZ merely shrinks every pair toward chance, which would flatter it
wherever the binary sits below 0.5. **It does not.** `[VERIFIED]`

- Mean distance from 0.5: binary **0.0674**, ΔZ **0.0956**. The continuous arm's AUROCs are
  **42 % further** from chance, not closer. A shrinkage artefact predicts the opposite.
- Restricted to the 74 pairs where the binary is **above** chance, ΔZ is still ahead on 54, median
  gain **+0.0319**, Wilcoxon p < 1 × 10⁻⁴.

### 2.2 Where the gain lives, which is the honest qualification

| binary AUROC band | pairs | median gain | ΔZ ahead |
|---|---|---|---|
| ≤ 0.50 | 17 | **+0.1019** | 17 / 17 |
| 0.50 – 0.55 | 30 | +0.0517 | 25 / 30 |
| 0.55 – 0.60 | 23 | +0.0433 | 20 / 23 |
| **> 0.60** | 21 | **−0.0075** | 9 / 21 |

Spearman(binary AUROC, gain) = **−0.562**, p = 6.9 × 10⁻⁹. The continuous label rescues the pairs
the binary handles worst — every one of the 17 below-chance pairs — and adds nothing where the
binary already works. That is a real and bounded statement, and it is not the headline §0 was
hoping for.

### 2.3 Amendment 2 — the named genes

KRAS and MYC_Pu22 appear in 25 pairs. ΔZ is ahead on **23 of 25**, including every pair where the
binary is below chance: KRAS|MTOR 0.3787 → 0.5707 (**+0.1920**), CKIT|MYC_Pu22 0.3913 → 0.5492
(+0.1579), KRAS|RB1 0.4074 → 0.4824 (+0.0749), KRAS|MYC_Pu22 0.4416 → 0.5157 (+0.0741). Best
overall: KRAS|NRAS at 0.7154 against the binary's 0.6137. Both losses are KRAS or MYC pairs where
the binary was already strong — BCL2|KRAS 0.6244 → 0.5287, MYB|MYC_Pu22 0.5213 → 0.4356 — which is
the §2.2 pattern again.

## 3. What this scopes

§0 was specified as the item that reorders the project. It has, but not in the direction it was
pointed:

- **The headline does not become "selectivity between individual quadruplexes is predictable and
  thresholding hid it."** The bar was set before the fit and is not met.
- **The fold axis is settled against the continuous label**, with a mechanism, so no later phase
  should re-open it. Anything downstream that wants a continuous fold target should use `mean`, not
  `max`, and should expect to lose ~0.02 rather than ~0.09.
- **The within-fold axis keeps a modest, directional, well-powered improvement** that survives the
  regression-to-the-mean control and is concentrated on the sub-chance pairs. It is reportable as
  *the discordant-pair binary is the weakest part of the within-fold design, and roughly half of
  the DNA–DNA sub-chance result is an artefact of it* — which is a correction to one of the
  project's four headline findings, and belongs in the write-up as such.
- **The 0.522 bound stands as a measurement.**

## 4. Reproduce

```
OMP_NUM_THREADS=1 python3 -I rerun_2026-12-23/scripts/s0_deltaZ.py data/ROBIN data/cache \
    rerun_2026-12-23/tables 14 both
python3 -I rerun_2026-12-23/scripts/s0_summarise.py rerun_2026-12-23/tables
```

Provenance: every number above is `[VERIFIED]` on this machine from the raw ROBIN repository and
the Phase 2 feature cache, which reproduces Phase 2's committed featurisation log exactly.
