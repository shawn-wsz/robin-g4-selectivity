# Results — plan v5 §2, the GFN2-xTB electronic bet

**Run 2026-12-23. Pre-registered in [`prereg_s2_xtb.md`](prereg_s2_xtb.md), committed before any fit
on these descriptors existed.**

## Verdict

**The bet is lost on its own pre-registered terms.** The weak bar passes, the bet proper fails, and
the size control fails the same way. Per the declared failure branch this is reported as a measured
negative: *electronic structure computed at the GFN2 level adds nothing to the 2D descriptor block
on the fold task*, and no later phase re-opens it with a larger basis.

| test | F-RNA-vs-silent | F-RNA-primary | verdict |
|---|---|---|---|
| **Bar 1** — electronic beats `geom3d` | **+0.0602** (sd 0.0133) | **+0.0477** (sd 0.0309) | **PASS** both cells |
| **Bar 2** — the bet: `desc+intensive+elec` beats `desc+intensive` | −0.0021 (sd 0.0065) | −0.0079 (sd 0.0130) | **FAIL** both cells |
| size control — intensive electronic terms only | −0.0014 (sd 0.0051) | −0.0091 (sd 0.0097) | **FAIL** both cells |

Paired differences across 10 random scaffold partitions; `GroupKFold(5)` on Bemis–Murcko scaffold,
`HistGradientBoostingClassifier`, `early_stopping=False` so each fit is deterministic. The error bar
is the partition-to-partition sd of the paired difference, per §0 Amendment 1 — not a seed range.

## The cells `[VERIFIED]`

### `F-RNA-vs-silent` (n = 18,936 with xTB, 601 positives)

| block | features | mean AUROC | min | max |
|---|---|---|---|---|
| `geom3d` | 12 | 0.5319 | 0.5245 | 0.5474 |
| **`electronic`** | 14 | **0.5920** | 0.5735 | 0.6076 |
| `electronic_intensive` | 8 | 0.5770 | 0.5617 | 0.5926 |
| `desc+intensive` | 224 | **0.6903** | 0.6665 | 0.7041 |
| `desc+intensive+elec` | 238 | 0.6882 | 0.6667 | 0.7016 |
| `desc+intensive+elec_int` | 232 | 0.6889 | 0.6727 | 0.7055 |

### `F-RNA-primary` (n = 434 with xTB, 142 positives)

| block | features | mean AUROC | min | max |
|---|---|---|---|---|
| `geom3d` | 12 | 0.5518 | 0.5199 | 0.5829 |
| **`electronic`** | 14 | **0.5995** | 0.5782 | 0.6326 |
| `electronic_intensive` | 8 | 0.5940 | 0.5680 | 0.6104 |
| `desc+intensive` | 224 | **0.6488** | 0.6169 | 0.6678 |
| `desc+intensive+elec` | 238 | 0.6408 | 0.6164 | 0.6583 |
| `desc+intensive+elec_int` | 232 | 0.6397 | 0.6181 | 0.6633 |

Per-cell numbers: [`tables/s2_xtb_cells.csv`](tables/s2_xtb_cells.csv), 120 rows.

## What the two results mean together

The two bars disagree in a way worth stating precisely, because only reading them together gives the
right conclusion.

**Bar 1 says the terms are not noise.** Fourteen electronic descriptors on one conformer reach 0.592
and 0.600 where the 12-term geometric block on *the same conformer* reaches 0.532 and 0.552. Same
molecule, same ETKDG seed `0xC0FFEE`, same folds — the only difference is what is measured off the
geometry. So electronic structure does carry more fold-axis signal than shape does, which is the
thing the bet was actually about and which plan v5 §2 wanted tested. On its own that is a real, if
modest, finding: **the 3-D geometry block's weakness was not a 3-D-information problem, it was a
geometric-descriptor problem.**

**Bar 2 says the signal is already in the 2D block.** Adding those same 14 terms to 224 descriptors
moves nothing: −0.002 on the 19k cell against a partition sd of 0.0065, −0.008 on the 438-row cell
against 0.0130. Both differences are inside one sd of zero and both point the wrong way. Fourteen
extra columns on a boosting machine cost a little variance and buy nothing, which is what a
redundant block looks like.

**The size control rules out the one way a win could have been fake, and it was not needed.** Had
the block won, `alpha_au` would have been the first suspect, since polarizability scales nearly
linearly with electron count. Dropping every extensive electronic term leaves `electronic_intensive`
at 0.577 / 0.594 — only 0.015 and 0.006 below the full 14-term block. So the electronic block is
**not** mostly a size proxy: its Bar-1 win survives the intensive-only restriction almost intact.
That makes the Bar-2 failure the more interesting of the two. The terms are genuinely electronic and
genuinely informative, and the descriptor block still already knows what they know.

This is the same shape as Phase 4's result by a different route. There, 45 extensive terms failed
because heavy-atom count reproduced them. Here 14 mostly-intensive terms fail *despite* not being
heavy-atom count. The common factor is the ceiling, and the ceiling is the label: a one-bit call
on a microarray fluorescence Z-score, which §0 showed carries roughly 23 % single-replicate
artefacts at `CV > 130` before filtering. A redundancy result at ~0.69 AUROC is what a
well-specified descriptor set hitting a noisy label looks like, and no Hamiltonian fixes that.

## Provenance and what to distrust

- `[VERIFIED]` every AUROC in this file was computed in this run from `data/cache/s2_xtb.npz`.
- `[VERIFIED]` 19,091 of 19,190 compounds converged (99.48 %). The 99 failures are dropped
  listwise, which is why n is 18,936 rather than 19,035 and 434 rather than 438. The dropped rows
  are a 0.52 % slice and the base rates move by less than 0.001, so this is not a selection effect.
- `[VERIFIED]` `geom3d` here (0.5319 on the variant) is close to Phase 2's committed 0.5365 but not
  identical, because 99 rows are missing and the partitions are 10 random ones rather than Phase 2's
  single `GroupKFold`. The primary cell's 0.5518 against Phase 2's committed 0.597 is the same
  partition-sensitivity effect §0 Amendment 1 documented, not a reproduction failure.
- `[INFERRED]` the claim that the ceiling is the label rather than the method. Supported by §0's
  artefact measurement and by two independent descriptor classes failing the same way, but not
  directly tested.
- **Not claimed:** that electronic structure is irrelevant to G-quadruplex recognition. The claim is
  narrower — that these 14 GFN2-level terms add nothing *to this descriptor block* on *this label*.
  A better label, or a within-fold target, could change that, and the within-fold arm has not been
  tested with these terms.

## Cost

GFN2-xTB single points on 19,190 compounds: **443 s wall** on 16 threads (xtb 6.7.1, 1 thread per
worker, 500-compound shards with resume). Evaluation: 327 s. The bet was cheap to settle, which is
the argument for having declared it rather than skipping it.
