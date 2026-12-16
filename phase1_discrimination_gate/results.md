# Phase 1 results — ROBIN G-quadruplex discrimination gate

Run 2026-12-13. All numbers below are `[VERIFIED]` — computed from the raw ROBIN repository
(`github.com/ky66/ROBIN`, cloned fresh) — unless tagged otherwise. No derived file from the
project owner's own machine was available and none was used.

Phase 1b was run alongside this phase; its results are in
[`../phase1b_cross_fold_offtargets/results.md`](../phase1b_cross_fold_offtargets/results.md).

## 1. What was run

Phase 1 steps 1–6, on raw `SMM_Target_Hits.csv`, `SMM_Zscore_CV.csv` and
`SMM_Sequence_Table_hit_rates.csv`. Expected outcomes and the measurability threshold were
written to `prereg.md` before the first run.

## 2. Columns and row counts confirmed

The project plan carries the 15-target list as `[INFERRED]` and asks for it to be confirmed
against `all_compounds_full.csv`. **That file is derived, is not in this repository and was not
available** (see `../data/README.md`). Confirmation was made instead against the raw
`SMM_Sequence_Table_hit_rates.csv`, filtering `Structure Type == "G-quadruplex"`, and
cross-checked against the per-column hit rates in `SMM_Target_Hits.csv`.

The 15 names in the plan are **correct**, with the two Zika targets named `Zika_NS5` and
`Zika3PrimeUTR`. Column suffix is `_hit`; values are `{0.0, 1.0, NaN}`.

Every per-target hit rate recomputed from `SMM_Target_Hits.csv` reproduces the published rate
in `SMM_Sequence_Table_hit_rates.csv` to the published precision (e.g. KRAS 0.53%, EWSR1 1.19%,
MYCN 0.85%).

| | screened | hits | rate |
|---|---|---|---|
| KRAS | 24,572 | 131 | 0.53% |
| MTOR | 21,110 | 65 | 0.31% |
| MYB | 24,572 | 84 | 0.34% |
| MYC_Pu22 | 24,572 | 67 | 0.27% |
| VEGF | 24,572 | 119 | 0.48% |
| RB1 | 24,572 | 121 | 0.49% |
| BCL2 | 24,572 | 111 | 0.45% |
| CKIT | 24,572 | 84 | 0.34% |
| **MYCN** | **5,756** | 49 | 0.85% |
| NRAS | 21,110 | 105 | 0.50% |
| TERRA | 21,110 | 115 | 0.54% |
| EWSR1 | 24,572 | 292 | 1.19% |
| AKTIP | 24,572 | 223 | 0.91% |
| Zika_NS5 | 24,572 | 170 | 0.69% |
| Zika3PrimeUTR | 22,652 | 185 | 0.82% |

**New data quirk, not in the project plan.** MYCN was screened against only **5,756** compounds. It
alone sets the complete-case set: requiring non-null calls on all 15 leaves **5,756** compounds
(329 with ≥1 G4 hit). Dropping MYCN raises the complete-case set to **19,190** compounds
(759 with ≥1 G4 hit) — a 3.3× gain in positives. Every analysis was therefore run twice. The
14-target run is the powered primary; the 15-target run is reported as a sensitivity check.

## 3. Numbers

No model was fitted in this phase, so no seed ranges apply. Permutation nulls use 1,000 draws.

### 3.1 Hits per compound (14-target primary; panel 2)

| G4 targets hit | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 14 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| compounds | 474 | 132 | 58 | 27 | 24 | 18 | 8 | 4 | 5 | 6 | 1 | 1 | 1 |

- 759 of 19,190 complete-case compounds hit ≥1 quadruplex; **758 (99.87%)** hit a strict subset.
  Pre-stated expectation E1 was >95%: met, and as pre-registered this number is nearly
  uninformative on its own.
- Mean quadruplexes hit, given ≥1: **1.95**. 62.4% of binders hit exactly one.

### 3.2 Pairwise overlap

| statistic | 14 targets (91 pairs) | 15 targets (105 pairs) |
|---|---|---|
| median Jaccard | **0.107** (0.010–0.413) | 0.112 (0.011–0.448) |
| median O/E vs marginal independence | **32.6** (4.3–153.6) | 28.4 (2.9–170.1) |
| median O/E vs curveball null (both margins preserved) | **0.93** (0.11–3.21) | 0.96 (0.10–3.55) |
| pairs differing from curveball null, q<0.05 (BH) | **54 / 91 (59%)** | 31 / 105 (30%) |
| pairs differing from the spec's row-shuffle null, q<0.05 | 38 / 91 | 31 / 105 |

Pre-stated E2 (median O/E 5–30 against independence) and E3 (median Jaccard < 0.35) both held.

### 3.3 Backbone versus fold (step 5)

Compounds classified by which backbones they hit, against the curveball null:

| 14-target primary | observed | null mean (95% CI) | O/E | p |
|---|---|---|---|---|
| DNA quadruplexes only | 155 | 185.2 (169–200) | 0.84 | 0.002 |
| RNA quadruplexes only | 441 | 370.0 (356–384) | 1.19 | 0.002 |
| both backbones | **163** | 203.8 (191–216) | **0.80** | **0.002** |

Pair strata, median O/E against the curveball null: DNA–DNA **1.63**, RNA–RNA 0.77,
DNA–RNA **0.72**. Pre-stated E4 (within-backbone > cross-backbone) held for DNA–DNA; RNA–RNA
did not separate from cross-backbone pairs.

> **Correction, 2026-12-16 — AKTIP was labelled DNA in part of the 14-target run.**
> `scripts/phase1_overlap.py` hard-coded the DNA/RNA block boundary as index 9. That is right for
> all 15 targets, but with MYCN excluded the boundary is 8, so index 8 — **AKTIP**, the first RNA
> target alphabetically — was labelled DNA. The guard on line 28 was written
> `assert EXCL or (...)`, so it was skipped in exactly the run that needed it. Fixed: the
> boundary is now `NDNA = len(dna)` throughout, and the assert checks membership against the raw
> sequence table whether or not anything is excluded.
>
> **What was wrong:** the `type` column of `phase1_pair_table_noMYCN.csv` (13 of 91 pairs, all
> involving AKTIP) and the `strata`, `backbone_observed` and `backbone_null_mean` blocks of
> `phase1_summary_noMYCN.json`. Both files are regenerated.
>
> **What was not:** every number in this file. The backbone headline above, the block-restricted
> result below and the curveball strata all come from `phase1_backbone_null.py` and
> `phase1_curveball_panels.py`, which compute the boundary as `len(dna)` and were always correct
> — which is why their 28/15/43 pair counts are right. The all-15 tables are byte-identical after
> the fix, because the bug could only bite when a target was excluded. The Jaccard, O/E and
> hits-per-compound matrices are byte-identical too: the labels were wrong, never the values.
> Phase 2 is unaffected; it reads the backbone from the sequence table directly.
>
> Confirmation that the fix is right: `phase1_summary_noMYCN.json`'s `backbone_observed` now
> reads 155 / 441 / 163, exactly matching `phase1_backbone_summary_noMYCN.json`, computed
> independently. Before the fix it read 240 / 342 / 177 and the two disagreed.

**Residual fold-level structure, backbone held fixed.** A block-restricted curveball preserving
each compound's DNA-hit count *and* RNA-hit count separately, plus all target margins, still
leaves **17 of 43** within-backbone pairs differing at q<0.05 (13/28 DNA–DNA, 4/15 RNA–RNA),
median O/E 1.04, range 0.36–3.21. Strongest surviving pairs: NRAS–TERRA O/E 2.54, BCL2–CKIT
2.46, MYB–VEGF 2.08, KRAS–VEGF 1.87 (all q<0.05).

### 3.4 Sufficiency gate

Floor: 50 compounds per pair that hit one member and not the other.

| 14-target primary | |
|---|---|
| pairs clearing 50 (XOR count) | **91 / 91** |
| pairs with ≥25 in *each* direction | **91 / 91** |
| median smaller direction | 55 (min 25) |
| pooled discriminating compounds | **758** |

15-target sensitivity: 73/105 pairs clear 50; only 39/105 have ≥25 in each direction; pooled 329.

**Gate verdict: PASSED** in the powered 14-target form, on both pre-stated criteria
(median Jaccard 0.107 < 0.50; null rejected for 59% of pairs, a majority). In the 15-target
form criterion 1 fails on the majority clause (30% of pairs), which is a power effect of MYCN's
5,756-compound screening depth, not a different biological answer.

## 4. What these mean for the project's claim

- **Discrimination between quadruplexes exists and is measurable.** 759 compounds hit at least
  one of 14 quadruplexes and 758 of them hit a strict subset; median pairwise Jaccard is 0.107,
  so any two quadruplexes share about a tenth of their binders. Pillar 1 survives Phase 1.
- **There are enough discriminating compounds to model.** Every one of the 91 pairs clears the
  50-compound floor with ≥25 in each direction. Phases 2–4b are powered without pooling.
- **The sugar backbone separates binders more cleanly than any individual quadruplex pair
  does.** Compounds that bind both a DNA and an RNA quadruplex are 20% rarer than a
  both-margins-preserving null allows (163 against 203.8, p=0.002), and the single largest
  block in the overlap matrix is DNA–DNA enrichment (median O/E 1.63) against DNA–RNA depletion
  (0.72). This is the plan's outcome 3 and it reshapes the central hypothesis: the loop-and-groove
  account now has to be stated against a backbone effect that is larger than it.
- **Fold-level discrimination is not merely the backbone effect.** With backbone and all margins
  held fixed, 17 of 43 within-backbone pairs still deviate from the null. Something
  quadruplex-specific remains for Phase 2 onward to predict.
## 5. Contradicting the plan — reported unsoftened

1. **The large observed/expected overlap enrichment is an artifact of compound-level
   promiscuity, not of shared quadruplex recognition.** Against marginal independence the
   median pair sits at O/E 32.6. Against a null that preserves both compound hit counts and
   target hit counts, the median pair sits at **0.93** — at or below chance. Any statement that
   quadruplex binders co-bind other quadruplexes far more than chance is wrong as usually
   framed: the excess is entirely explained by a small promiscuous subpopulation (14 compounds
   hit 9 or more of 14). The number 32.6 should not appear in the write-up without the 0.93
   beside it.
2. **MYCN behaves unlike every other quadruplex and the reason may be technical.** In the
   15-target run MYCN is depleted against essentially every partner (CKIT–MYCN O/E 0.12,
   MYCN–VEGF 0.17, MYCN–NRAS 0.15; all q<0.05) and supplies 8 of the 10 most depleted pairs.
   MYCN is also the only target screened on a 5,756-compound subset. An apparently unique
   target that is also the only one from a distinct screening batch is a confound; MYCN's
   selectivity should not be reported as a biological finding until the batch explanation is
   excluded.
## 6. Scripts and how to re-run

All scripts read the raw ROBIN repository through a path argument and run under `python3 -I`.
Permutation nulls use 1,000 draws with `numpy.random.default_rng(0)`, so these numbers
reproduce exactly.

```
prereg.md                            pre-registration, written before any run
scripts/phase1_overlap.py            steps 1-6: Jaccard, O/E, row-shuffle null,
                                     hits/compound, strata, sufficiency
scripts/phase1_curveball_panels.py   curveball (both-margins) null + panels 1 and 2
scripts/phase1_backbone_null.py      step 5: backbone segregation p-values,
                                     block-restricted null
```

From the repository root, after `git clone https://github.com/ky66/ROBIN.git data/ROBIN`
(arguments 3 and 4 are an exclude list and a filename suffix):

```bash
D=data/ROBIN; O=phase1_discrimination_gate

# 14-target primary (MYCN dropped; complete-case set 19,190 compounds)
OMP_NUM_THREADS=8 python3 -I $O/scripts/phase1_overlap.py          $D $O/tables MYCN _noMYCN
OMP_NUM_THREADS=8 python3 -I $O/scripts/phase1_curveball_panels.py $D $O/tables MYCN _noMYCN
OMP_NUM_THREADS=8 python3 -I $O/scripts/phase1_backbone_null.py    $D $O/tables MYCN _noMYCN

# 15-target sensitivity check (MYCN included; complete-case set 5,756 compounds)
OMP_NUM_THREADS=8 python3 -I $O/scripts/phase1_overlap.py          $D $O/tables
OMP_NUM_THREADS=8 python3 -I $O/scripts/phase1_curveball_panels.py $D $O/tables
OMP_NUM_THREADS=8 python3 -I $O/scripts/phase1_backbone_null.py    $D $O/tables
```

`phase1_curveball_panels.py` writes its PNGs to the out-dir it is given; pass `$O/panels` on a
figures-only re-run, or move them afterwards. `_noMYCN` files in `tables/` and `panels/` are
the 14-target primary analysis.
