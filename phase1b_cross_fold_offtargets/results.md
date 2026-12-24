# Phase 1b results — cross-fold off-targets and the two selectivity axes

Run alongside Phase 1 on 2026-12-13. All numbers are `[VERIFIED]` — computed from the raw
ROBIN repository (`github.com/ky66/ROBIN`, cloned fresh) by `phase1b_axes.py` — unless tagged
otherwise. No derived file from the project owner's own machine was available and none was used.

Phase 1's own results, including the discrimination gate, are in
[`../phase1_discrimination_gate/results.md`](../phase1_discrimination_gate/results.md). The two
phases were run and interpreted together, so read that file as well.

## 1. What was run

Phase 1b steps 1–4, on raw `SMM_Target_Hits.csv`, `SMM_Zscore_CV.csv` and
`SMM_Sequence_Table_hit_rates.csv`. Rates are computed over screened targets only (never counts
across rows), and `_CV_treated` infinities are handled as the script documents.

## 2. The two axes

996 quadruplex binders (≥1 G4 hit over screened targets).

- **Off-target rate on the 21 non-G4 targets:** mean **4.83%** for quadruplex binders against
  **0.37%** for non-binders — a **13×** elevation. But **62.3%** of quadruplex binders hit
  **zero** non-G4 targets.
- **Fold selectivity index** (G4 hit fraction − non-G4 hit fraction): median **+0.071**,
  positive for **90.2%** of binders, 5th–95th percentile −0.029 to +0.287.
- **Within-fold selectivity** (Gini over the 15 `_Z_final`, clipped at zero): median **0.691**
  for binders against 0.622 for non-binders.
- **Spearman correlation between the two axes: −0.263.**

Panel: `panel3_two_axes.png`. Per-compound table: `phase1b_compound_axes.csv`. Summary:
`phase1b_summary.json`.

## 3. Known quadruplex ligands in the library

Maximum Tanimoto to any library compound (desalted, Morgan r=2, 2048 bits):

| ligand | max Tanimoto | |
|---|---|---|
| RHPS4 | 0.400 | at the threshold |
| BRACO-19 | **0.358** | fails |
| pyridostatin | 0.328 | fails |
| quarfloxin | 0.320 | fails |
| TMPyP4 | 0.238 | fails |
| berberine | 0.635 | passes |
| mitoxantrone | **1.000** | in the library (ID NCGC00015693-08), **zero G4 hits**, fold selectivity −0.10 |

BRACO-19, pyridostatin, TMPyP4 and quarfloxin all **fail the ≥0.4 applicability-domain gate**,
so none can be marked on the axes plot and no model prediction for them would be admissible.
Panel 3 therefore carries no annotated reference ligand.

Telomestatin and phen-DC3 were not tested — no reliable SMILES on hand. Worth adding.

> **Correction, 2026-12-23. This table is superseded. Use
> [`phase5b_external_validation/tables/phase5b_ligand_domain.csv`](../phase5b_external_validation/tables/phase5b_ligand_domain.csv),
> which commits a structure, an accession and a settings record for every row.**
>
> Phase 5b recomputed these against the full 24,572-compound library and **four of the six
> do not reproduce**:
>
> | ligand | here | Phase 5b, parent | Phase 5b, as deposited |
> |---|---|---|---|
> | mitoxantrone | 1.000, in library | **1.000, in library** | 1.000 |
> | pyridostatin | 0.328 | 0.364 | **0.328** |
> | BRACO-19 | 0.358 | 0.413 | 0.406 |
> | RHPS4 | 0.400 | 0.236 | 0.238 |
> | TMPyP4 | 0.238 | 0.189 | 0.189 |
> | berberine | 0.635, passes | **1.000, in library** | 1.000 |
>
> **Berberine is the clearest error.** It is in the ROBIN library outright, as
> `NCGC00016526-11`, so any correct berberine structure returns 1.000. Searching for a setting
> that yields 0.635 found none: six salt forms (chloride, chloride hydrate and dihydrate,
> sulfate, hemisulfate) return 0.885 to 0.979, and Morgan radius 1, 2 and 3 at 1,024, 2,048 and
> 4,096 bits, FCFP and MACCS all return 1.000 for the free cation. The 0.635 is therefore not a
> convention difference; it came from a different molecule.
>
> **No single convention reconciles the rest either.** Pyridostatin's 0.328 is reproduced
> exactly by the as-deposited trifluoroacetate, which would suggest salts were left on, except
> that this table's own header says *desalted* and the other four values match neither
> convention. The differences are therefore structure-level and cannot be localised, because
> the structures behind this table were never committed. Nothing here is restated as fact.

## 4. What this means

- **Core stacking buys partial, not complete, fold selectivity.** 90% of quadruplex binders have
  a positive fold selectivity index and 62% hit no hairpin, pseudoknot, junction or triple helix
  at all; but as a population their non-G4 hit rate is 13× that of non-binders.

## 5. Reported unsoftened

1. **The two selectivity axes are not independent.** The plan posits independence; the measured
   Spearman correlation is **−0.263**, so compounds that are more fold-selective are modestly
   *less* able to tell one quadruplex from another. Weak, but in the direction that argues
   against a clean two-axis separation.
2. **The library contains essentially no validated G-quadruplex ligand.** Step 4 asks for the
   known ligands to be marked on the plot; they cannot be, and Phase 5b's external validation
   cannot lean on in-library reference ligands.

## 6. Reproducing

```bash
OMP_NUM_THREADS=8 python3 -I phase1b_cross_fold_offtargets/phase1b_axes.py \
    data/ROBIN phase1b_cross_fold_offtargets
```

`phase1b_compound_axes.csv` (~2.3 MB) is committed so the panel can be redrawn without
re-running the screen-wide pass. Seed is fixed in the script.
