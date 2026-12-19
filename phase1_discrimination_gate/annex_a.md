# Annex A — Verifying G-quadruplex discrimination

Report-ready summary of Phase 1 and Phase 1b. Every number is `[VERIFIED]` — computed from the
raw ROBIN repository by the scripts in `scripts/` and `../phase1b_cross_fold_offtargets/` —
unless tagged otherwise. Full working in [`results.md`](results.md) and
[`../phase1b_cross_fold_offtargets/results.md`](../phase1b_cross_fold_offtargets/results.md).

**For the main body:** `panels/panel1_overlap_matrix_noMYCN.png` — the 14 × 14 observed/expected
overlap matrix with the DNA and RNA blocks boxed. It carries the gate result and the backbone
finding in one picture. It must appear beside its marginal-independence counterpart or not at
all (see the O/E caveat below).

## A.1 What the phase had to settle

- One gate question: **do small molecules already distinguish one G-quadruplex from another,
  and are there enough discriminating compounds to train a model on?** A negative answer would
  have changed the project's shape, so nothing downstream was built until it was settled.
- Pre-registered in `prereg.md` before any analysis ran: the expected strict-subset fraction,
  the expected overlap statistics, and the threshold for calling discrimination measurable.

## A.2 Data and method

- **Source.** ROBIN, a published small-molecule microarray screen: 24,572 compounds against 36
  nucleic-acid targets, ~1.6 M measurements (`github.com/ky66/ROBIN`, MIT-licensed). We did not
  generate it. Raw files only; no derived file was used.
- **Targets.** The 15 G-quadruplexes, confirmed against
  `SMM_Sequence_Table_hit_rates.csv`: 9 DNA (BCL2, CKIT, KRAS, MTOR, MYB, MYCN, MYC_Pu22, RB1,
  VEGF) and 6 RNA (AKTIP, EWSR1, NRAS, TERRA, Zika3PrimeUTR, Zika_NS5).
- **A coverage confound found here, not in the published description.** **MYCN was screened on
  only 5,756 compounds** against 21,110–24,572 for every other target. It alone caps the
  complete-case set, so the **14-target set is the powered primary analysis** (19,190 compounds
  with a call on all 14, 759 of them hitting at least one) and the 15-target run is reported as
  a sensitivity check. Every analysis was run both ways.
- **Coverage is ragged throughout**: a blank means *not tested*, not *does not bind*, so every
  rate is computed over screened targets only and never as a row sum.
- **Three nulls, not one.** Pairwise overlap was tested against (i) marginal independence,
  (ii) a degree-preserving row shuffle, and (iii) a **curveball null that preserves both each
  compound's hit count and each target's hit count**, 1,000 draws. Benjamini–Hochberg across
  pairs.
- **Phase 1b** measured two selectivity axes per compound over screened targets only: a fold
  index (quadruplex hit fraction minus non-quadruplex hit fraction) and a within-fold index
  (Gini over the 15 quadruplex Z-scores, clipped at zero).

## A.3 Findings

- **Discrimination exists and is measurable.** 759 of 19,190 complete-case compounds hit at
  least one quadruplex; **758 (99.9%) hit a strict subset**. Median compound hits 1.95
  quadruplexes; 62.4% hit exactly one. Median pairwise Jaccard of hit sets is **0.107**, so two
  quadruplexes share about a tenth of their binders.
- **The gate passed.** All **91 of 91** target pairs clear the pre-registered floor of 50
  compounds that hit one member and not the other, with **≥25 in each direction** (median
  smaller direction 55). The prediction arm is powered without pooling.
- **The apparent co-binding enrichment is promiscuity, not shared recognition — the single most
  important caveat in the project.** Median pairwise observed/expected overlap is **32.6**
  against marginal independence but **0.93** against the curveball null that holds both margins
  fixed. The excess is a small promiscuous subpopulation (14 compounds hit 9 or more of 14).
  **32.6 must never be quoted without 0.93 beside it**, in the report or on the board.
- **The DNA/RNA backbone separates binders more cleanly than any individual pair does.**
  Compounds binding both a DNA and an RNA quadruplex are 20% rarer than the both-margins null
  allows (163 observed against 203.8, p = 0.002). Pair strata, median O/E against that null:
  DNA–DNA 1.63, RNA–RNA 0.77, DNA–RNA 0.72.
- **Fold-level structure survives the backbone.** With a block-restricted curveball holding each
  compound's DNA- and RNA-hit counts *and* every target margin fixed, **17 of 43** within-backbone
  pairs still deviate at q < 0.05. Something quadruplex-specific remains to be explained.
- **Phase 1b — core stacking buys partial, not complete, fold selectivity.** Quadruplex binders
  hit the 21 non-G4 targets at **4.83%** against **0.37%** for non-binders, a 13× elevation; yet
  **62.3%** of them hit no hairpin, pseudoknot, junction or triple helix at all. The fold index
  is positive for **90.2%** of binders.
- **The two selectivity axes are not independent**, as the project's framing assumed: Spearman
  **−0.263**. More fold-selective compounds are modestly *less* able to tell one quadruplex from
  another.
- **The library holds no validated G4 ligand inside the applicability domain.** Maximum Tanimoto
  to any library compound (desalted, Morgan r = 2, 2048 bits): BRACO-19 **0.358**, pyridostatin
  0.328, TMPyP4 0.238, quarfloxin 0.320, RHPS4 0.400, berberine 0.635. All but berberine fail
  the project's 0.4 gate, so no in-library reference ligand can anchor a prediction and none can
  be marked on the Phase 1b axes plot.

## A.4 What Phase 1 does not establish

- It shows that discrimination exists; it says nothing about **why**. No structural or
  mechanistic claim is made or supported here.
- MYCN's apparent uniqueness in the 15-target run is confounded with its screening depth and is
  **not** reported as biology.
- The analysis is of one screen by one group with one construct per gene. ROBIN contains no RNA
  form of KRAS or MYC — the only KRAS and MYC quadruplexes in the panel are DNA promoter
  constructs.

## A.5 Figures and files

| | |
|---|---|
| `panels/panel1_overlap_matrix_noMYCN.png` | 14 × 14 overlap matrix, DNA and RNA blocked — **main-body candidate** |
| `panels/panel2_hits_per_compound_noMYCN.png` | distribution of quadruplexes hit per compound |
| `../phase1b_cross_fold_offtargets/panel3_two_axes.png` | the two selectivity axes per compound |
| `tables/`, `../phase1b_cross_fold_offtargets/` | pair table, Jaccard and O/E matrices, curveball and block-restricted nulls, per-compound axes |
| `scripts/` | four re-runnable scripts, invocation lines in `results.md` §6 |
