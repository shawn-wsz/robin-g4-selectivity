# Annex B — Ligand-only baselines

Report-ready summary of Phase 2. Every number is `[VERIFIED]` — computed in-session from the raw
ROBIN repository by the scripts in `scripts/`. Full working in [`results.md`](results.md); the
pre-registration written before any model was fitted is in [`prereg.md`](prereg.md); the metric
rules this annex follows are in [`panels_v2_spec.md`](panels_v2_spec.md).

**Reporting rule used throughout.** A ranking number is given as **AUPRC with its base rate**, or
as a **lift over that base rate**, with **AUROC beside it** — never AUROC alone, and never AUPRC
without its base rate. AUROC is prevalence-invariant, so ROBIN's imbalance does not bias it, but
at a 4% base rate it flatters: 0.672 AUROC is a top-decile precision of 0.124.

**For the main body:** `panels/panel7_fold_task_pr_v2.png` — the out-of-fold precision–recall
curves for the two fold tasks, each with its own base rate drawn in. It is the one picture that
says what the ligand-only model actually buys, in units a reader can act on, and it makes the
fold/within-fold gap that Phase 4b must beat legible without a second figure.

## B.1 What the phase had to settle

- **One question: how much of G-quadruplex selectivity is already in the ligand alone?** Phase 2
  deliberately uses **no target information of any kind**. Whatever it reaches is the floor that
  a structure-aware model (Phase 4b) must beat to have shown that structure matters.
- Three ranking tasks, all pre-registered with expected outcomes E1–E5 **before** any model was
  fitted (commit `f0f3abb`):
  - **Fold task** — does a compound bind a quadruplex at all?
  - **Within-fold, per target** — among quadruplex binders, which bind *this* target?
  - **Within-fold, per pair** — for each of the 91 target pairs, rank the compounds that hit one
    and not the other.
- A pre-registered decision threshold: within-fold discrimination counts as **present** only if
  the median per-pair score clears 0.60 and a majority of pairs clear the permuted null.

## B.2 Data and method

- **Same complete-case set as Phase 1**: 19,190 compounds with a call on all 14 powered
  quadruplex targets, 759 of them binding at least one, 9,693 Murcko scaffolds. MYCN excluded for
  screening depth (Annex A).
- **Four ligand-only representations**, no target features: ECFP4 (Morgan r = 2, 2048 bits, after
  `LargestFragmentChooser` desalting), 207 RDKit 2D descriptors, 12 descriptors of one
  ETKDG+MMFF free-ligand 3D conformer, and a 31,809-parameter GINE graph network.
- **Ranker, not classifier**, throughout: `HistGradientBoostingClassifier` with early stopping,
  **10 seeds**, mean and min–max reported. No accuracy, no F1.
- **Scaffold `GroupKFold(5)`** on Murcko scaffold, so no scaffold is split between train and test.
  A random-split arm was run as a control.
- **Three controls**: label permutation on every task, scaffold vs random split, and a
  **monogamous subset** control that refits each per-target ranker using only the 474 binders that
  hit exactly one quadruplex.
- **Two fold tasks are reported, and which is primary changed after Amendment 1:**
  - **Primary, backbone-matched** — the 6 RNA quadruplexes against the 21 non-G4 RNA targets, on
    the 3,837 compounds with a complete call on that whole negative pool. Positives are RNA-G4
    binders; negatives are compounds that bind one of those 21 RNA targets and **no** quadruplex.
    Compounds binding only DNA quadruplexes are in neither class, so the backbone confound cannot
    re-enter. n = 438, 143 positives, base rate **0.326**.
  - **Secondary, backbone-mixed** — any of the 14 quadruplexes against the whole library.
    n = 19,190, 759 positives, base rate **0.040**. This is the task the project's earlier
    "2.78× enrichment" refers to.
  - A declared variant, RNA-G4 binders against every compound that hits no quadruplex
    (n = 19,035, base rate 0.032), is reported beside them.

## B.3 Findings

- **The primary backbone-matched fold task is not weaker than the secondary one, but it is worth
  less.** ECFP4 reaches **AUROC 0.674** (10-seed range 0.66–0.69) against the secondary task's
  0.672 — the same discriminative power. Its enrichment, though, is **1.45× its base rate**
  (AUPRC 0.474 on a base rate of 0.326) against the secondary task's 2.78×. Nothing got worse;
  the primary task simply starts from a base rate eight times higher, and a lift measured against
  a higher floor is smaller for the same ranker. **Quoting 2.78× as "the" fold number overstates
  what a backbone-matched model buys.** In practical terms the primary model's top decile is
  **52% binders** against a 33% base rate; the secondary model's is **12.4%** against 4.0%.
- **Fold selectivity is partly learnable from the ligand alone; within-fold selectivity is not.**
  Per-pair median enrichment is **1.08× base rate** (median AUROC 0.522) and the permuted-label
  series has a median of 1.01×, so **62 of 91 pairs sitting above 1.0 is not evidence**. Only
  **15 of 91** pairs clear the permuted null. The pre-registered "present" threshold was **not
  met**: within-fold ligand-only discrimination is reported as **absent or negligible**.
- **The per-target signal that does appear is promiscuity, not preference.** Across all 759
  binders the per-target median is 1.16× (AUROC 0.533); refit on the **474 monogamous** binders it
  falls to 1.13× and **AUROC 0.493** — at chance. The ranker was learning which compounds bind
  many things, not which target a compound prefers.
- **The gap the structural model must beat.** Fold minus within-fold is **0.150 AUROC**
  (0.672 − 0.522). Phase 4b's structure-aware model has to close a measurable part of that gap
  on the same splits and the same compounds, or structure has not been shown to matter.
- **Within-fold signal, such as it is, lives among the RNA quadruplexes.** Median per-pair AUROC
  by stratum: **RNA–RNA 0.567**, DNA–RNA 0.547, **DNA–DNA 0.461** (below chance). The four DNA
  promoter quadruplexes — KRAS, MYC_Pu22, BCL2, VEGF — are the hard case. **This comparison is
  post hoc**: Phase 2's pre-registration contains no backbone stratification, and it is labelled
  that way on every panel.
- **Scaling the ligand model does not help, which is the point.** ECFP4, the 207 RDKit
  descriptors and the 31.8k-parameter GINE agree within 0.02 AUROC on every task. The 3D
  free-ligand geometry is markedly *worse* (0.555 on the secondary fold task, 0.117 below ECFP4):
  a conformer of the unbound ligand carries less than its topology does. This supports the
  project's standing decision not to pursue larger ligand-only models.
- **The low numbers are not a split artefact.** Scaffold splitting costs only **0.019–0.026**
  AUROC against a random split, so the within-fold floor is a property of the data, not of the
  evaluation.
- **Pre-registered expectations, scored honestly.** E1 (fold AUROC 0.70–0.85) **failed low** at
  0.672. E3 (mean per-target AUROC ≥ 0.55) **failed low** at 0.534, though its enrichment leg
  held. E2, E4 and E5 held, with E5 failing downward for the 3D leg only. The failures are
  reported as failures.

## B.4 What Phase 2 does not establish

- It bounds what a **ligand-only** model can do on **this library**. It does not show that
  within-fold selectivity is absent in nature — only that these compounds, on these labels, do
  not carry it in a form a ligand-only ranker recovers.
- Every DNA/RNA comparison here is **post hoc** and is marked so wherever it appears.
- The primary fold task's negative pool is restricted to the 3,837 compounds with a complete call
  on all 21 non-G4 RNA targets, which is a sixth of the library; its n of 438 is small, and its
  10-seed range is correspondingly wide.
- No structural, docking or mechanistic claim is made here. Phase 2 exists to set a floor.

## B.5 Figures and files

| | |
|---|---|
| `panels/panel7_fold_task_pr_v2.png` | out-of-fold PR curves, both fold tasks, base rates drawn — **main-body candidate** |
| `panels/panel4_task_vs_representation_v2.png` | every task × representation, enrichment over base rate with AUROC beneath |
| `panels/panel5_pair_discrimination_v2.png` | all 91 pairs sorted, with the permuted null band and the backbone strata |
| `panels/panel6_target_discrimination_v2.png` | per target, all binders against the monogamous subset |
| `tables/phase2_cells_v2_metrics.csv` | every cell: n, positives, base rate, AUPRC, lift, EF at 1/5/10%, AUROC, 10-seed ranges |
| `tables/phase2_fold_primary_cells.csv`, `tables/phase2_summary_v2.json` | the primary fold fit and the headline summary |
| `scripts/` | five re-runnable scripts, invocation lines in `results.md` |
