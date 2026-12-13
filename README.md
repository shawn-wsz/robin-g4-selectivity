# Machine learning the structural basis of G-quadruplex ligand selectivity

Working title. Target: SSEF 2027, then ISEF — Computational Biology and Bioinformatics.

**Question.** Small molecules that bind one G-quadruplex often bind others. Is there structural
information in a ligand that says *which* quadruplex it binds, and can a model learn it?

**Data.** The ROBIN small-molecule microarray screen (public,
[github.com/ky66/ROBIN](https://github.com/ky66/ROBIN)), 15 G-quadruplex targets — 9 DNA, 6 RNA.
The raw data is cloned, never committed: see [`data/README.md`](data/README.md).

Before writing anything into a results file, read
[`docs/conventions.md`](docs/conventions.md) — provenance tags, pre-registration, and the
language rules that govern every number committed here.

## Phases

One directory per phase. Each holds `prereg.md` (written before the run), `scripts/`,
`tables/`, `panels/`, and `results.md` (written after). A phase marked **gate** decides whether
later phases run.

| phase | directory | what it settles | status |
|---|---|---|---|
| 0 | [`phase0_foundation`](phase0_foundation) | raw data is what the project assumes | not started |
| **1** | [`phase1_discrimination_gate`](phase1_discrimination_gate) | **gate** — is there discrimination to model, and enough compounds to model it | **complete** |
| **1b** | [`phase1b_cross_fold_offtargets`](phase1b_cross_fold_offtargets) | promiscuity and cross-fold off-target axes | **complete** |
| 2 | [`phase2_ligand_only_baselines`](phase2_ligand_only_baselines) | how far ligand structure alone gets you | not started |
| A | [`phaseA_published_method_comparison`](phaseA_published_method_comparison) | published methods on the same splits | not started |
| 3 | [`phase3_structures_docking`](phase3_structures_docking) | **gate** — do structures and docking add signal | not started |
| 4 | [`phase4_mechanism`](phase4_mechanism) | which interactions distinguish the targets | not started |
| 4b | [`phase4b_physics_interaction_model`](phase4b_physics_interaction_model) | physics terms vs the learned model | not started |
| 4c | [`phase4c_atom_attribution`](phase4c_atom_attribution) | which atoms carry the signal | not started |
| 5 | [`phase5_library_composition`](phase5_library_composition) | what the library contains, and the applicability domain | not started |
| 5b | [`phase5b_external_validation`](phase5b_external_validation) | does it hold outside ROBIN | not started |
| 6 | [`phase6_linker_series`](phase6_linker_series) | a designed linker series | not started |
| 7 | [`phase7_prereg_and_benchmark`](phase7_prereg_and_benchmark) | frozen pre-registration, splits, benchmark deposit | not started |

Shared, reusable code goes in [`common/`](common); project-wide notes in [`docs/`](docs).

## Where the project stands

Phase 1 and 1b are complete — full write-up in
[`phase1_discrimination_gate/results.md`](phase1_discrimination_gate/results.md). The three
findings that shape everything downstream, all `[VERIFIED]` in that file:

1. **The gate passed.** All 91 target pairs clear the floor of 50 discriminating compounds with
   at least 25 in each direction, so the prediction arm is powered.
2. **Pairwise co-binding enrichment is promiscuity, not shared recognition.** Median pairwise
   observed/expected overlap is 32.6 against marginal independence but **0.93** against a
   null that preserves both margins. The naive enrichment is a compound-level effect.
3. **The DNA/RNA backbone separates binders more than any target pair does.** Dual-backbone
   binders come out at O/E 0.80, p = 0.002. Fold-level structure does survive with the
   backbone held fixed — 17 of 43 within-backbone pairs at q < 0.05.

Two data facts worth knowing before touching the screen: **MYCN was screened on only 5,756
compounds** while the others were screened on 21k–24.5k, so it alone caps the complete-case
set and the 14-target run is the powered primary analysis; and the library contains **no
validated G4 ligand** above the project's 0.4 Tanimoto applicability threshold (BRACO-19
0.358, pyridostatin 0.328, TMPyP4 0.238).

## Running anything

```bash
git clone https://github.com/ky66/ROBIN.git data/ROBIN
python3 -I <phase>/scripts/<script>.py data/ROBIN <phase>/tables
```

Needs Python 3 with numpy, pandas, scipy and matplotlib. Per-phase commands are in each
phase's README.
