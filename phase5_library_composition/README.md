# Phase 5 — Library composition

**Status: not started**

**Question.** What is actually in the ROBIN library, and what does that let the project claim?

Partly answered already: the library contains no validated G4 ligand above the project's 0.4 Tanimoto applicability threshold (see `../phase1_discrimination_gate/results.md`). This phase makes that systematic and sets the applicability domain.

## Shape of this directory

| path | holds |
|---|---|
| `prereg.md` | expected outcomes and the pass/fail threshold, written **before** anything is run |
| `scripts/` | the analysis code for this phase, each script run as `python3 -I <script>.py data/ROBIN <out_dir>` |
| `tables/` | committed CSV/JSON outputs |
| `panels/` | committed figures |
| `results.md` | what was found, every number provenance-tagged (see `docs/conventions.md`) |

`prereg.md` is written and committed before the first run of this phase. `results.md` is
written only after. Both must exist before the phase counts as done.
