# Phase 2 — Ligand-only baselines

**Status: not started**

**Question.** How far does ligand structure alone get you on pairwise discrimination, with no target information?

Gate: a structure-aware model in Phase 3+ only earns its complexity if it beats this baseline. Fix the baseline and its splits here first.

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
