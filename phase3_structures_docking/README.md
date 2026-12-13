# Phase 3 — Structures and docking gate

**Status: not started**

**Question.** Are there structures of adequate quality for these targets, and does docking add signal over the ligand-only baseline?

Gate: if docking does not beat Phase 2, the mechanism phases (4, 4b, 4c) do not run on docked poses and must be rescoped.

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
