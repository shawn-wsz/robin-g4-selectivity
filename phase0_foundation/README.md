# Phase 0 — Foundation

**Status: not started**

**Question.** Is the raw ROBIN data what the project assumes it is — target list, column names, hit-call encoding, per-target screened counts?

Gate: nothing downstream may run on a column whose meaning has not been confirmed against the raw sequence table. Phase 1 absorbed part of this work already; see `../phase1_discrimination_gate/results.md` §2.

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
