# Phase 7 — Pre-registration and benchmark deposit

**Status: not started**

**Question.** Deposit the frozen pre-registration, splits, and benchmark so the work is reproducible by a third party.

Collects the per-phase `prereg.md` files, the frozen splits, and the deposit record. Final phase.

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
