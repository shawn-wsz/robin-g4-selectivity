# Phase 1b — Cross-fold off-targets

**Status: complete (2026-12-13)**

**Question.** Where do G4 binders sit on the two axes of promiscuity and non-G4 cross-fold binding?

Run alongside Phase 1. Results are written up together with Phase 1 in `../phase1_discrimination_gate/results.md` (§Phase 1b); this directory holds 1b's own script, table and panel.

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

## Reproducing this phase

```bash
OMP_NUM_THREADS=8 python3 -I phase1b_cross_fold_offtargets/scripts/phase1b_axes.py \
    data/ROBIN phase1b_cross_fold_offtargets/tables
```

The panel is written to the out-dir; move it to `panels/`. `tables/phase1b_compound_axes.csv`
is the per-compound axis table (~2.3 MB) and is committed so the panel can be redrawn without
re-running the screen-wide pass.
