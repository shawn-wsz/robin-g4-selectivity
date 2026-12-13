# Phase 1 — Discrimination gate

**Status: complete (2026-12-13)**

**Question.** Do the 15 G-quadruplex targets have distinguishable hit sets at all, and are there enough discriminating compounds to model them?

**Gate: PASSED.** All 91 pairs clear the 50-discriminating-compound floor with ≥25 in each direction. The gate's second finding reshapes the project: pairwise co-binding enrichment is compound-level promiscuity, not shared recognition, and the DNA/RNA backbone separates binders more than any target pair does. Read `results.md` before planning any later phase.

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

From the repository root, after `git clone https://github.com/ky66/ROBIN.git data/ROBIN`:

```bash
D=data/ROBIN; O=phase1_discrimination_gate

# 15-target run (sensitivity check; MYCN included, complete-case set = 5,756 compounds)
OMP_NUM_THREADS=8 python3 -I $O/scripts/phase1_overlap.py         $D $O/tables
OMP_NUM_THREADS=8 python3 -I $O/scripts/phase1_curveball_panels.py $D $O/tables
OMP_NUM_THREADS=8 python3 -I $O/scripts/phase1_backbone_null.py    $D $O/tables

# 14-target run (powered primary; MYCN dropped, complete-case set = 19,190 compounds)
OMP_NUM_THREADS=8 python3 -I $O/scripts/phase1_overlap.py          $D $O/tables MYCN _noMYCN
OMP_NUM_THREADS=8 python3 -I $O/scripts/phase1_curveball_panels.py $D $O/tables MYCN _noMYCN
OMP_NUM_THREADS=8 python3 -I $O/scripts/phase1_backbone_null.py    $D $O/tables MYCN _noMYCN
```

`phase1_curveball_panels.py` writes its PNGs to the same out-dir; move them to `panels/`, or
pass `panels` as the out-dir on a figures-only re-run. Permutation nulls use 1,000 draws with
`numpy.random.default_rng(0)`, so the committed numbers are reproducible exactly.
