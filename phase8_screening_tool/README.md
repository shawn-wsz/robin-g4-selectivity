# Phase 8 — the screening tool, run over a compound library

**What this phase settles.** Whether the interpretable model is a *tool* or a number. Every
phase before this one reports how well the model ranks compounds it was cross-validated on.
This one takes a compound library the model was never fitted on, scores it end to end, refuses
the compounds that fall outside the applicability domain, and returns a ranked candidate list
in which every row carries the chemistry that put it there.

Plan v7 **T1** and **T5**. Nothing else from plan v7 is in scope — README standing rule 4.

**Gate dependency.** None of its own. It consumes the spine from `rerun_2026-12-23/`, whose
feature block, model settings and per-term curves are committed there, and it imports the two
committed featurisers rather than restating them so the tool cannot drift from the model.

## Read in this order

1. [`prereg.md`](prereg.md) — written before any model was fitted. Fixes the feature block in
   advance, declares both scored cells, and sets six numbered thresholds (P1–P6).
2. [`results.md`](results.md) — what came back, against each of those thresholds.

## Files

| file | what it holds |
|---|---|
| `scripts/t1_features.py` | features for ROBIN and for an external library, via the committed featurisers |
| `scripts/t1_library_fda.py` | assembles Library B: openFDA Drugs@FDA ingredients, structures from PubChem |
| `scripts/t1_screen.py` | fits the model, runs the reproduction gate, scores a library, writes the candidate tables |
| `scripts/t1_published_ligands.py` | T5 — the published G-quadruplex ligands on the same scale |
| `tables/` | the candidate lists, the gate audit, the reproduction check |
| `panels/` | the figures |

Scripts take the raw repo path and an output directory as arguments and hard-code no paths.
