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
| `scripts/t1_library_chembl_fda.py` | assembles Library B, the 1,708 approved drugs, from the FDA-UNII-to-ChEMBL join amendment A2 names |
| `scripts/t1_library_robin.py` | assembles Library A, the 5,382 ROBIN compounds outside the complete-case set, with amendment A1's restricted label |
| `scripts/t1_library_fda.py` | the openFDA and PubChem route amendment A2 abandoned, kept so the dead end is on the record |
| `scripts/t1_published_ligands.py` | T5 — the published G-quadruplex ligands on the same scale |
| `scripts/t1_screen.py` | fits the model, runs the reproduction gate, scores a library, writes the candidate tables |
| `scripts/t1_label_transfer.py` | separates label transfer from population transfer on the held-out library |
| `scripts/t1_explain_silent.py` | the F-RNA-vs-silent model's own per-term explanations and importance |
| `scripts/t1_pbf_baseline.py` | amendment A3: the planarity baseline against both cells, and the committed crossing applied to the external set |
| `scripts/t1_panel.py` | the two-panel figure |
| `tables/` | the candidate lists, the gate audit, the reproduction check, the literature check both ways |
| `panels/` | the figures |

Scripts take the raw repo path and an output directory as arguments and hard-code no paths.
