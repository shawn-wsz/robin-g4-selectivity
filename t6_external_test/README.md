# T6 — the external test set

Plan v7 T6. Train on ROBIN, test on a published, labelled, literature-curated G-quadruplex
activity set the model has never seen. Carries benchmark element 4, *evaluation on something the
model never saw*, which scaffold splits and leave-one-target-out cannot since both sit inside ROBIN.

Also carries the two evaluations the 2026 review of the field recommends and this project had not
run: a second splitting strategy beside the scaffold-grouped one, and a ligand permutation control
beside the target permutation already in hand.

## Read in this order

1. [`prereg.md`](prereg.md) — committed before the first fit, with three dated amendments. Read
   Amendment 1 before quoting any count from the external set.
2. [`results.md`](results.md) — what came out.
3. [`tables/`](tables) — every number in `results.md` comes from a file here.

## Reproducing it

The raw ROBIN clone and the feature cache are not committed, per standing rule 5. Rebuild both,
then run the four scripts. One EBM fit on the 19,032-row cell costs about 150 s on four cores, and
the full T6-B and T6-C run takes roughly two hours.

```sh
git clone https://github.com/ky66/ROBIN.git  "$ROBIN"
pip install rdkit interpret-core          # interpret pulls dash-cytoscape and fails to build;
                                          # interpret-core carries the model without the dashboard
OMP_NUM_THREADS=1 python3 -I ../phase2_ligand_only_baselines/scripts/phase2_featurize.py "$ROBIN" "$CACHE" 4
OMP_NUM_THREADS=1 python3 -I ../rerun_2026-12-23/scripts/s1_intensive_features.py "$CACHE" 4

OMP_NUM_THREADS=1 python3 -I scripts/t6a_external_test.py "$ROBIN" "$CACHE" tables "$EXTERNAL_CSV" 4
OMP_NUM_THREADS=1 python3 -I scripts/t6d_transfer_controls.py "$ROBIN" "$CACHE" tables "$EXTERNAL_CSV" 4 50 10
                  python3 -I scripts/t6e_enrichment.py tables
OMP_NUM_THREADS=1 python3 -I scripts/t6bc_splits_and_permutation.py "$ROBIN" "$CACHE" tables 4 30 200
OMP_NUM_THREADS=1 python3 -I scripts/t6h_shape_baseline.py "$ROBIN" "$CACHE" tables "$EXTERNAL_CSV" 4
                  python3 -I scripts/t6f_figure.py tables figures
                  python3 -I scripts/t6g_verify.py tables results.md
```

`$EXTERNAL_CSV` is `01_dataset/chembl_curated_records.csv` from `ADA_EJMC_01_dataset.zip` in
Mendeley Data deposit **10.17632/cn86scxtx3.1** (CC BY 4.0). **It is not committed**, for the same
reason the ROBIN clone is not. Unpack the archive into a directory of its own and pass the path as
an argument; nothing in this phase runs code from it.

The file download sits behind a bot check that an automated client cannot pass, so fetch it from
the deposit page in a browser. Its SHA-256 is
`a315abcc4e72280802c9849af2fbaffd1413a8e1b071f6373ae67d215cbbf3e0` and the CSV inside has MD5
`9c169d78024787dbfd71a3146d8dd0d9`, both checked against the archive's own `MANIFEST.md` and the
Mendeley file API before use.

## The scripts

| script | what it does |
|---|---|
| `t6_common.py` | cell construction mirroring `s1_spine.py`, Butina clustering, bootstrap intervals |
| `t6a_external_test.py` | T6-A: fit on each ROBIN cell, score the external set, all strata |
| `t6d_transfer_controls.py` | T6-D: size, physicochemical and fingerprint blocks, plus a label permutation on the transfer |
| `t6e_enrichment.py` | T6-E: enrichment at the top of the ranking and compounds-to-screen |
| `t6bc_splits_and_permutation.py` | T6-B and T6-C: three splitting strategies, and the ligand permutation null |
| `t6h_shape_baseline.py` | Amendment 4: the unfitted plane-of-best-fit baseline, and both feature blocks crossed with both learners |
| `t6f_figure.py` | the six-panel poster figure |
| `t6g_verify.py` | re-reads every number `results.md` reports and exits non-zero on a mismatch |

`t6g_verify.py` exists because this repository's prose has drifted from its tables before. It
caught four drifted figures in this phase's own first draft, three of them sample standard
deviations where the project's convention is the population one. Its section 8 also checks that
each paired difference in `t6h_shape_baseline.csv` equals the two AUROCs it is the difference of,
and that the two spine combinations in `t6h_block_model.csv` match the same cells in
`t6d_transfer_controls.csv`, so the two post-hoc tables cannot drift from the ones they extend.

## Questions this phase deliberately leaves to the next one

Per standing rule 4, these are recorded here rather than run.

- **The 41.6 % the applicability floor refuses.** The transfer figure describes the compounds the
  tool agreed to score. Whether the refused compounds are refused *correctly* is a separate
  question and needs a held-out set with known labels on both sides of the floor.
- **Why the larger cell ranks well overall but badly at the head of its list.** The reversal in
  `results.md` §5 is measured, not explained. A calibration analysis would be the next step.
- **Whether the fingerprint's collapse on the 19,032-row cell is a training-size effect or a
  representation effect.** A learning curve over training-set size, same two blocks, would separate
  them, and it is cheap.
- **The chemotype comparison against G4LDB.** Plan v7 T6 assigns it there, not here.
