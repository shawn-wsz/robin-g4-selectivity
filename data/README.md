# data/ — not committed

Everything in this directory is gitignored except this file. Nothing here is part of the
repository; it is rebuilt locally on each machine.

## Raw ROBIN data

The raw screening data is public and is cloned, not copied:

```bash
git clone https://github.com/ky66/ROBIN.git data/ROBIN
```

Every script in this repository reads the raw repository through a path argument, so
`data/ROBIN` is a convention, not a hard-coded location:

```bash
python3 -I <phase>/scripts/<script>.py data/ROBIN <out_dir>
```

The files used so far all live in `data/ROBIN/SMM_full_results/`:

| file | what it gives |
|---|---|
| `SMM_Sequence_Table_hit_rates.csv` | target list, `Structure Type`, `Biomolecule Type`, published per-target hit rates |
| `SMM_Target_Hits.csv` | per-compound, per-target binary hit calls (`<target>_hit` ∈ {0, 1, NaN}) and SMILES |
| `SMM_Zscore_CV.csv` | per-compound Z-scores and CVs |

## Derived files

Derived files (`all_compounds_full.csv`, `labels_v1.csv`, the `.npy` matrices, `common.py`)
live on the project owner's own Linux machine and are **not** in this repository and not
reachable from cloud sessions. Any result that depends on them must say so and must be
tagged `[INHERITED]`. Phase 1 and 1b were done from the raw repository alone.
