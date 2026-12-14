#!/usr/bin/env python3
"""Phase 2 step 1 — labels and ligand-only features.

Reads the RAW ROBIN repo only. Builds, for the 14-target primary set:
  - the complete-case hit matrix
  - desalted canonical SMILES and Bemis-Murcko scaffold groups
  - ECFP4 (Morgan r=2, 2048 bits), RDKit 2D descriptors, RDKit 3D geometry descriptors

Run with:
    OMP_NUM_THREADS=4 python3 -I phase2_featurize.py <robin_repo_dir> <cache_dir> [n_jobs]

Writes <cache_dir>/phase2_features.npz and <cache_dir>/phase2_featurize_log.json.
Conformer generation is the slow step (~25 min on 4 cores for 19k compounds).
"""
import sys, os, json, time
import numpy as np
import pandas as pd
from multiprocessing import Pool

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors, Descriptors3D, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem import rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")

REPO, CACHE = sys.argv[1], sys.argv[2]
NJOBS = int(sys.argv[3]) if len(sys.argv) > 3 else 4
os.makedirs(CACHE, exist_ok=True)
SMM = os.path.join(REPO, "SMM_full_results")
EXCLUDE = ["MYCN"]                    # Phase 1: screened on 5,756 compounds only
FPSIZE, RADIUS = 2048, 2

# ---------- targets, from the raw sequence table (same source as Phase 1) ----------
seq = pd.read_csv(os.path.join(SMM, "SMM_Sequence_Table_hit_rates.csv"))
g4 = seq[seq["Structure Type"] == "G-quadruplex"]
dna = sorted(t for t in g4.loc[g4["Biomolecule Type"] == "DNA", "Nucleic Acid Target"] if t not in EXCLUDE)
rna = sorted(t for t in g4.loc[g4["Biomolecule Type"] == "RNA", "Nucleic Acid Target"] if t not in EXCLUDE)
TGT = dna + rna
assert len(TGT) == 14, TGT

hits = pd.read_csv(os.path.join(SMM, "SMM_Target_Hits.csv"))
cols = [t + "_hit" for t in TGT]
assert all(c in hits.columns for c in cols), [c for c in cols if c not in hits.columns]

full = hits[["Name", "Smile"] + cols].dropna(subset=cols).reset_index(drop=True)
print(f"complete-case compounds on {len(TGT)} targets: {len(full)}", flush=True)

# ---------- desalt, scaffold, fingerprint ----------
_chooser = rdMolStandardize.LargestFragmentChooser()
_gen = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=FPSIZE)
DESC = [(n, f) for n, f in Descriptors.descList]
D3 = [("Asphericity", Descriptors3D.Asphericity), ("Eccentricity", Descriptors3D.Eccentricity),
      ("InertialShapeFactor", Descriptors3D.InertialShapeFactor), ("NPR1", Descriptors3D.NPR1),
      ("NPR2", Descriptors3D.NPR2), ("PMI1", Descriptors3D.PMI1), ("PMI2", Descriptors3D.PMI2),
      ("PMI3", Descriptors3D.PMI3), ("RadiusOfGyration", Descriptors3D.RadiusOfGyration),
      ("SpherocityIndex", Descriptors3D.SpherocityIndex)]


def desalt(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    try:
        m = _chooser.choose(m)
    except Exception:
        return None
    return m


def scaffold_of(m):
    """Murcko scaffold SMILES; falls back to the whole molecule (common.safe_scaffold pattern)."""
    try:
        s = MurckoScaffold.GetScaffoldForMol(m)
        smi = Chem.MolToSmiles(s)
        return smi if smi else Chem.MolToSmiles(m)
    except Exception:
        try:
            return Chem.MolToSmiles(m)
        except Exception:
            return None


def row_2d(args):
    i, smi = args
    m = desalt(smi)
    if m is None:
        return i, None
    fp = np.zeros(FPSIZE, dtype=np.uint8)
    arr = _gen.GetFingerprintAsNumPy(m)
    fp[:] = arr
    d = np.empty(len(DESC), dtype=np.float32)
    for k, (_, f) in enumerate(DESC):
        try:
            v = f(m)
        except Exception:
            v = np.nan
        d[k] = v
    return i, (Chem.MolToSmiles(m), scaffold_of(m), fp, d)


def row_3d(args):
    """One ETKDG conformer, MMFF-minimised, then geometric descriptors."""
    i, smi = args
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return i, None
    try:
        m = Chem.AddHs(m)
        p = AllChem.ETKDGv3()
        p.randomSeed = 0xC0FFEE
        p.maxIterations = 200
        if AllChem.EmbedMolecule(m, p) != 0:
            p.useRandomCoords = True
            if AllChem.EmbedMolecule(m, p) != 0:
                return i, None
        try:
            AllChem.MMFFOptimizeMolecule(m, maxIters=200)
        except Exception:
            pass
        out = np.empty(len(D3) + 2, dtype=np.float32)
        for k, (_, f) in enumerate(D3):
            out[k] = f(m)
        out[len(D3)] = m.GetNumHeavyAtoms()
        out[len(D3) + 1] = rdMolDescriptors.CalcPBF(m)
        return i, out
    except Exception:
        return i, None


if __name__ == "__main__":
    t0 = time.time()
    smis = list(enumerate(full["Smile"].tolist()))

    with Pool(NJOBS) as pool:
        res2 = pool.map(row_2d, smis, chunksize=64)
    ok = {i: v for i, v in res2 if v is not None}
    keep = sorted(ok)
    print(f"2D ok for {len(keep)} / {len(full)} ({time.time()-t0:.0f}s)", flush=True)

    can = np.array([ok[i][0] for i in keep], dtype=object)
    scaf = np.array([ok[i][1] for i in keep], dtype=object)
    Xfp = np.stack([ok[i][2] for i in keep])
    Xdesc = np.stack([ok[i][3] for i in keep])

    t1 = time.time()
    with Pool(NJOBS) as pool:
        res3 = pool.map(row_3d, [(i, full["Smile"].iloc[i]) for i in keep], chunksize=16)
    got3 = {i: v for i, v in res3 if v is not None}
    print(f"3D conformers for {len(got3)} / {len(keep)} ({time.time()-t1:.0f}s)", flush=True)
    d3_names = [n for n, _ in D3] + ["HeavyAtomCount", "PBF"]
    X3d = np.full((len(keep), len(d3_names)), np.nan, dtype=np.float32)
    for row, i in enumerate(keep):
        if i in got3:
            X3d[row] = got3[i]
    has3d = ~np.isnan(X3d).any(1)

    H = full[cols].to_numpy(dtype=np.int8)[keep]
    names = full["Name"].to_numpy(dtype=object)[keep]

    # descriptor columns that are constant or non-finite everywhere are dropped
    finite = np.isfinite(Xdesc)
    Xdesc = np.where(finite, Xdesc, np.nan)
    usable = (np.nanstd(Xdesc, axis=0) > 0) & (finite.mean(0) > 0.99)
    desc_names = [n for (n, _), u in zip(DESC, usable) if u]
    Xdesc = Xdesc[:, usable]

    np.savez_compressed(
        os.path.join(CACHE, "phase2_features.npz"),
        name=names, smiles=can, scaffold=scaf, targets=np.array(TGT, dtype=object),
        dna=np.array(dna, dtype=object), rna=np.array(rna, dtype=object),
        H=H, Xfp=Xfp, Xdesc=Xdesc, X3d=X3d, has3d=has3d,
        desc_names=np.array(desc_names, dtype=object), d3_names=np.array(d3_names, dtype=object),
    )
    log = {
        "robin_repo": os.path.abspath(REPO), "targets": TGT, "excluded": EXCLUDE,
        "rows_complete_case": int(len(full)), "rows_parsed": int(len(keep)),
        "rows_with_3d": int(has3d.sum()), "n_unique_scaffolds": int(len(set(scaf))),
        "n_binders_ge1": int((H.sum(1) > 0).sum()),
        "per_target_hits": {t: int(H[:, j].sum()) for j, t in enumerate(TGT)},
        "n_desc": int(Xdesc.shape[1]), "n_3d": len(d3_names), "fp": {"radius": RADIUS, "bits": FPSIZE},
        "seconds": round(time.time() - t0, 1),
    }
    with open(os.path.join(CACHE, "phase2_featurize_log.json"), "w") as f:
        json.dump(log, f, indent=2)
    print(json.dumps(log, indent=2))
