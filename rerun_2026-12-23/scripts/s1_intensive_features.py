#!/usr/bin/env python3
"""Plan v5 §1 / local_run J1 — intensive shape and planarity descriptors.

Every term here is intensive by construction: a ratio, a normalised deviation or a bounded
index. Heavy-atom count is carried alongside as the floor these terms must clear, never as one
of them. Extensive terms are what the 45-term Phase 4 block lacked and are not repeated.

    OMP_NUM_THREADS=1 python3 -I s1_intensive_features.py <cache_dir> [n_jobs]

Writes <cache_dir>/s1_intensive.npz with X (n x k), names, and ok (per-row success mask).
"""
import sys, os, time, json
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from multiprocessing import Pool
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors3D, rdMolDescriptors, rdFreeSASA

RDLogger.DisableLog("rdApp.*")
CACHE = sys.argv[1]
NJOBS = int(sys.argv[2]) if len(sys.argv) > 2 else 4

NAMES = [
    "npr1", "npr2",                     # normalised principal moment ratios, bounded
    "spherocity", "asphericity", "eccentricity",
    "pbf_per_heavy",                    # plane-of-best-fit deviation / heavy atoms
    "pbf",                              # raw PBF, A; already an average deviation
    "aromatic_frac",                    # aromatic heavy atoms / heavy atoms
    "ring_frac",                        # ring heavy atoms / heavy atoms
    "largest_fused_frac",               # atoms in the largest fused ring system / heavy atoms
    "rotb_per_heavy",                   # rotatable bonds / heavy atoms
    "hbd_per_heavy", "hba_per_heavy",
    "sp3_frac",                         # Fsp3
    "aromatic_sasa_frac",               # aromatic SASA / total SASA
    "radius_gyr_per_heavy",
    "tpsa_per_heavy",
    "heavy_atoms",                      # THE FLOOR, not a term
]


def largest_fused_fraction(m):
    ri = m.GetRingInfo()
    rings = [set(r) for r in ri.AtomRings()]
    if not rings:
        return 0.0
    merged = []
    for r in rings:
        hit = [g for g in merged if g & r]
        for g in hit:
            merged.remove(g)
        new = set(r)
        for g in hit:
            new |= g
        merged.append(new)
    return max(len(g) for g in merged) / m.GetNumHeavyAtoms()


def row(args):
    i, smi = args
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return i, None
    try:
        nh = m.GetNumHeavyAtoms()
        if nh < 1:
            return i, None
        mh = Chem.AddHs(m)
        p = AllChem.ETKDGv3()
        p.randomSeed = 0xC0FFEE            # same seed as Phase 2's geom3d block
        p.maxIterations = 200
        if AllChem.EmbedMolecule(mh, p) != 0:
            p.useRandomCoords = True
            if AllChem.EmbedMolecule(mh, p) != 0:
                return i, None
        try:
            AllChem.MMFFOptimizeMolecule(mh, maxIters=200)
        except Exception:
            pass
        pbf = rdMolDescriptors.CalcPBF(mh)
        arom = sum(1 for a in m.GetAtoms() if a.GetIsAromatic())
        inring = sum(1 for a in m.GetAtoms() if a.IsInRing())
        # SASA on the 3D conformer, split by aromaticity of the parent heavy atom
        radii = rdFreeSASA.classifyAtoms(mh)
        total = rdFreeSASA.CalcSASA(mh, radii)
        arom_sasa = 0.0
        for a in mh.GetAtoms():
            if a.GetAtomicNum() > 1 and a.GetIsAromatic():
                try:
                    arom_sasa += float(a.GetProp("SASA"))
                except KeyError:
                    pass
        out = [
            Descriptors3D.NPR1(mh), Descriptors3D.NPR2(mh),
            Descriptors3D.SpherocityIndex(mh), Descriptors3D.Asphericity(mh),
            Descriptors3D.Eccentricity(mh),
            pbf / nh, pbf,
            arom / nh, inring / nh, largest_fused_fraction(m),
            rdMolDescriptors.CalcNumRotatableBonds(m) / nh,
            rdMolDescriptors.CalcNumHBD(m) / nh, rdMolDescriptors.CalcNumHBA(m) / nh,
            rdMolDescriptors.CalcFractionCSP3(m),
            (arom_sasa / total) if total > 0 else 0.0,
            Descriptors3D.RadiusOfGyration(mh) / nh,
            rdMolDescriptors.CalcTPSA(m) / nh,
            float(nh),
        ]
        return i, np.array(out, dtype=np.float32)
    except Exception:
        return i, None


if __name__ == "__main__":
    t0 = time.time()
    d = np.load(os.path.join(CACHE, "phase2_features.npz"), allow_pickle=True)
    smiles = d["smiles"].astype(str)
    with Pool(NJOBS) as pool:
        res = pool.map(row, list(enumerate(smiles)), chunksize=32)
    X = np.full((len(smiles), len(NAMES)), np.nan, dtype=np.float32)
    for i, v in res:
        if v is not None:
            X[i] = v
    ok = np.isfinite(X).all(1)
    np.savez_compressed(os.path.join(CACHE, "s1_intensive.npz"),
                        X=X, names=np.array(NAMES, dtype=object), ok=ok)
    log = {"n": int(len(smiles)), "n_ok": int(ok.sum()), "n_terms": len(NAMES),
           "names": NAMES, "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(CACHE, "s1_intensive_log.json"), "w") as f:
        json.dump(log, f, indent=2)
    print(json.dumps(log, indent=2))
