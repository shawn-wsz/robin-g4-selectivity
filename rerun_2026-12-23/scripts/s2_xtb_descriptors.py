#!/usr/bin/env python3
"""Plan v5 §2 — GFN2-xTB electronic descriptors.

The declared bet: electronic structure is a different information class from geometry or
topology, and the 12-term 3D geometry block underperformed the 2D descriptors (0.597 against
0.6653 on the backbone-matched primary). Terms here are the quantities that govern pi-stacking —
polarizability, frontier orbitals, dipole and quadrupole — kept intensive wherever a per-heavy-atom
form exists, because the 45 extensive terms of Phase 4 are exactly what failed.

One GFN2-xTB single point per compound on one ETKDG/MMFF conformer, same seed as Phase 2's
geom3d block so the conformer is the same object that block saw.

    OMP_NUM_THREADS=1 python3 -I s2_xtb_descriptors.py <cache_dir> <xtb_bin> [n_jobs]

Writes <cache_dir>/s2_xtb.npz: X, names, ok. Checkpointed in shards of 500.
"""
import sys, os, json, time, subprocess, tempfile, shutil, re
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from multiprocessing import Pool
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")
CACHE, XTB = sys.argv[1], os.path.abspath(sys.argv[2])
NJOBS = int(sys.argv[3]) if len(sys.argv) > 3 else 4
XTBPATH = os.path.join(os.path.dirname(os.path.dirname(XTB)), "share", "xtb")
SHARD = 500

NAMES = [
    "homo_eV", "lumo_eV", "gap_eV",
    "hardness_eV", "electronegativity_eV", "electrophilicity_eV",
    "dipole_D", "dipole_per_heavy",
    "alpha_au", "alpha_per_heavy",            # molecular polarizability: the pi-stacking term
    "quad_norm", "quad_norm_per_heavy",       # traceless quadrupole magnitude
    "quad_zz_abs",
    "etot_per_heavy_Eh",
]

_num = r"[-+]?\d+\.?\d*(?:[Ee][-+]?\d+)?"


def parse(txt):
    out = {}
    m = re.search(r"^\s*\d+\s+[\d.]+\s+(%s)\s+(%s)\s+\(HOMO\)" % (_num, _num), txt, re.M)
    if m:
        out["homo_eV"] = float(m.group(2))
    m = re.search(r"^\s*\d+\s+(%s)\s+(%s)\s+\(LUMO\)" % (_num, _num), txt, re.M)
    if m:
        out["lumo_eV"] = float(m.group(2))
    m = re.search(r"HOMO-LUMO GAP\s+(%s)" % _num, txt)
    if m:
        out["gap_eV"] = float(m.group(1))
    m = re.search(r"Mol\. .\(0\) /au\s*:\s*(%s)" % _num, txt)
    if m:
        out["alpha_au"] = float(m.group(1))
    m = re.search(r"molecular dipole:.*?\n.*?\n\s*full:\s*(%s)\s+(%s)\s+(%s)\s+(%s)"
                  % (_num, _num, _num, _num), txt, re.S)
    if m:
        out["dipole_D"] = float(m.group(4))
    m = re.search(r"molecular quadrupole \(traceless\):.*?\n.*?\n\s*full:\s*"
                  r"(%s)\s+(%s)\s+(%s)\s+(%s)\s+(%s)\s+(%s)"
                  % tuple([_num] * 6), txt, re.S)
    if m:
        q = [float(m.group(i)) for i in range(1, 7)]
        out["quad"] = q
    m = re.search(r"TOTAL ENERGY\s+(%s)" % _num, txt)
    if m:
        out["etot"] = float(m.group(1))
    return out


def one(args):
    i, smi = args
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return i, None
    try:
        chrg = Chem.GetFormalCharge(m)
        nh = m.GetNumHeavyAtoms()
        if nh < 1:
            return i, None
        mh = Chem.AddHs(m)
        p = AllChem.ETKDGv3()
        p.randomSeed = 0xC0FFEE
        p.maxIterations = 200
        if AllChem.EmbedMolecule(mh, p) != 0:
            p.useRandomCoords = True
            if AllChem.EmbedMolecule(mh, p) != 0:
                return i, None
        try:
            AllChem.MMFFOptimizeMolecule(mh, maxIters=200)
        except Exception:
            pass
        wd = tempfile.mkdtemp(prefix="xtb_")
        try:
            xyz = os.path.join(wd, "m.xyz")
            Chem.MolToXYZFile(mh, xyz)
            env = dict(os.environ, XTBPATH=XTBPATH, OMP_NUM_THREADS="1",
                       MKL_NUM_THREADS="1")
            r = subprocess.run([XTB, "m.xyz", "--gfn", "2", "--sp", "--chrg", str(chrg),
                                "--parallel", "1"], cwd=wd, env=env, timeout=180,
                               stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
            d = parse(r.stdout.decode("utf-8", "replace"))
        finally:
            shutil.rmtree(wd, ignore_errors=True)
        need = ("homo_eV", "lumo_eV", "gap_eV", "alpha_au", "dipole_D", "quad", "etot")
        if any(k not in d for k in need):
            return i, None
        homo, lumo = d["homo_eV"], d["lumo_eV"]
        eta = (lumo - homo) / 2.0
        chi = -(homo + lumo) / 2.0
        omega = (chi * chi) / (2.0 * eta) if eta > 1e-6 else np.nan
        qxx, qxy, qyy, qxz, qyz, qzz = d["quad"]
        qn = float(np.sqrt(qxx**2 + qyy**2 + qzz**2 + 2 * (qxy**2 + qxz**2 + qyz**2)))
        vals = [homo, lumo, d["gap_eV"], eta, chi, omega,
                d["dipole_D"], d["dipole_D"] / nh,
                d["alpha_au"], d["alpha_au"] / nh,
                qn, qn / nh, abs(qzz),
                d["etot"] / nh]
        return i, np.array(vals, dtype=np.float32)
    except Exception:
        return i, None


if __name__ == "__main__":
    t0 = time.time()
    d = np.load(os.path.join(CACHE, "phase2_features.npz"), allow_pickle=True)
    smiles = d["smiles"].astype(str)
    n = len(smiles)
    out_path = os.path.join(CACHE, "s2_xtb.npz")
    X = np.full((n, len(NAMES)), np.nan, dtype=np.float32)
    start = 0
    if os.path.exists(out_path):
        prev = np.load(out_path, allow_pickle=True)
        if prev["X"].shape == X.shape:
            X = prev["X"]
            start = int(prev["done_upto"]) if "done_upto" in prev else 0
            print(f"resuming from {start}", flush=True)
    for s0 in range(start, n, SHARD):
        s1 = min(n, s0 + SHARD)
        with Pool(NJOBS) as pool:
            res = pool.map(one, list(enumerate(smiles))[s0:s1], chunksize=8)
        for i, v in res:
            if v is not None:
                X[i] = v
        np.savez_compressed(out_path, X=X, names=np.array(NAMES, dtype=object),
                            ok=np.isfinite(X).all(1), done_upto=s1)
        got = int(np.isfinite(X[:s1]).all(1).sum())
        print(f"  {s1}/{n}  ok={got}  {time.time()-t0:.0f}s", flush=True)
    ok = np.isfinite(X).all(1)
    np.savez_compressed(out_path, X=X, names=np.array(NAMES, dtype=object), ok=ok,
                        done_upto=n)
    log = {"n": n, "n_ok": int(ok.sum()), "n_terms": len(NAMES), "names": NAMES,
           "xtb": XTB, "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(CACHE, "s2_xtb_log.json"), "w") as f:
        json.dump(log, f, indent=2)
    print(json.dumps({k: v for k, v in log.items() if k != "names"}, indent=2))
