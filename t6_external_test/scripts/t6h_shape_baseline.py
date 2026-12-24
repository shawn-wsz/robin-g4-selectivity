#!/usr/bin/env python3
"""Plan v7 T6-F — the unfitted shape baseline, and separating block from model.

Raised by the phase8 thread after T6 was written: T6-D's controls are a size baseline and a
physicochemical one, and neither is a SHAPE baseline, while plane-of-best-fit is the term the
project's own importance table puts at rank 5. A single unfitted descriptor that matches a
trained 207-term model is the control that matters most here, so it is run and reported.

Two things are computed.

1. **Unfitted PBF.** Plane-of-best-fit from the committed featuriser's own conformer recipe,
   used directly as a score with nothing fitted: flatter is predicted more active, so the score
   is -PBF. Paired against the fitted desc207 predictions on exactly the same compounds.

2. **Block and model, separated.** T6-D copied s1_spine.py line 117, which fits the fingerprint
   with HistGradientBoosting and everything else with the EBM, so its block comparison confounds
   block with model. Here each block is run with each model on the 438-row cell.

    OMP_NUM_THREADS=1 python3 -I t6h_shape_baseline.py <robin_repo> <cache_dir> <out_dir> [n_jobs]

Writes <out_dir>/t6h_shape_baseline.csv and t6h_block_model.csv.
"""
import sys, os, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import pandas as pd
from multiprocessing import Pool
from sklearn.metrics import roc_auc_score, average_precision_score
from sklearn.ensemble import HistGradientBoostingClassifier
from interpret.glassbox import ExplainableBoostingClassifier

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolDescriptors

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t6_common import load_cache, build_cells, EBM_KW

RDLogger.DisableLog("rdApp.*")
REPO, CACHE, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
NJOBS = int(sys.argv[4]) if len(sys.argv) > 4 else 4
P = "primary_indomain_unamb_dedup"


def pbf_of(args):
    """One ETKDG conformer, MMFF-minimised, then PBF — phase2_featurize.row_3d's recipe."""
    i, smi = args
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return i, np.nan
    try:
        m = Chem.AddHs(m)
        p = AllChem.ETKDGv3()
        p.randomSeed = 0xC0FFEE
        p.maxIterations = 200
        if AllChem.EmbedMolecule(m, p) != 0:
            p.useRandomCoords = True
            if AllChem.EmbedMolecule(m, p) != 0:
                return i, np.nan
        try:
            AllChem.MMFFOptimizeMolecule(m, maxIters=200)
        except Exception:
            pass
        return i, float(rdMolDescriptors.CalcPBF(m))
    except Exception:
        return i, np.nan


def metrics(y, s):
    base = float(np.mean(y))
    ap = average_precision_score(y, s)
    return dict(n=int(len(y)), n_pos=int(np.sum(y)), base_rate=round(base, 4),
                auroc=round(float(roc_auc_score(y, s)), 4), auprc=round(float(ap), 4),
                auprc_lift=round(float(ap / base), 4) if base else None)


def paired_delta(y, sa, sb, n_boot=2000, seed=0):
    """Bootstrap the DIFFERENCE on the same compounds, which is what a paired claim needs."""
    rng = np.random.default_rng(seed)
    d = []
    for _ in range(n_boot):
        b = rng.integers(0, len(y), len(y))
        if len(set(y[b].tolist())) < 2:
            continue
        d.append(roc_auc_score(y[b], sa[b]) - roc_auc_score(y[b], sb[b]))
    d = np.array(d)
    return dict(delta=round(float(roc_auc_score(y, sa) - roc_auc_score(y, sb)), 4),
                delta_lo=round(float(np.percentile(d, 2.5)), 4),
                delta_hi=round(float(np.percentile(d, 97.5)), 4),
                frac_above_zero=round(float((d > 0).mean()), 4))


if __name__ == "__main__":
    t0 = time.time()
    C = load_cache(CACHE)
    ecomp = pd.read_csv(os.path.join(OUT, "t6a_external_compounds.csv"))

    with Pool(NJOBS) as pool:
        res = pool.map(pbf_of, list(enumerate(ecomp["smiles_parent"].astype(str))), chunksize=16)
    pbf = np.full(len(ecomp), np.nan)
    for i, v in res:
        pbf[i] = v
    ecomp["pbf"] = np.round(pbf, 4)
    print(f"PBF computed for {int(np.isfinite(pbf).sum())} / {len(ecomp)} "
          f"({time.time()-t0:.0f}s)", flush=True)

    mask = ((~ecomp.in_robin_library) & ecomp.in_domain
            & (~ecomp.label_ambiguous) & ecomp.dedup_keep & np.isfinite(pbf)).to_numpy()
    y = ecomp.loc[mask, "y_external"].to_numpy()
    s_pbf = -ecomp.loc[mask, "pbf"].to_numpy()          # flatter predicted more active
    rows = [dict(score="pbf_unfitted", fitted=False, direction="-PBF", **metrics(y, s_pbf))]
    for cell in ["F-RNA-vs-silent", "F-RNA-primary"]:
        s = ecomp.loc[mask, f"pred_{cell}"].to_numpy()
        rows.append(dict(score=f"desc207_{cell}", fitted=True, direction="model", **metrics(y, s)))
        rows.append(dict(score=f"pbf_unfitted minus desc207_{cell}", fitted=None,
                         direction="paired", n=int(len(y)), **paired_delta(y, s_pbf, s)))
    # is the fitted model adding anything over the single descriptor it leans on?
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUT, "t6h_shape_baseline.csv"), index=False)
    pd.set_option("display.width", 220)
    print(out.to_string(index=False), flush=True)

    # ---- block and model, separated, on the 438-row cell ----
    cells = build_cells(REPO, C)
    cell = cells["F-RNA-primary"]
    idx, ytr = cell["idx"], cell["y"]
    from rdkit.Chem import rdFingerprintGenerator
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    Xe_fp = np.stack([gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(s))
                      for s in ecomp["smiles_parent"].astype(str)]).astype(np.float32)
    from rdkit.Chem import Descriptors
    DESC = dict(Descriptors.descList)
    Xe_desc = pd.DataFrame([{n: float(DESC[n](Chem.MolFromSmiles(s))) for n in C["desc_names"]}
                            for s in ecomp["smiles_parent"].astype(str)])[C["desc_names"]] \
        .to_numpy(dtype=np.float32)
    BLOCKS = {"desc207": (C["Xdesc"][idx], Xe_desc),
              "ecfp4": (C["Xfp"][idx].astype(np.float32), Xe_fp)}
    brows = []
    for bname, (Xtr, Xte) in BLOCKS.items():
        for mname in ["ebm", "hgb"]:
            m = (ExplainableBoostingClassifier(random_state=0, **EBM_KW) if mname == "ebm"
                 else HistGradientBoostingClassifier(early_stopping=False, random_state=0))
            m.fit(Xtr, ytr)
            p = m.predict_proba(Xte)[:, 1][mask]
            brows.append(dict(train_cell="F-RNA-primary", block=bname, model=mname,
                              n_features=int(Xtr.shape[1]), **metrics(y, p)))
            print(f"  {bname:8s} {mname:4s} auroc {brows[-1]['auroc']:.4f} "
                  f"auprc {brows[-1]['auprc']:.4f} ({time.time()-t0:.0f}s)", flush=True)
    pd.DataFrame(brows).to_csv(os.path.join(OUT, "t6h_block_model.csv"), index=False)
    print(pd.DataFrame(brows).to_string(index=False))
