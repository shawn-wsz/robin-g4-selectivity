#!/usr/bin/env python3
"""Shared pieces for plan v7 T6 — cell construction, clustering and the model configuration.

The cell masks below reproduce rerun_2026-12-23/scripts/s1_spine.py exactly, so that T6's
training cells are the cells the project's published numbers were fitted on. If the row counts
this produces differ from the published 438 and 19,035, the results file says so rather than
quietly using different cells.
"""
import os
import numpy as np
import pandas as pd

# The spine EBM, unchanged. Nothing in T6 tunes this.
EBM_KW = dict(n_jobs=1, interactions=0, outer_bags=8)

RNA_G4 = ["AKTIP", "EWSR1", "NRAS", "TERRA", "Zika3PrimeUTR", "Zika_NS5"]


def load_cache(cache_dir):
    """phase2_features.npz, plus s1_intensive.npz when it exists (for the INT_OK row mask)."""
    d = np.load(os.path.join(cache_dir, "phase2_features.npz"), allow_pickle=True)
    out = dict(
        name=d["name"].astype(str), smiles=d["smiles"].astype(str),
        scaffold=d["scaffold"].astype(str), targets=[str(t) for t in d["targets"]],
        H=d["H"], Xfp=d["Xfp"].astype(np.uint8), Xdesc=d["Xdesc"],
        desc_names=[str(x) for x in d["desc_names"]],
        X3d=d["X3d"], has3d=d["has3d"], d3_names=[str(x) for x in d["d3_names"]],
    )
    p = os.path.join(cache_dir, "s1_intensive.npz")
    if os.path.exists(p):
        s = np.load(p, allow_pickle=True)
        out["int_ok"] = s["ok"]
        out["Xint"] = s["X"]
        out["int_names"] = [str(x) for x in s["names"]]
    else:
        out["int_ok"] = np.ones(len(out["name"]), dtype=bool)
        out["int_names"] = None
    return out


def build_cells(robin_repo, C):
    """F-RNA-primary and F-RNA-vs-silent, exactly as s1_spine.py defines them."""
    SMM = os.path.join(robin_repo, "SMM_full_results")
    seq = pd.read_csv(os.path.join(SMM, "SMM_Sequence_Table_hit_rates.csv"))
    rna_non_g4 = sorted(seq.loc[(seq["Biomolecule Type"] == "RNA") &
                                (seq["Structure Type"] != "G-quadruplex"),
                                "Nucleic Acid Target"])
    hits = pd.read_csv(os.path.join(SMM, "SMM_Target_Hits.csv"))
    ng = [t + "_hit" for t in rna_non_g4 if t + "_hit" in hits.columns]
    sub = hits[["Name"] + ng].set_index("Name").dropna(subset=ng)
    pool = sub.reindex(C["name"])
    in_pool = pool[ng].notna().all(axis=1).to_numpy()
    h_ng = np.where(in_pool, pool[ng].fillna(0).to_numpy().sum(1), np.nan)

    H, TGT = C["H"], C["targets"]
    i_rna = [TGT.index(t) for t in RNA_G4]
    nb = H[:, i_rna].sum(1)
    Y = (nb > 0).astype(int)

    M_PRIMARY = in_pool & ((nb > 0) | (h_ng > 0)) & ((nb > 0) | (H.sum(1) == 0))
    M_SILENT = (nb > 0) | (H.sum(1) == 0)

    cells = {}
    for nm, mask in [("F-RNA-primary", M_PRIMARY), ("F-RNA-vs-silent", M_SILENT)]:
        idx = np.where(mask & C["int_ok"])[0]
        cells[nm] = dict(idx=idx, y=Y[idx], scaffold=C["scaffold"][idx],
                         name=C["name"][idx], smiles=C["smiles"][idx])
    return cells


def butina_groups(fp, cutoff=0.4):
    """Butina sphere-exclusion clusters on packed ECFP4 bit vectors.

    Returns a cluster id per row. Distance is 1 - Tanimoto, so `cutoff` is the Tanimoto
    similarity at which two compounds are deemed the same cluster: the same 0.4 the
    applicability-domain floor uses, reused rather than re-invented.
    """
    from rdkit import DataStructs
    from rdkit.ML.Cluster import Butina
    bvs = []
    for row in fp:
        bv = DataStructs.ExplicitBitVect(len(row))
        bv.SetBitsFromList([int(i) for i in np.nonzero(row)[0]])
        bvs.append(bv)
    n = len(bvs)
    dists = []
    for i in range(1, n):
        sims = DataStructs.BulkTanimotoSimilarity(bvs[i], bvs[:i])
        dists.extend(1.0 - s for s in sims)
    cl = Butina.ClusterData(dists, n, 1.0 - cutoff, isDistData=True)
    g = np.empty(n, dtype=object)
    for k, members in enumerate(cl):
        for m in members:
            g[m] = f"c{k}"
    return g


def nn_tanimoto_to_library(fp_query, fp_library, block=512):
    """Max ECFP4 Tanimoto from each query compound to the ROBIN library (standing rule 6)."""
    from rdkit import DataStructs
    lib = []
    for row in fp_library:
        bv = DataStructs.ExplicitBitVect(len(row))
        bv.SetBitsFromList([int(i) for i in np.nonzero(row)[0]])
        lib.append(bv)
    out = np.empty(len(fp_query), dtype=float)
    for i, row in enumerate(fp_query):
        bv = DataStructs.ExplicitBitVect(len(row))
        bv.SetBitsFromList([int(j) for j in np.nonzero(row)[0]])
        out[i] = max(DataStructs.BulkTanimotoSimilarity(bv, lib))
    return out


def bootstrap_ci(y, s, n_boot=2000, seed=0):
    """Percentile bootstrap over test compounds for AUROC and AUPRC."""
    from sklearn.metrics import roc_auc_score, average_precision_score
    rng = np.random.default_rng(seed)
    y = np.asarray(y); s = np.asarray(s)
    au, ap = [], []
    for _ in range(n_boot):
        b = rng.integers(0, len(y), len(y))
        if len(set(y[b].tolist())) < 2:
            continue
        au.append(roc_auc_score(y[b], s[b]))
        ap.append(average_precision_score(y[b], s[b]))
    f = lambda v: (round(float(np.percentile(v, 2.5)), 4), round(float(np.percentile(v, 97.5)), 4))
    return dict(auroc_ci=f(au), auprc_ci=f(ap), n_boot_used=len(au))
