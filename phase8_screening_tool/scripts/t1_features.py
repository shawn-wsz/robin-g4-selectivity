#!/usr/bin/env python3
"""Plan v7 T1 step 1 - features for the screening tool, from the committed code paths.

The tool must featurise an external library exactly as the model's training cell was
featurised, so this script imports the two committed featurisers rather than restating
them: `phase2_featurize.py` for the 207 RDKit 2D descriptors, the ECFP4 bits and the
Bemis-Murcko scaffold, and `s1_intensive_features.py` for the 17 intensive shape and
planarity terms plus the heavy-atom floor. Any drift between the tool and the model is
therefore a drift in those two files and not in this one.

Three things are written, because the tool needs all three:

  robin   the 19,190 complete-case compounds, with the 224-term matrix the spine fits
  gate    ECFP4 for all 24,572 library rows, which is what the 0.4 Tanimoto floor
          (README standing rule 6) is measured against - the floor is a property of the
          whole library, not of the modelled subset
  library an arbitrary external set of SMILES, desalted and featurised the same way

Salts are stripped to the largest fragment before anything is computed (README standing
rule 7); the committed intensive featuriser expects an already-desalted SMILES, since in
the spine it reads the canonical SMILES that `phase2_featurize.py` wrote.

    OMP_NUM_THREADS=1 python3 -I t1_features.py <robin_repo> <cache_dir> robin [n_jobs]
    OMP_NUM_THREADS=1 python3 -I t1_features.py <robin_repo> <cache_dir> library \\
        <smiles_csv> <tag> [n_jobs]

The library CSV needs an `id`, a `name` and a `smiles` column.
"""
import sys
import os
import json
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import pandas as pd
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))

REPO = sys.argv[1]
CACHE = sys.argv[2]
MODE = sys.argv[3]
if MODE == "library":
    SMILES_CSV, TAG = sys.argv[4], sys.argv[5]
    NJOBS = int(sys.argv[6]) if len(sys.argv) > 6 else 4
else:
    NJOBS = int(sys.argv[4]) if len(sys.argv) > 4 else 4
os.makedirs(CACHE, exist_ok=True)

# ---- the committed featurisers, imported so that the definitions cannot drift ----
# Both read their configuration from sys.argv at import time, which is the pattern
# `j1_block_selection.py` already uses to import the spine.
_argv = list(sys.argv)
sys.path.insert(0, os.path.join(ROOT, "phase2_ligand_only_baselines", "scripts"))
sys.argv = [_argv[0], REPO, CACHE, str(NJOBS)]
import phase2_featurize as P2  # noqa: E402

sys.path.insert(0, os.path.join(ROOT, "rerun_2026-12-23", "scripts"))
sys.argv = [_argv[0], CACHE, str(NJOBS)]
import s1_intensive_features as SI  # noqa: E402

sys.argv = _argv

DESC_NAMES_ALL = [n for n, _ in P2.DESC]
INT_NAMES = list(SI.NAMES)
I_HEAVY = INT_NAMES.index("heavy_atoms")
# The spine's `desc+intensive` block is XDESC plus every intensive term except the
# heavy-atom floor: 207 + 17 = 224, which is what s1_ebm_term_importance.csv holds.
INT_TERMS = [i for i in range(len(INT_NAMES)) if i != I_HEAVY]


def featurise(smiles, njobs, want_3d=True):
    """2D descriptors, ECFP4, scaffold and (optionally) the intensive terms.

    `smiles` is desalted inside row_2d; the intensive terms are then computed on the
    canonical desalted SMILES, matching how the spine reads them.
    """
    with Pool(njobs) as pool:
        res2 = pool.map(P2.row_2d, list(enumerate(smiles)), chunksize=64)
    ok2 = {i: v for i, v in res2 if v is not None}
    n = len(smiles)
    can = np.array([ok2[i][0] if i in ok2 else "" for i in range(n)], dtype=object)
    scaf = np.array([ok2[i][1] if i in ok2 else "" for i in range(n)], dtype=object)
    Xfp = np.zeros((n, P2.FPSIZE), dtype=np.uint8)
    Xdesc_all = np.full((n, len(P2.DESC)), np.nan, dtype=np.float32)
    for i, v in ok2.items():
        Xfp[i] = v[2]
        Xdesc_all[i] = v[3]
    parsed = np.array([i in ok2 for i in range(n)])

    Xint = np.full((n, len(INT_NAMES)), np.nan, dtype=np.float32)
    if want_3d:
        todo = [(i, can[i]) for i in range(n) if parsed[i]]
        with Pool(njobs) as pool:
            res3 = pool.map(SI.row, todo, chunksize=32)
        for i, v in res3:
            if v is not None:
                Xint[i] = v
    int_ok = np.isfinite(Xint).all(1)
    return dict(can=can, scaf=scaf, Xfp=Xfp, Xdesc_all=Xdesc_all, Xint=Xint,
                parsed=parsed, int_ok=int_ok)


def main_robin():
    t0 = time.time()
    SMM = os.path.join(REPO, "SMM_full_results")
    full = P2.full                      # the 19,190 complete-case rows, already built
    print(f"complete-case rows: {len(full)}", flush=True)

    f = featurise(full["Smile"].tolist(), NJOBS, want_3d=True)

    # Drop descriptor columns that are constant or non-finite, exactly as Phase 2 does,
    # so that the surviving set is the same 207 the spine fitted.
    Xd = f["Xdesc_all"]
    finite = np.isfinite(Xd)
    Xd = np.where(finite, Xd, np.nan)
    usable = (np.nanstd(Xd, axis=0) > 0) & (finite.mean(0) > 0.99)
    desc_names = [n for n, u in zip(DESC_NAMES_ALL, usable) if u]
    Xdesc = Xd[:, usable]
    print(f"descriptor columns kept: {Xdesc.shape[1]}", flush=True)

    # ---- labels and the two declared fold cells ----
    seq = pd.read_csv(os.path.join(SMM, "SMM_Sequence_Table_hit_rates.csv"))
    hits = pd.read_csv(os.path.join(SMM, "SMM_Target_Hits.csv"))
    TGT = list(P2.TGT)
    RNA_G4 = ["AKTIP", "EWSR1", "NRAS", "TERRA", "Zika3PrimeUTR", "Zika_NS5"]
    cols = [t + "_hit" for t in TGT]
    H = full[cols].to_numpy(dtype=np.int8)
    names = full["Name"].to_numpy(dtype=object)

    i_rna = [TGT.index(t) for t in RNA_G4]
    nb = H[:, i_rna].sum(1)
    Y = (nb > 0).astype(int)

    rna_non_g4 = sorted(seq.loc[(seq["Biomolecule Type"] == "RNA") &
                                (seq["Structure Type"] != "G-quadruplex"),
                                "Nucleic Acid Target"])
    ng = [t + "_hit" for t in rna_non_g4 if t + "_hit" in hits.columns]
    sub = hits[["Name"] + ng].set_index("Name").dropna(subset=ng)
    pool_ = sub.reindex(names)
    in_pool = pool_[ng].notna().all(axis=1).to_numpy()
    h_ng = np.where(in_pool, pool_[ng].fillna(0).to_numpy().sum(1), np.nan)
    M_PRIMARY = in_pool & ((nb > 0) | (h_ng > 0)) & ((nb > 0) | (H.sum(1) == 0))
    M_SILENT = (nb > 0) | (H.sum(1) == 0)

    # ---- ECFP4 for every library row, which is what the 0.4 floor is measured on ----
    print(f"gate fingerprints for all {len(hits)} library rows", flush=True)
    with Pool(NJOBS) as pool:
        resg = pool.map(P2.row_2d, list(enumerate(hits["Smile"].tolist())), chunksize=128)
    gate_fp, gate_name, gate_smi = [], [], []
    for i, v in resg:
        if v is not None:
            gate_fp.append(v[2])
            gate_name.append(hits["Name"].iloc[i])
            gate_smi.append(v[0])
    gate_fp = np.stack(gate_fp)
    print(f"  parsed {len(gate_fp)} / {len(hits)}", flush=True)

    np.savez_compressed(
        os.path.join(CACHE, "t1_robin.npz"),
        name=names, smiles=f["can"], scaffold=f["scaf"],
        targets=np.array(TGT, dtype=object), rna_g4=np.array(RNA_G4, dtype=object),
        H=H, Y=Y, Xdesc=Xdesc, Xint=f["Xint"], Xfp=f["Xfp"],
        desc_names=np.array(desc_names, dtype=object),
        int_names=np.array(INT_NAMES, dtype=object),
        int_terms=np.array(INT_TERMS), int_ok=f["int_ok"], parsed=f["parsed"],
        m_primary=M_PRIMARY, m_silent=M_SILENT,
        gate_fp=gate_fp, gate_name=np.array(gate_name, dtype=object),
        gate_smiles=np.array(gate_smi, dtype=object),
    )
    log = {
        "rows_complete_case": int(len(full)), "rows_parsed": int(f["parsed"].sum()),
        "rows_intensive_ok": int(f["int_ok"].sum()), "n_desc": int(Xdesc.shape[1]),
        "n_int_terms": len(INT_TERMS), "n_block": int(Xdesc.shape[1]) + len(INT_TERMS),
        "n_primary": int((M_PRIMARY & f["int_ok"]).sum()),
        "n_primary_pos": int(Y[M_PRIMARY & f["int_ok"]].sum()),
        "n_silent": int((M_SILENT & f["int_ok"]).sum()),
        "n_silent_pos": int(Y[M_SILENT & f["int_ok"]].sum()),
        "gate_rows": int(len(gate_fp)), "gate_rows_total": int(len(hits)),
        "seconds": round(time.time() - t0, 1),
    }
    with open(os.path.join(CACHE, "t1_robin_log.json"), "w") as fh:
        json.dump(log, fh, indent=2)
    print(json.dumps(log, indent=2))


def main_library():
    t0 = time.time()
    lib = pd.read_csv(SMILES_CSV)
    for c in ("id", "name", "smiles"):
        if c not in lib.columns:
            raise SystemExit(f"library CSV needs an `{c}` column; has {list(lib.columns)}")
    print(f"library `{TAG}`: {len(lib)} rows", flush=True)
    f = featurise(lib["smiles"].astype(str).tolist(), NJOBS, want_3d=True)
    extra = {}
    # A library drawn from ROBIN carries its own hit calls, which is what lets enrichment
    # be measured rather than projected; they ride along so the scorer can find them.
    for c in ("y", "has_label"):
        if c in lib.columns:
            extra[c] = lib[c].to_numpy()
    np.savez_compressed(
        os.path.join(CACHE, f"t1_library_{TAG}.npz"),
        id=lib["id"].astype(str).to_numpy(dtype=object),
        name=lib["name"].astype(str).to_numpy(dtype=object),
        smiles_in=lib["smiles"].astype(str).to_numpy(dtype=object),
        smiles=f["can"], scaffold=f["scaf"], Xfp=f["Xfp"],
        Xdesc_all=f["Xdesc_all"], Xint=f["Xint"],
        desc_names_all=np.array(DESC_NAMES_ALL, dtype=object),
        int_names=np.array(INT_NAMES, dtype=object),
        parsed=f["parsed"], int_ok=f["int_ok"], **extra,
    )
    log = {"tag": TAG, "rows": int(len(lib)), "parsed": int(f["parsed"].sum()),
           "intensive_ok": int(f["int_ok"].sum()), "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(CACHE, f"t1_library_{TAG}_log.json"), "w") as fh:
        json.dump(log, fh, indent=2)
    print(json.dumps(log, indent=2))


if __name__ == "__main__":
    if MODE == "robin":
        main_robin()
    elif MODE == "library":
        main_library()
    else:
        raise SystemExit("mode must be `robin` or `library`")
