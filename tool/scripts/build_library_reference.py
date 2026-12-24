#!/usr/bin/env python3
"""Score the whole ROBIN library once, so the tool has a scale to report a score against.

The model's exported curves carry no intercept, so an absolute probability is not available
(see `quadrant/model.py`). A percentile against the library the model was fitted on is both
available and the thing a screening tool actually ranks on, so that is what the tool reports —
and the same pass produces the applicability-domain reference and the nearest-neighbour lookup.

Reads the raw ROBIN repository only; writes into `tool/model/`.

    OMP_NUM_THREADS=1 python3 -I build_library_reference.py <robin_repo> <out_dir> [n_jobs]

Outputs
  library.npz          one artefact: names, SMILES, scores, which compounds scored, heavy
                       atoms, ROBIN quadruplex-hit calls, and packed ECFP4 (Morgan r = 2,
                       2048 bits) on the largest fragment
  library_log.json     counts, failures and timings
"""
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.environ.setdefault("OMP_NUM_THREADS", "1")

from rdkit import Chem, RDLogger  # noqa: E402
from rdkit.Chem import rdFingerprintGenerator  # noqa: E402

from quadrant import terms as T  # noqa: E402
from quadrant.model import Model  # noqa: E402

RDLogger.DisableLog("rdApp.*")

REPO, OUT = sys.argv[1], sys.argv[2]
NJOBS = int(sys.argv[3]) if len(sys.argv) > 3 else 4
os.makedirs(OUT, exist_ok=True)

# The six RNA quadruplex targets the fitted label is built from (s1_spine.py RNA_G4).
RNA_G4 = ["AKTIP", "EWSR1", "NRAS", "TERRA", "Zika3PrimeUTR", "Zika_NS5"]

_MODEL = Model.load(OUT if os.path.exists(os.path.join(OUT, "curves.csv")) else None)
TERM_NAMES = _MODEL.term_names
_gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def one(args):
    """Fingerprint and score one compound.

    The fingerprint needs no conformer, so a compound whose 3D embedding fails still joins the
    applicability-domain reference — refusing to score it is not a reason to pretend the screen
    never held it. Salt handling is the largest fragment on BOTH sides, which is README standing
    rule 7; Phase 5b's committed table desalted the query only, which moves two of nine published
    ligands in the third decimal and changes no in-domain verdict.
    """
    i, smi = args
    try:
        mol = T.parent_mol(smi)
    except Exception:
        return i, None, None, None
    fp = np.packbits(np.frombuffer(
        _gen.GetFingerprintAsNumPy(mol).astype(np.uint8), dtype=np.uint8))
    try:
        mh = T.embed(mol)
        values = T.compute(smi, TERM_NAMES, mol=mol, mh=mh)
        s = _MODEL.score_terms(values, smiles=smi)
        return i, float(s.logit_offset), float(values["heavy_atoms"]), fp
    except Exception:
        return i, None, None, fp


if __name__ == "__main__":
    t0 = time.time()
    hits = pd.read_csv(os.path.join(REPO, "SMM_full_results", "SMM_Target_Hits.csv"))
    cols = [t + "_hit" for t in RNA_G4 if t + "_hit" in hits.columns]
    names = hits["Name"].astype(str).to_numpy()
    smiles = hits["Smile"].astype(str).to_numpy()
    g4hit = hits[cols].fillna(0).to_numpy().sum(1) > 0
    g4known = hits[cols].notna().all(axis=1).to_numpy()
    print(f"library compounds: {len(names)}  "
          f"quadruplex-hit calls available for {int(g4known.sum())}", flush=True)

    scores = np.full(len(names), np.nan, dtype=np.float64)
    heavy = np.full(len(names), np.nan, dtype=np.float32)
    fps = np.zeros((len(names), 256), dtype=np.uint8)
    parsed = np.zeros(len(names), dtype=bool)
    with Pool(NJOBS) as pool:
        for k, (i, sc, nh, fp) in enumerate(
                pool.imap_unordered(one, list(enumerate(smiles)), chunksize=16)):
            if fp is not None:
                fps[i], parsed[i] = fp, True
            if sc is not None:
                scores[i], heavy[i] = sc, nh
            if (k + 1) % 2000 == 0:
                print(f"  {k + 1}/{len(names)}  ({time.time() - t0:.0f}s)", flush=True)

    ok = np.isfinite(scores)
    np.savez_compressed(
        os.path.join(OUT, "library.npz"),
        name=names[parsed].astype(object), smiles=smiles[parsed].astype(object),
        score=scores[parsed].astype(np.float32), scored=ok[parsed],
        heavy_atoms=heavy[parsed], g4_hit=g4hit[parsed], g4_known=g4known[parsed],
        fp=fps[parsed],
    )
    log = {
        "n_library": int(len(names)), "n_parsed": int(parsed.sum()),
        "n_scored": int(ok.sum()),
        "n_no_conformer": int((parsed & ~ok).sum()),
        "n_unparseable": int((~parsed).sum()),
        "n_terms": len(TERM_NAMES),
        "score_quantiles": {q: float(np.quantile(scores[ok], float(q)))
                            for q in ("0.01", "0.25", "0.5", "0.75", "0.99")},
        "fingerprint": "ECFP4 (Morgan r=2, 2048 bits) on the largest fragment",
        "conformer_seed": hex(T.CONFORMER_SEED),
        "seconds": round(time.time() - t0, 1),
    }
    with open(os.path.join(OUT, "library_log.json"), "w") as fh:
        json.dump(log, fh, indent=2)
    print(json.dumps(log, indent=2))
