#!/usr/bin/env python3
"""Plan v5 §1, control 1 of 4: the receptor one-hot.

The other three controls run inside s1_spine.py.  This one cannot: the pooled fold
label is one bit per compound, so there is no receptor to one-hot.  The control
only has meaning on the LONG form of the fold axis -- one row per (compound, RNA
G4 target), label = that compound hit that target -- where it asks the question it
exists to ask: how much of the apparent performance is the model learning which
targets have high hit rates, rather than which compounds bind quadruplexes?

Three blocks on the same long table, same folds, same model:
    ligand_only     the ligand features, receptor identity withheld
    receptor_only   a 6-column one-hot of the target, no ligand information
    ligand+receptor both

Grouping is on Bemis-Murcko scaffold, so a compound's six rows never straddle the
train/test boundary -- without that the receptor-only block would score high for
the trivial reason that the same compound appears on both sides.

    OMP_NUM_THREADS=1 python3 -I s1_receptor_onehot.py <robin_repo> <cache_dir> <out_dir> [npart]
"""
import csv
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

REPO, CACHE, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
NPART = int(sys.argv[4]) if len(sys.argv) > 4 else 10
sys.argv = [sys.argv[0], REPO, CACHE, OUT, "1", str(NPART)]

import numpy as np                                                    # noqa: E402
from sklearn.metrics import roc_auc_score, average_precision_score    # noqa: E402
from sklearn.ensemble import HistGradientBoostingClassifier           # noqa: E402
import s1_spine as S                                                  # noqa: E402


def main():
    t0 = time.time()
    os.makedirs(OUT, exist_ok=True)
    i_rna = [S.TGT.index(t) for t in S.RNA_G4]

    # Compounds eligible for the long form: the declared variant's pool, so the
    # negative class is the same "hits nothing" set section 1 uses.
    mm = S.M_SILENT & S.INT_OK
    idx = np.where(mm)[0]
    Xlig = S.BLOCKS["desc+intensive"][0][idx]
    scaf = S.SCAF[idx]
    Hs = S.H[idx][:, i_rna]

    nC, nT = len(idx), len(i_rna)
    # Long form: compound-major, so row r = compound r // nT, target r % nT.
    rep = np.repeat(np.arange(nC), nT)
    tcol = np.tile(np.arange(nT), nC)
    y = (Hs[rep, tcol] > 0).astype(int)
    g = scaf[rep]
    onehot = np.zeros((len(y), nT), dtype=np.float32)
    onehot[np.arange(len(y)), tcol] = 1.0
    XL = Xlig[rep]

    blocks = {"ligand_only": XL,
              "receptor_only": onehot,
              "ligand+receptor": np.hstack([XL, onehot])}

    per_target = {S.RNA_G4[j]: float((Hs[:, j] > 0).mean()) for j in range(nT)}
    print("long table %d rows = %d compounds x %d targets, %d positive (%.4f)"
          % (len(y), nC, nT, int(y.sum()), y.mean()), flush=True)
    print("per-target hit rate in this pool: "
          + ", ".join("%s %.4f" % (k, v) for k, v in sorted(per_target.items())), flush=True)

    fields = ["task", "block", "partition", "n", "n_pos", "base_rate", "auroc",
              "auprc", "auprc_lift", "n_features"]
    path = os.path.join(OUT, "s1_receptor_onehot_cells.csv")
    done = set()
    if os.path.exists(path):
        for r in csv.DictReader(open(path)):
            done.add((r["block"], r["partition"]))
    else:
        with open(path, "w", newline="") as f:
            csv.DictWriter(f, fields).writeheader()
    fh = open(path, "a", newline="")
    W = csv.DictWriter(fh, fields, extrasaction="ignore")

    for block, X in blocks.items():
        for r in range(NPART):
            if (block, str(r)) in done:
                continue
            folds = S.partition(g, r)
            s = np.empty(len(y), dtype=float)
            for tr, te in folds:
                m = HistGradientBoostingClassifier(early_stopping=False, random_state=0)
                m.fit(X[tr], y[tr])
                s[te] = m.predict_proba(X[te])[:, 1]
            a = float(roc_auc_score(y, s))
            ap = float(average_precision_score(y, s))
            W.writerow(dict(task="F-RNA-long", block=block, partition=r, n=len(y),
                            n_pos=int(y.sum()), base_rate=round(float(y.mean()), 6),
                            auroc=round(a, 6), auprc=round(ap, 6),
                            auprc_lift=round(ap / y.mean(), 4), n_features=X.shape[1]))
            fh.flush()
            print("  %-16s p%-2d auroc %.4f  (%.0fs)" % (block, r, a, time.time() - t0),
                  flush=True)
    fh.close()
    print("done in %.0fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
