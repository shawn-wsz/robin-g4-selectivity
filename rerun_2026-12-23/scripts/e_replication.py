#!/usr/bin/env python3
"""Plan v5 item E — 50-partition replication (E1) and nested cross-validation (E2, E3).

Pre-registered in ../prereg_e_replication.md, committed before any number here existed.

Imports s1_spine for the data, the blocks, the partitioner and the metric functions, so that
item E sees exactly the same matrices §1 saw and no featurisation is written twice.

    OMP_NUM_THREADS=1 python3 -I e_replication.py <robin_repo> <cache_dir> <out_dir> \
        [n_jobs] [n_partitions_E1] [n_partitions_E2]

Writes <out_dir>/e1_replication_cells.csv, e2_nested_cells.csv, e_summary.md
"""
import csv
import itertools
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

REPO, CACHE, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
NJOBS = int(sys.argv[4]) if len(sys.argv) > 4 else 4
NP1 = int(sys.argv[5]) if len(sys.argv) > 5 else 50
NP2 = int(sys.argv[6]) if len(sys.argv) > 6 else 10

# s1_spine reads sys.argv at import and builds the matrices; give it the same three.
sys.argv = [sys.argv[0], REPO, CACHE, OUT, str(NJOBS), str(max(NP1, NP2))]
import numpy as np                                                    # noqa: E402
from sklearn.metrics import roc_auc_score                             # noqa: E402
from sklearn.ensemble import HistGradientBoostingClassifier           # noqa: E402
import s1_spine as S                                                  # noqa: E402

# --- E2's grid, 12 points, fixed in the prereg and not changed here. ---
GRID = [dict(learning_rate=lr, max_leaf_nodes=ml, l2_regularization=l2)
        for lr, ml, l2 in itertools.product((0.03, 0.1), (15, 31, 63), (0.0, 1.0))]
FIXED = dict(max_iter=300, early_stopping=False, min_samples_leaf=20, random_state=0)
# The two blocks the project's conclusions rest on.
E2_BLOCKS = ("desc+intensive", "ecfp")
NSPLIT_INNER = 4


def hgb(**kw):
    p = dict(FIXED)
    p.update(kw)
    return HistGradientBoostingClassifier(**p)


def inner_partition(groups, r, nsplit):
    """GroupKFold-by-hash on scaffold, the same construction s1_spine.partition uses,
    but with its own split count so the inner loop is grouped too."""
    uniq = np.array(sorted(set(groups)))
    rs = np.random.default_rng(r).permutation(len(uniq))
    a = {u: int(rs[i] % nsplit) for i, u in enumerate(uniq)}
    fa = np.array([a[x] for x in groups])
    return [(np.where(fa != k)[0], np.where(fa == k)[0]) for k in range(nsplit)]


def flat_oof(X, y, folds):
    s = np.empty(len(y), dtype=float)
    for tr, te in folds:
        m = hgb()
        m.fit(X[tr], y[tr])
        s[te] = m.predict_proba(X[te])[:, 1]
    return s


def nested_oof(X, y, g, folds, inner_seed):
    """Outer fold scored once under the setting its own inner loop selected.
    Returns (oof scores, [selected setting per outer fold])."""
    s = np.empty(len(y), dtype=float)
    picks = []
    for k, (tr, te) in enumerate(folds):
        ifolds = inner_partition(g[tr], inner_seed * 100 + k, NSPLIT_INNER)
        best, best_auc = None, -1.0
        for gp in GRID:
            vals = []
            for itr, ite in ifolds:
                yy = y[tr][itr]
                if not (0 < yy.sum() < len(yy)) or y[tr][ite].sum() in (0, len(ite)):
                    continue
                m = hgb(**gp)
                m.fit(X[tr][itr], yy)
                vals.append(roc_auc_score(y[tr][ite],
                                          m.predict_proba(X[tr][ite])[:, 1]))
            if vals and float(np.mean(vals)) > best_auc:
                best_auc, best = float(np.mean(vals)), gp
        best = best or {}
        m = hgb(**best)
        m.fit(X[tr], y[tr])
        s[te] = m.predict_proba(X[te])[:, 1]
        picks.append(best)
    return s, picks


def resume(path, fields):
    done = set()
    if os.path.exists(path):
        for r in csv.DictReader(open(path)):
            done.add(tuple(r[k] for k in fields[:5]))
    else:
        with open(path, "w", newline="") as f:
            csv.DictWriter(f, fields).writeheader()
    fh = open(path, "a", newline="")
    return done, fh, csv.DictWriter(fh, fields, extrasaction="ignore")


def main():
    t0 = time.time()
    os.makedirs(OUT, exist_ok=True)
    # The 438-row primary cell runs first: it is the cell the licence claim lives on
    # and it is cheap, so a night that ends early still answers the question that matters.
    tasks = [("F-RNA-primary", S.M_PRIMARY), ("F-RNA-vs-silent", S.M_SILENT)]

    # ---------------- E1: 50-partition replication of the licence claim ----------
    f1 = ["task", "block", "labels", "partition", "pad", "n", "n_pos", "auroc"]
    done1, fh1, W1 = resume(os.path.join(OUT, "e1_replication_cells.csv"), f1)
    for task, mask in tasks:
        mm = mask & S.INT_OK
        idx = np.where(mm)[0]
        g, y = S.SCAF[idx], S.Y[idx]
        for block in ("desc207", "ecfp", "desc+intensive"):
            X = S.BLOCKS[block][0][idx]
            for r in range(NP1):
                key = (task, block, "real", str(r), "")
                if key in done1:
                    continue
                folds = S.partition(g, r)
                if min(int(y[te].sum()) for _, te in folds) < 1:
                    continue
                a = roc_auc_score(y, flat_oof(X, y, folds))
                W1.writerow(dict(task=task, block=block, labels="real", partition=r,
                                 pad="", n=len(idx), n_pos=int(y.sum()),
                                 auroc=round(float(a), 6)))
                fh1.flush()
                print("  E1 %-16s %-15s p%-2d auroc %.4f  (%.0fs)"
                      % (task, block, r, a, time.time() - t0), flush=True)
    fh1.close()

    # ---------------- E2 + E3: nested cross-validation ---------------------------
    f2 = ["task", "block", "labels", "partition", "pad", "n", "n_pos",
          "auroc_flat", "auroc_nested", "selected_settings"]
    done2, fh2, W2 = resume(os.path.join(OUT, "e2_nested_cells.csv"), f2)
    for task, mask in tasks:
        mm = mask & S.INT_OK
        idx = np.where(mm)[0]
        g, y_real = S.SCAF[idx], S.Y[idx]
        for block in E2_BLOCKS:
            X = S.BLOCKS[block][0][idx]
            for labels in ("real", "permuted"):
                npart = NP2 if labels == "real" else min(3, NP2)
                for r in range(npart):
                    key = (task, block, labels, str(r), "")
                    if key in done2:
                        continue
                    folds = S.partition(g, r)
                    y = (y_real if labels == "real"
                         else np.random.default_rng(5000 + r).permutation(y_real))
                    if min(int(y[te].sum()) for _, te in folds) < 1:
                        continue
                    af = roc_auc_score(y, flat_oof(X, y, folds))
                    sn, picks = nested_oof(X, y, g, folds, r)
                    an = roc_auc_score(y, sn)
                    W2.writerow(dict(
                        task=task, block=block, labels=labels, partition=r, pad="",
                        n=len(idx), n_pos=int(y.sum()),
                        auroc_flat=round(float(af), 6), auroc_nested=round(float(an), 6),
                        selected_settings="|".join(
                            "lr=%g,ml=%d,l2=%g" % (p.get("learning_rate", 0),
                                                   p.get("max_leaf_nodes", 0),
                                                   p.get("l2_regularization", 0))
                            for p in picks)))
                    fh2.flush()
                    print("  E2 %-16s %-15s %-9s p%-2d flat %.4f nested %.4f  (%.0fs)"
                          % (task, block, labels, r, af, an, time.time() - t0), flush=True)
    fh2.close()
    print("done in %.0fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
