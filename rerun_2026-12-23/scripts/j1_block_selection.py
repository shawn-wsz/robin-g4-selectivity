"""Make the feature-block choice honest, and extend the per-block cells to 50 partitions.

The criticism this answers: the head-to-head table reports this project's
*best* feature block against one published number per competitor. Picking the
best of five after seeing the test score is a selection the competitors did not
get, so part of the margin is that selection rather than the method.

The fix is the same one item E2 applied to hyperparameters: move the choice
inside the cross-validation loop. For each outer fold, the block is chosen by an
inner cross-validation on the training part only, then fitted and scored on the
untouched test part. The resulting number is what a reader gets if they run this
pipeline on new data -- no block was chosen with knowledge of the test rows.

Phase 1  per-block outer AUROC over NPART partitions (extends the spine's 10).
Phase 2  nested block selection, inner 4-fold grouped on scaffold, same outer
         folds as phase 1, so the two are paired partition by partition.

Partitions are sharded across independent OS processes rather than a worker
pool: `interpret`'s native EBM code does not survive being forked, so each
shard is its own interpreter writing its own CSV, merged afterwards by
partition index.

Usage: j1_block_selection.py REPO CACHE OUT PART_START PART_END [TAG]
"""
import csv
import os
import sys
import time
import itertools

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

REPO, CACHE, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
PART_START = int(sys.argv[4])
PART_END = int(sys.argv[5])
TAG = sys.argv[6] if len(sys.argv) > 6 else "s%d_%d" % (PART_START, PART_END)

sys.argv = [sys.argv[0], REPO, CACHE, OUT, "1", str(PART_END)]
import s1_spine as S  # noqa: E402

from sklearn.metrics import roc_auc_score  # noqa: E402

# size_only is a control, not a candidate a researcher would choose between.
CANDIDATES = ["desc207", "intensive", "desc+intensive", "ecfp"]
NINNER = 4
TASK = "F-RNA-primary"


def _cell():
    mask = S.M_PRIMARY
    ok = mask.copy()
    for b in CANDIDATES:
        X, _ = S.BLOCKS[b]
        ok &= np.isfinite(X).all(axis=1)
    return ok


OKMASK = _cell()


def inner_partition(groups, r):
    """Scaffold-grouped split of a training subset into NINNER folds."""
    uniq = np.array(sorted(set(groups)))
    rs = np.random.default_rng(r).permutation(len(uniq))
    a = {u: int(rs[i] % NINNER) for i, u in enumerate(uniq)}
    fa = np.array([a[x] for x in groups])
    return [(np.where(fa != k)[0], np.where(fa == k)[0]) for k in range(NINNER)]


def one_partition(r):
    y = S.Y[OKMASK]
    g = S.SCAF[OKMASK]
    Xs = {b: S.BLOCKS[b][0][OKMASK] for b in CANDIDATES}
    folds = S.partition(g, r)
    out = []

    # --- phase 1: each block on its own, outer folds only -------------------
    for b in CANDIDATES:
        s = S.fit_oof(Xs[b], y, folds, kind="ebm", seed=0)
        out.append(dict(task=TASK, mode="per_block", block=b, partition=r,
                        auroc=round(float(roc_auc_score(y, s)), 6), selected=""))

    # --- phase 2: block chosen inside each outer fold -----------------------
    pred = np.empty(len(y), dtype=float)
    picks = []
    for k, (tr, te) in enumerate(folds):
        ifolds = inner_partition(g[tr], 10_000 * r + k)
        best, best_a = None, -1.0
        for b in CANDIDATES:
            si = S.fit_oof(Xs[b][tr], y[tr], ifolds, kind="ebm", seed=0)
            a = float(roc_auc_score(y[tr], si))
            if a > best_a:
                best, best_a = b, a
        picks.append(best)
        m = S.ExplainableBoostingClassifier(random_state=0, n_jobs=1,
                                            interactions=0, outer_bags=8)
        m.fit(Xs[best][tr], y[tr])
        pred[te] = m.predict_proba(Xs[best][te])[:, 1]
    out.append(dict(task=TASK, mode="nested_selection", block="(chosen)",
                    partition=r, auroc=round(float(roc_auc_score(y, pred)), 6),
                    selected="|".join(picks)))
    return out


def main():
    t0 = time.time()
    y = S.Y[OKMASK]
    print(f"cell {TASK}: n={OKMASK.sum()} pos={int(y.sum())} "
          f"candidates={CANDIDATES} partitions {PART_START}..{PART_END-1}", flush=True)
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, f"j1_block_selection_{TAG}.csv")
    fh = open(path, "w", newline="")
    w = csv.DictWriter(fh, ["task", "mode", "block", "partition", "auroc", "selected"])
    w.writeheader()
    for r in range(PART_START, PART_END):
        res = one_partition(r)
        w.writerows(res)
        fh.flush()
        print(f"  partition {r:2d} ({time.time()-t0:.0f}s)  "
              + "  ".join(f"{d['block']}={d['auroc']:.4f}" for d in res), flush=True)
    fh.close()
    print(f"J1 SHARD {TAG} DONE {time.time()-t0:.0f}s -> {path}", flush=True)


if __name__ == "__main__":
    main()
