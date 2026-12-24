"""Measure the three candidate error-bar axes on identical data.

The question this answers: when a table in this project says "AUROC 0.6653
(0.6358-0.6837)", what is that interval over, and is it the right thing?

Three axes, all on the same cell, the same rows, the same feature block:

  A. classifier seed, early stopping ON   -- the condition the committed
     Phase 2 tables were produced under. The internal validation split of
     HistGradientBoostingClassifier is drawn from `random_state`, so the
     fit is stochastic and the seed range is non-zero.
  B. classifier seed, early stopping OFF  -- removes the only stochastic
     component. Any remaining spread is numerical noise.
  C. scaffold partition                   -- which scaffold groups land in
     which fold. This is the axis a held-out-scaffold claim is about.

Axes A and B hold the partition fixed at partition(groups, 0); axis C holds
the seed fixed at 0. So each axis varies exactly one thing.

Usage: h1_error_bar_axes.py REPO CACHE OUT [N_SEEDS] [N_PARTITIONS]
"""
import os
import sys
import json
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

REPO, CACHE, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
NSEED = int(sys.argv[4]) if len(sys.argv) > 4 else 10
NPART = int(sys.argv[5]) if len(sys.argv) > 5 else 50

sys.argv = [sys.argv[0], REPO, CACHE, OUT, "1", str(NPART)]
import s1_spine as S  # noqa: E402  (argv must be set first)

from sklearn.ensemble import HistGradientBoostingClassifier  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402

BLOCK = "desc207"
TASKS = {"F-RNA-primary": S.M_PRIMARY, "F-RNA-vs-silent": S.M_SILENT}


def oof(X, y, folds, seed, early):
    s = np.empty(len(y), dtype=float)
    for tr, te in folds:
        m = HistGradientBoostingClassifier(early_stopping=early, random_state=seed)
        m.fit(X[tr], y[tr])
        s[te] = m.predict_proba(X[te])[:, 1]
    return float(roc_auc_score(y, s))


def main():
    t0 = time.time()
    Xall, _ = S.BLOCKS[BLOCK]
    rows = []
    for task, mask in TASKS.items():
        keep = mask & np.isfinite(Xall).all(axis=1)
        X = Xall[keep]
        y = S.Y[keep]
        g = S.SCAF[keep]
        fixed = S.partition(g, 0)
        print(f"=== {task}  n={len(y)}  pos={int(y.sum())}", flush=True)

        for seed in range(NSEED):
            a = oof(X, y, fixed, seed, True)
            rows.append(dict(task=task, axis="seed_early_stopping_on",
                             index=seed, auroc=round(a, 6)))
            print(f"  A seed {seed:2d}  {a:.4f}   ({time.time()-t0:.0f}s)", flush=True)

        for seed in range(NSEED):
            a = oof(X, y, fixed, seed, False)
            rows.append(dict(task=task, axis="seed_early_stopping_off",
                             index=seed, auroc=round(a, 6)))
            print(f"  B seed {seed:2d}  {a:.4f}   ({time.time()-t0:.0f}s)", flush=True)

        for r in range(NPART):
            a = oof(X, y, S.partition(g, r), 0, False)
            rows.append(dict(task=task, axis="scaffold_partition",
                             index=r, auroc=round(a, 6)))
            print(f"  C part {r:2d}  {a:.4f}   ({time.time()-t0:.0f}s)", flush=True)

    os.makedirs(OUT, exist_ok=True)
    import csv
    with open(os.path.join(OUT, "h1_error_bar_axes.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, ["task", "axis", "index", "auroc"])
        w.writeheader()
        w.writerows(rows)

    summ = {}
    for task in TASKS:
        for axis in ("seed_early_stopping_on", "seed_early_stopping_off",
                     "scaffold_partition"):
            v = [r["auroc"] for r in rows if r["task"] == task and r["axis"] == axis]
            if not v:
                continue
            summ[f"{task}|{axis}"] = dict(
                n=len(v), mean=round(float(np.mean(v)), 4),
                sd=round(float(np.std(v)), 4),
                lo=round(float(min(v)), 4), hi=round(float(max(v)), 4),
                spread=round(float(max(v) - min(v)), 4))
    with open(os.path.join(OUT, "h1_error_bar_axes.json"), "w") as fh:
        json.dump(summ, fh, indent=2)
    for k, v in summ.items():
        print(f"{k:48s} n={v['n']:<3d} mean {v['mean']:.4f}  sd {v['sd']:.4f}  "
              f"spread {v['spread']:.4f}", flush=True)
    print(f"H1 DONE {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
