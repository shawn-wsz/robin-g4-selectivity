"""Run E2's missing permutation control in parallel: F-RNA-vs-silent x ecfp.

That cell is the only one of the four where nested tuning helped (+0.0315 on
every partition), and it is the only one whose shuffled-label control had not
run -- the sequential item-E job reaches it only after four more real
partitions at ~2.2 h each. Since a leak would be the alternative explanation
for precisely that cell's gain, the control is worth having early.

This runs the three permuted partitions concurrently, calling item E's own
flat_oof and nested_oof so the numbers are produced by identical code, with
the same label permutation `default_rng(5000 + r)`. Output goes to its own
file to avoid interleaved writes with the running job; merge is by the same
(task, block, labels, partition) key.

Usage: j2_perm_control.py REPO CACHE OUT [WORKERS]
"""
import csv
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

REPO, CACHE, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
WORKERS = int(sys.argv[4]) if len(sys.argv) > 4 else 3

sys.argv = [sys.argv[0], REPO, CACHE, OUT, "1", "3", "10"]
import e_replication as E  # noqa: E402
import s1_spine as S  # noqa: E402

from sklearn.metrics import roc_auc_score  # noqa: E402

TASK = "F-RNA-vs-silent"
BLOCK = "ecfp"
PARTITIONS = (0, 1, 2)


def one(r):
    t0 = time.time()
    mm = S.M_SILENT & S.INT_OK
    idx = np.where(mm)[0]
    g, y_real = S.SCAF[idx], S.Y[idx]
    X = S.BLOCKS[BLOCK][0][idx]
    folds = S.partition(g, r)
    y = np.random.default_rng(5000 + r).permutation(y_real)
    if min(int(y[te].sum()) for _, te in folds) < 1:
        return None
    af = float(roc_auc_score(y, E.flat_oof(X, y, folds)))
    sn, picks = E.nested_oof(X, y, g, folds, r)
    an = float(roc_auc_score(y, sn))
    return dict(
        task=TASK, block=BLOCK, labels="permuted", partition=r, pad="",
        n=len(idx), n_pos=int(y.sum()),
        auroc_flat=round(af, 6), auroc_nested=round(an, 6),
        selected_settings="|".join(
            "lr=%g,ml=%d,l2=%g" % (p.get("learning_rate", 0),
                                   p.get("max_leaf_nodes", 0),
                                   p.get("l2_regularization", 0))
            for p in picks),
        seconds=round(time.time() - t0, 1))


def main():
    t0 = time.time()
    print(f"{TASK} x {BLOCK}, permuted labels, partitions {PARTITIONS}", flush=True)
    rows = []
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        for res in ex.map(one, PARTITIONS):
            if res is None:
                continue
            rows.append(res)
            print("  p%-2d flat %.4f nested %.4f  (%.0fs each, %.0fs wall)"
                  % (res["partition"], res["auroc_flat"], res["auroc_nested"],
                     res["seconds"], time.time() - t0), flush=True)

    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, "e2_perm_control_variant_ecfp.csv")
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, ["task", "block", "labels", "partition", "pad", "n",
                                "n_pos", "auroc_flat", "auroc_nested",
                                "selected_settings", "seconds"])
        w.writeheader()
        w.writerows(sorted(rows, key=lambda d: d["partition"]))
    print("wrote", p, flush=True)
    if rows:
        fl = [r["auroc_flat"] for r in rows]
        ne = [r["auroc_nested"] for r in rows]
        print("  flat   %.4f +/- %.4f" % (np.mean(fl), np.std(fl)), flush=True)
        print("  nested %.4f +/- %.4f" % (np.mean(ne), np.std(ne)), flush=True)
        print("  nested - flat %+.4f" % (np.mean(ne) - np.mean(fl)), flush=True)
    print("J2 DONE %.0fs" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
