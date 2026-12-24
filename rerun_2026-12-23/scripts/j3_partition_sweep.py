"""How many scaffold partitions are enough? Measure it instead of asserting it.

`results_error_bars.md` asserted that "50 is where the variance of the mean
stops moving materially on these cells". That sentence cannot be right as
written: the standard error of a mean falls as 1/sqrt(N) and never stops
moving. The defensible question is the one a reviewer would actually ask --
*is N large enough that the error on the reported mean is small next to the
smallest difference the project claims?* -- so that is what this measures.

Runs `desc207` on both cells over 75 partitions with the deterministic
settings used throughout (early_stopping=False, seed 0), then reports, for
N = 5, 10, 20, 30, 40, 50, 75:

  mean(N)      the estimate itself, to show how far it still drifts
  sd(N)        the spread across partitions, which should settle
  sem(N)       sd/sqrt(N), the error on the reported mean
  drift        |mean(N) - mean(75)|, how wrong stopping at N would have been

Partitions 0-49 reproduce `h1_error_bar_axes.csv` exactly if the pipeline is
deterministic, which is a free check on both scripts.

Usage: j3_partition_sweep.py REPO CACHE OUT [NMAX] [WORKERS]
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
NMAX = int(sys.argv[4]) if len(sys.argv) > 4 else 75
WORKERS = int(sys.argv[5]) if len(sys.argv) > 5 else 6

sys.argv = [sys.argv[0], REPO, CACHE, OUT, "1", str(NMAX)]
import s1_spine as S  # noqa: E402

from sklearn.ensemble import HistGradientBoostingClassifier  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402

BLOCK = "desc207"
GRID_N = (5, 10, 20, 30, 40, 50, 75)
# the smallest paired effects this project reports, for the precision criterion
CLAIMS = {"desc+intensive - desc207 (primary)": 0.0108,
          "ecfp - desc207 (primary, 50 partitions)": 0.0133,
          "EBM - HistGB desc207 (primary)": 0.0386}
TASKS = ("F-RNA-primary", "F-RNA-vs-silent")


def _cell(task):
    mask = S.M_PRIMARY if task == "F-RNA-primary" else S.M_SILENT
    X, _ = S.BLOCKS[BLOCK]
    keep = mask & np.isfinite(X).all(axis=1)
    return X[keep], S.Y[keep], S.SCAF[keep]


def one(args):
    task, r = args
    X, y, g = _cell(task)
    s = np.empty(len(y), dtype=float)
    for tr, te in S.partition(g, r):
        m = HistGradientBoostingClassifier(early_stopping=False, random_state=0)
        m.fit(X[tr], y[tr])
        s[te] = m.predict_proba(X[te])[:, 1]
    return task, r, float(roc_auc_score(y, s))


def main():
    t0 = time.time()
    jobs = [(t, r) for t in TASKS for r in range(NMAX)]
    vals = {t: {} for t in TASKS}
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        for task, r, a in ex.map(one, jobs):
            vals[task][r] = a
            if len(vals[task]) % 25 == 0:
                print(f"  {task}: {len(vals[task])}/{NMAX}  ({time.time()-t0:.0f}s)",
                      flush=True)

    # free check against h1
    try:
        prev = {}
        with open(os.path.join(OUT, "h1_error_bar_axes.csv")) as fh:
            for row in csv.DictReader(fh):
                if row["axis"] == "scaffold_partition":
                    prev[(row["task"], int(row["index"]))] = float(row["auroc"])
        diffs = [abs(vals[t][r] - prev[(t, r)])
                 for t in TASKS for r in range(50) if (t, r) in prev]
        if diffs:
            print(f"\nreproduction of h1 partitions 0-49: max |diff| = {max(diffs):.2e} "
                  f"over {len(diffs)} cells", flush=True)
    except FileNotFoundError:
        pass

    rows = []
    for task in TASKS:
        v = np.array([vals[task][r] for r in range(NMAX)])
        full = float(v.mean())
        print(f"\n--- {task} / {BLOCK} ---", flush=True)
        print(f"{'N':>4} {'mean':>8} {'sd':>8} {'sem':>8} {'drift vs 75':>12}", flush=True)
        for n in GRID_N:
            if n > NMAX:
                continue
            w = v[:n]
            m, sd = float(w.mean()), float(w.std(ddof=1))
            sem = sd / np.sqrt(n)
            rows.append(dict(task=task, block=BLOCK, n_partitions=n,
                             mean=round(m, 6), sd=round(sd, 6),
                             sem=round(float(sem), 6),
                             drift_vs_max=round(abs(m - full), 6)))
            print(f"{n:>4} {m:>8.4f} {sd:>8.4f} {sem:>8.4f} {abs(m-full):>12.4f}",
                  flush=True)
        sem50 = [r["sem"] for r in rows if r["task"] == task and r["n_partitions"] == 50]
        if sem50:
            print(f"  at N=50 the error on the mean is {sem50[0]:.4f}; smallest "
                  f"claimed effect {min(CLAIMS.values()):.4f} is "
                  f"{min(CLAIMS.values())/sem50[0]:.1f}x larger", flush=True)

    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "j3_partition_sweep.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, ["task", "block", "n_partitions", "mean", "sd",
                                "sem", "drift_vs_max"])
        w.writeheader()
        w.writerows(rows)
    with open(os.path.join(OUT, "j3_partition_values.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["task", "partition", "auroc"])
        for task in TASKS:
            for r in range(NMAX):
                w.writerow([task, r, round(vals[task][r], 6)])
    print(f"\nJ3 DONE {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
