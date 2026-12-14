#!/usr/bin/env python3
"""Phase 2 step 2 — ligand-only rankers on the three tasks.

Tasks (see prereg.md):
  F         fold selectivity, all complete-case compounds, label = hits >=1 of 14 quadruplexes
  W-target  within-fold, G4 binders only, 14 tasks, label = hits target T
  W-pair    within-fold, XOR compounds only, 91 tasks, label = hits A not B
Representations: ecfp (Morgan r=2, 2048b), desc (RDKit 2D), geom3d (RDKit 3D geometry).
Protocol: GroupKFold(5) on Murcko scaffold, 10 seeds, out-of-fold predictions pooled per seed.

Run with:
    OMP_NUM_THREADS=1 python3 -I phase2_baselines.py <cache_dir> <out_dir> [n_jobs]
"""
import sys, os, json, time, itertools
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from multiprocessing import Pool

from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import GroupKFold, KFold
from sklearn.metrics import roc_auc_score, average_precision_score

CACHE, OUT = sys.argv[1], sys.argv[2]
NJOBS = int(sys.argv[3]) if len(sys.argv) > 3 else 4
os.makedirs(OUT, exist_ok=True)
SEEDS = list(range(10))
NSPLIT = 5
MIN_POS_PER_FOLD = 3

d = np.load(os.path.join(CACHE, "phase2_features.npz"), allow_pickle=True)
H = d["H"]                       # n x 14 hit matrix
TGT = list(d["targets"])
SCAF = d["scaffold"].astype(str)
REPS = {"ecfp": d["Xfp"].astype(np.float32), "desc": d["Xdesc"], "geom3d": d["X3d"]}
HAS3D = d["has3d"]
NB = H.sum(1)                    # quadruplexes hit, per compound
BINDER = NB > 0


def metrics(y, s):
    """Ranker metrics. No accuracy, no F1 — nothing acts on a yes/no label."""
    y = np.asarray(y); s = np.asarray(s)
    n, npos = len(y), int(y.sum())
    base = npos / n
    out = {"n": n, "n_pos": npos, "base_rate": round(base, 6),
           "auroc": round(float(roc_auc_score(y, s)), 4),
           "auprc": round(float(average_precision_score(y, s)), 4)}
    out["auprc_lift"] = round(out["auprc"] / base, 3) if base else None
    order = np.argsort(-s, kind="stable")
    k = max(1, int(round(0.10 * n)))
    out["ef10"] = round(float(y[order[:k]].mean() / base), 3) if base else None
    cum = np.cumsum(y[order])
    want = min(10, npos)
    idx = np.searchsorted(cum, want) + 1
    out["screen_for_10"] = int(idx) if want == 10 else None
    return out


def _fit_fold(X, y, tr, te, seed):
    clf = HistGradientBoostingClassifier(early_stopping=True, random_state=seed)
    clf.fit(X[tr], y[tr])
    return clf.predict_proba(X[te])[:, 1]


def run_cell(X, y, groups, split="scaffold", permute=False):
    """Pooled out-of-fold metrics, one value per seed. Returns None if underpowered."""
    y = np.asarray(y).astype(int)
    if y.sum() < MIN_POS_PER_FOLD * NSPLIT or (len(y) - y.sum()) < MIN_POS_PER_FOLD * NSPLIT:
        return None
    if split == "scaffold":
        if len(set(groups)) < NSPLIT:
            return None
        folds = list(GroupKFold(n_splits=NSPLIT).split(X, y, groups))
    else:
        folds = list(KFold(n_splits=NSPLIT, shuffle=True, random_state=0).split(X))
    if min(int(y[te].sum()) for _, te in folds) < 1:
        return None
    per_seed = []
    for seed in SEEDS:
        yy = y
        if permute:
            yy = np.random.default_rng(1000 + seed).permutation(y)
        s = np.empty(len(y), dtype=float)
        bad = False
        for tr, te in folds:
            if yy[tr].sum() < 1 or yy[tr].sum() == len(tr):
                bad = True
                break
            s[te] = _fit_fold(X, yy, tr, te, seed)
        if bad:
            continue
        try:
            per_seed.append(metrics(yy, s))
        except ValueError:
            continue
    if not per_seed:
        return None
    agg = {"n": per_seed[0]["n"], "n_pos": per_seed[0]["n_pos"],
           "base_rate": per_seed[0]["base_rate"], "n_seeds": len(per_seed)}
    for k in ("auroc", "auprc", "auprc_lift", "ef10", "screen_for_10"):
        v = [p[k] for p in per_seed if p[k] is not None]
        if v:
            agg[k] = round(float(np.mean(v)), 4)
            agg[k + "_min"] = round(float(np.min(v)), 4)
            agg[k + "_max"] = round(float(np.max(v)), 4)
    return agg


def subset(mask, rep):
    X = REPS[rep]
    if rep == "geom3d":
        mask = mask & HAS3D
    return np.where(mask)[0], X


def job(spec):
    kind, rep, key, mask, y_full, permute, split = spec
    idx, X = subset(mask, rep)
    r = run_cell(X[idx], y_full[idx], SCAF[idx], split=split, permute=permute)
    return (kind, rep, key, permute, split, r)


# ---------------- task definitions ----------------
jobs = []

# Task F — fold selectivity, every complete-case compound
allmask = np.ones(len(H), dtype=bool)
yF = BINDER.astype(int)
for rep in REPS:
    for perm in (False, True):
        jobs.append(("F", rep, "any_G4", allmask, yF, perm, "scaffold"))
jobs.append(("F_random", "ecfp", "any_G4", allmask, yF, False, "random"))
jobs.append(("F_random", "desc", "any_G4", allmask, yF, False, "random"))

# Task W-target — within-fold, binders only
for j, t in enumerate(TGT):
    y = H[:, j].astype(int)
    for rep in REPS:
        jobs.append(("W-target", rep, t, BINDER, y, False, "scaffold"))
    jobs.append(("W-target", "ecfp", t, BINDER, y, True, "scaffold"))
    # monogamous control: binders hitting exactly one quadruplex
    jobs.append(("W-target-mono", "ecfp", t, NB == 1, y, False, "scaffold"))

# Task W-pair — within-fold, XOR compounds only
PAIRS = list(itertools.combinations(range(len(TGT)), 2))
for i, j in PAIRS:
    key = f"{TGT[i]}|{TGT[j]}"
    xor = (H[:, i] != H[:, j]) & ((H[:, i] + H[:, j]) == 1)
    y = H[:, i].astype(int)
    for rep in REPS:
        jobs.append(("W-pair", rep, key, xor, y, False, "scaffold"))
    jobs.append(("W-pair", "ecfp", key, xor, y, True, "scaffold"))

if __name__ == "__main__":
    t0 = time.time()
    print(f"{len(jobs)} cells on {NJOBS} workers", flush=True)
    with Pool(NJOBS) as pool:
        res = []
        for n, r in enumerate(pool.imap_unordered(job, jobs, chunksize=1), 1):
            res.append(r)
            if n % 25 == 0:
                print(f"  {n}/{len(jobs)}  {time.time()-t0:.0f}s", flush=True)

    rows = []
    for kind, rep, key, perm, split, r in res:
        row = {"task": kind, "representation": rep, "unit": key,
               "labels": "permuted" if perm else "real", "split": split}
        if r is None:
            row["status"] = "skipped_underpowered"
        else:
            row["status"] = "ok"
            row.update(r)
        rows.append(row)
    import pandas as pd
    df = pd.DataFrame(rows).sort_values(["task", "representation", "labels", "unit"])
    df.to_csv(os.path.join(OUT, "phase2_cells.csv"), index=False)
    print(f"wrote {len(df)} rows in {time.time()-t0:.0f}s")
