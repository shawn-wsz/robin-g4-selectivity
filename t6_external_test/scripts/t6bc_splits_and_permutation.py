#!/usr/bin/env python3
"""Plan v7 T6-B and T6-C — a second splitting strategy, and the ligand permutation control.

T6-B compares three ways of partitioning the same cell with the model held fixed:
  scaffold   Bemis-Murcko group, the project's incumbent
  random     compound-level, groups ignored      (optimistic reference)
  cluster    Butina sphere-exclusion on ECFP4 at Tanimoto 0.4, whole clusters held out

T6-C permutes the label vector against a fixed feature matrix and refits end to end.

Both run on F-RNA-primary with the desc207 block and the spine EBM, unchanged from
rerun_2026-12-23/scripts/s1_spine.py. Nothing here is tuned.

    OMP_NUM_THREADS=1 python3 -I t6bc_splits_and_permutation.py <robin_repo> <cache_dir> <out_dir> \
        [n_jobs] [n_partitions] [n_permutations]

Writes <out_dir>/t6b_split_strategies.csv, t6b_split_paired.csv, t6c_permutation.csv,
t6c_permutation_summary.json.
"""
import sys, os, json, time, csv
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import pandas as pd
from multiprocessing import Pool
from sklearn.metrics import roc_auc_score, average_precision_score
from interpret.glassbox import ExplainableBoostingClassifier

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t6_common import load_cache, build_cells, butina_groups, EBM_KW

REPO, CACHE, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
NJOBS = int(sys.argv[4]) if len(sys.argv) > 4 else 4
NPART = int(sys.argv[5]) if len(sys.argv) > 5 else 30
NPERM = int(sys.argv[6]) if len(sys.argv) > 6 else 200
os.makedirs(OUT, exist_ok=True)
NSPLIT = 5
AD_FLOOR = 0.4          # standing rule 6, reused as the Butina cutoff; not a new constant


def partition_by_group(groups, r):
    """The project's own grouped partitioner, unchanged from s1_spine.partition."""
    uniq = np.array(sorted(set(groups)))
    rs = np.random.default_rng(r).permutation(len(uniq))
    a = {u: int(rs[i] % NSPLIT) for i, u in enumerate(uniq)}
    fa = np.array([a[x] for x in groups])
    return [(np.where(fa != k)[0], np.where(fa == k)[0]) for k in range(NSPLIT)]


def partition_random(n, r):
    """Compound-level split: every compound is its own group."""
    fa = np.random.default_rng(10_000 + r).permutation(n) % NSPLIT
    return [(np.where(fa != k)[0], np.where(fa == k)[0]) for k in range(NSPLIT)]


def fit_oof(X, y, folds, seed=0):
    s = np.empty(len(y), dtype=float)
    for tr, te in folds:
        m = ExplainableBoostingClassifier(random_state=seed, **EBM_KW)
        m.fit(X[tr], y[tr])
        s[te] = m.predict_proba(X[te])[:, 1]
    return s


# ---- one job = one (strategy, partition) or one permutation; run in a worker process.
# Workers inherit X, y, scaf and clus by fork, so nothing large is pickled per job.
# The model is single-threaded by EBM_KW, so the only parallelism is across jobs and the
# numbers are identical to running them one at a time.
def _job_split(args):
    strat, r = args
    kind, groups = _STRATS[strat]
    folds = partition_by_group(groups, r) if kind == "group" else partition_random(len(_Y), r)
    if min(int(_Y[te].sum()) for _, te in folds) < 1:
        return dict(strategy=strat, partition=r, skipped="a fold has no positive")
    s = fit_oof(_X, _Y, folds)
    return dict(strategy=strat, partition=r, **metrics(_Y, s))


def _job_perm(p):
    folds = partition_by_group(_SCAF, 0)
    yy = np.random.default_rng(20_000 + p).permutation(_Y)
    if min(int(yy[te].sum()) for _, te in folds) < 1:
        return dict(permutation=p, skipped="a fold has no positive")
    s = fit_oof(_X, yy, folds)
    return dict(permutation=p, n_pos=int(yy.sum()), **metrics(yy, s))


def metrics(y, s):
    base = float(np.mean(y))
    ap = average_precision_score(y, s)
    return dict(auroc=float(roc_auc_score(y, s)), auprc=float(ap),
                auprc_lift=float(ap / base) if base else None, base_rate=base)


if __name__ == "__main__":
    t0 = time.time()
    C = load_cache(CACHE)
    cells = build_cells(REPO, C)
    cell = cells["F-RNA-primary"]
    idx, y, scaf = cell["idx"], cell["y"], cell["scaffold"]
    X = C["Xdesc"][idx]
    fp = C["Xfp"][idx]
    global _X, _Y, _SCAF, _STRATS
    _X, _Y, _SCAF = X, y, scaf
    print(f"F-RNA-primary: n={len(idx)} n_pos={int(y.sum())} "
          f"base_rate={y.mean():.4f} n_features={X.shape[1]}", flush=True)

    # ---------------- T6-B: three splitting strategies ----------------
    clus = butina_groups(fp, cutoff=AD_FLOOR)
    _STRATS = {"scaffold": ("group", scaf), "random": ("rand", None),
               "cluster": ("group", clus)}
    n_clus = len(set(clus))
    n_scaf = len(set(scaf))
    singleton_scaf = sum(1 for v in pd.Series(scaf).value_counts() if v == 1)
    singleton_clus = sum(1 for v in pd.Series(clus).value_counts() if v == 1)
    print(f"groups: {n_scaf} scaffolds ({singleton_scaf} singletons), "
          f"{n_clus} Butina clusters at {AD_FLOOR} ({singleton_clus} singletons)", flush=True)

    path = os.path.join(OUT, "t6b_split_strategies.csv")
    FIELDS = ["cell", "strategy", "partition", "n", "n_pos", "base_rate",
              "auroc", "auprc", "auprc_lift", "n_groups", "n_features"]
    done = set()
    if os.path.exists(path):
        for r in csv.DictReader(open(path)):
            done.add((r["strategy"], r["partition"]))
    else:
        with open(path, "w", newline="") as f:
            csv.DictWriter(f, FIELDS).writeheader()
    fh = open(path, "a", newline="")
    W = csv.DictWriter(fh, FIELDS, extrasaction="ignore")

    NGROUPS = {"scaffold": n_scaf, "random": len(idx), "cluster": n_clus}
    jobs = [(s, r) for s in _STRATS for r in range(NPART) if (s, str(r)) not in done]
    with Pool(NJOBS) as pool:
        for res in pool.imap_unordered(_job_split, jobs, chunksize=1):
            if res.get("skipped"):
                print(f"  {res['strategy']} p{res['partition']} skipped: {res['skipped']}",
                      flush=True)
                continue
            W.writerow(dict(cell="F-RNA-primary", n=len(idx), n_pos=int(y.sum()),
                            n_groups=NGROUPS[res["strategy"]], n_features=X.shape[1], **res))
            fh.flush()
            print(f"  {res['strategy']:9s} p{res['partition']:<3d} auroc {res['auroc']:.4f} "
                  f"auprc {res['auprc']:.4f} ({time.time()-t0:.0f}s)", flush=True)
    fh.close()

    # paired per-partition differences, the project's convention
    d = pd.read_csv(path)
    piv = d.pivot_table(index="partition", columns="strategy", values="auroc")
    pairs = [("random", "scaffold"), ("scaffold", "cluster"), ("random", "cluster")]
    prows = []
    for a, b in pairs:
        if a not in piv.columns or b not in piv.columns:
            continue
        both = piv[[a, b]].dropna()
        diff = both[a] - both[b]
        prows.append(dict(
            comparison=f"{a} - {b}", n_partitions=int(len(both)),
            mean_diff=round(float(diff.mean()), 4),
            sd_diff=round(float(diff.std(ddof=0)), 4),
            wins=int((diff > 0).sum()), ties=int((diff == 0).sum()),
            losses=int((diff < 0).sum()),
            mean_a=round(float(both[a].mean()), 4), mean_b=round(float(both[b].mean()), 4),
            sd_a=round(float(both[a].std(ddof=0)), 4),
            sd_b=round(float(both[b].std(ddof=0)), 4)))
    pd.DataFrame(prows).to_csv(os.path.join(OUT, "t6b_split_paired.csv"), index=False)
    print(pd.DataFrame(prows).to_string(index=False), flush=True)

    # ---------------- T6-C: ligand permutation control ----------------
    # The label vector is permuted within the scaffold-partition structure: the grouping
    # survives, the compound-to-label correspondence does not.
    ppath = os.path.join(OUT, "t6c_permutation.csv")
    PF = ["cell", "strategy", "labels", "permutation", "partition", "n", "n_pos",
          "base_rate", "auroc", "auprc", "auprc_lift"]
    pdone = set()
    if os.path.exists(ppath):
        for r in csv.DictReader(open(ppath)):
            pdone.add((r["labels"], r["permutation"]))
    else:
        with open(ppath, "w", newline="") as f:
            csv.DictWriter(f, PF).writeheader()
    pfh = open(ppath, "a", newline="")
    PW = csv.DictWriter(pfh, PF, extrasaction="ignore")

    folds0 = partition_by_group(scaf, 0)
    if ("real", "-1") not in pdone:
        s = fit_oof(X, y, folds0)
        mt = metrics(y, s)
        PW.writerow(dict(cell="F-RNA-primary", strategy="scaffold", labels="real",
                         permutation=-1, partition=0, n=len(idx), n_pos=int(y.sum()), **mt))
        pfh.flush()
        print(f"  observed (partition 0) auroc {mt['auroc']:.4f}", flush=True)

    pjobs = [p for p in range(NPERM) if ("permuted", str(p)) not in pdone]
    ndone = 0
    with Pool(NJOBS) as pool:
        for res in pool.imap_unordered(_job_perm, pjobs, chunksize=1):
            if res.get("skipped"):
                continue
            PW.writerow(dict(cell="F-RNA-primary", strategy="scaffold", labels="permuted",
                             partition=0, n=len(idx), **res))
            pfh.flush()
            ndone += 1
            if ndone % 10 == 0:
                print(f"  perm {ndone}/{len(pjobs)} auroc {res['auroc']:.4f} "
                      f"({time.time()-t0:.0f}s)", flush=True)
    pfh.close()

    pdf = pd.read_csv(ppath)
    obs = float(pdf.loc[pdf["labels"] == "real", "auroc"].iloc[0])
    nul = pdf.loc[pdf["labels"] == "permuted", "auroc"].to_numpy()
    # one-sided empirical p with the standard +1 correction
    pval = (int((nul >= obs).sum()) + 1) / (len(nul) + 1)
    summ = dict(
        cell="F-RNA-primary", block="desc207", model="ebm", strategy="scaffold",
        n=int(len(idx)), n_pos=int(y.sum()), base_rate=round(float(y.mean()), 4),
        observed_auroc=round(obs, 4), n_permutations=int(len(nul)),
        permuted_mean=round(float(nul.mean()), 4),
        permuted_sd=round(float(nul.std(ddof=0)), 4),
        permuted_min=round(float(nul.min()), 4), permuted_max=round(float(nul.max()), 4),
        permuted_p05=round(float(np.percentile(nul, 5)), 4),
        permuted_p95=round(float(np.percentile(nul, 95)), 4),
        n_ge_observed=int((nul >= obs).sum()), empirical_p=round(pval, 5),
        seconds=round(time.time() - t0, 1))
    with open(os.path.join(OUT, "t6c_permutation_summary.json"), "w") as f:
        json.dump(summ, f, indent=2)
    print(json.dumps(summ, indent=2))
