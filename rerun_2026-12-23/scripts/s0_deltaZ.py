#!/usr/bin/env python3
"""Plan v5 §0 — the ΔZ refit.

Pre-registered in rerun_2026-12-23/prereg_s0_deltaZ.md (+ Amendment 1). Nothing here chooses a
metric, a stratum or a threshold; all of that is fixed in that document.

Fold axis   : binary label vs continuous dz_fold, identical rows/folds/features, AUROC on the
              same held-out binary label, paired across random scaffold partitions.
Within-fold : binary XOR cell vs continuous dz_pair trained on every compound screened against
              both members, evaluated on the same held-out XOR rows.

Run with:
    OMP_NUM_THREADS=1 python3 -I s0_deltaZ.py <robin_repo> <cache_dir> <out_dir> [n_jobs] [axis]
"""
import sys, os, json, time, itertools, csv
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import pandas as pd
from multiprocessing import Pool
from sklearn.ensemble import HistGradientBoostingClassifier, HistGradientBoostingRegressor
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score
from scipy.stats import spearmanr

REPO, CACHE, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
NJOBS = int(sys.argv[4]) if len(sys.argv) > 4 else 8
AXIS = sys.argv[5] if len(sys.argv) > 5 else "both"
os.makedirs(OUT, exist_ok=True)
SMM = os.path.join(REPO, "SMM_full_results")

CV_MAX = 130.0          # ROBIN's replicate filter, recovered in the prereg §1.1
Z_HIT = 3.0
NPART_FOLD = 20         # prereg Amendment 1: >= 20 partitions on the fold axis
NPART_PAIR = 5
NSPLIT = 5
SEEDS = list(range(10))

DNA_G4 = ["BCL2", "CKIT", "KRAS", "MTOR", "MYB", "MYC_Pu22", "RB1", "VEGF"]
RNA_G4 = ["AKTIP", "EWSR1", "NRAS", "TERRA", "Zika3PrimeUTR", "Zika_NS5"]

# ---------------- features ----------------
d = np.load(os.path.join(CACHE, "phase2_features.npz"), allow_pickle=True)
NAMES = d["name"].astype(str)
SCAF = d["scaffold"].astype(str)
TGT = list(d["targets"])
H = d["H"]
REPS = {"desc": d["Xdesc"], "ecfp": d["Xfp"].astype(np.float32)}
NROW = len(NAMES)

# ---------------- Z, with ROBIN's own replicate filter ----------------
z = pd.read_csv(os.path.join(SMM, "SMM_Zscore_CV.csv"))
seq = pd.read_csv(os.path.join(SMM, "SMM_Sequence_Table_hit_rates.csv"))
rna_non_g4 = sorted(seq.loc[(seq["Biomolecule Type"] == "RNA") &
                            (seq["Structure Type"] != "G-quadruplex"),
                            "Nucleic Acid Target"])
assert len(rna_non_g4) == 21, rna_non_g4
z = z.set_index("Name").reindex(NAMES)          # align to the feature cache rows


def zmat(targets, filtered=True):
    """n x len(targets) matrix of Z_final, NaN where ROBIN's replicate filter rejects."""
    cols = [t + "_Z_final" for t in targets]
    missing = [c for c in cols if c not in z.columns]
    assert not missing, missing
    Z = z[cols].to_numpy(dtype=float)
    if filtered:
        CV = z[[t + "_CV_treated" for t in targets]].to_numpy(dtype=float)
        Z = np.where(np.isfinite(CV) & (CV <= CV_MAX), Z, np.nan)
    return Z


def nanagg(Z, how):
    with np.errstate(all="ignore"):
        if how == "max":
            return np.where(np.isnan(Z).all(1), np.nan, np.nanmax(Z, axis=1))
        return np.where(np.isnan(Z).all(1), np.nan, np.nanmean(Z, axis=1))


def rank_within_target(Z):
    """Column-wise rank transform to [0,1], NaN preserved."""
    R = np.full_like(Z, np.nan)
    for j in range(Z.shape[1]):
        col = Z[:, j]
        ok = np.isfinite(col)
        if ok.sum() > 1:
            r = pd.Series(col[ok]).rank(pct=True).to_numpy()
            R[ok, j] = r
    return R


def build_dz_fold(filtered=True, how="max", ranked=False):
    Zg = zmat(RNA_G4, filtered)
    Zo = zmat(rna_non_g4, filtered)
    if ranked:
        Zg, Zo = rank_within_target(Zg), rank_within_target(Zo)
    return nanagg(Zg, how) - nanagg(Zo, how)


# ---------------- the two fold cells, identical to Phase 2 ----------------
hits = pd.read_csv(os.path.join(SMM, "SMM_Target_Hits.csv"))
ng_cols = [t + "_hit" for t in rna_non_g4 if t + "_hit" in hits.columns]
sub = hits[["Name"] + ng_cols].set_index("Name").dropna(subset=ng_cols)
pool = sub.reindex(NAMES)
in_pool = pool[ng_cols].notna().all(axis=1).to_numpy()
hits_non_g4 = np.where(in_pool, pool[ng_cols].fillna(0).to_numpy().sum(1), np.nan)
nb_rna_g4 = H[:, [TGT.index(t) for t in RNA_G4]].sum(1)
Y_FOLD = (nb_rna_g4 > 0).astype(int)
M_PRIMARY = in_pool & ((nb_rna_g4 > 0) | (hits_non_g4 > 0)) & ((nb_rna_g4 > 0) | (H.sum(1) == 0))
M_SILENT = (nb_rna_g4 > 0) | (H.sum(1) == 0)


def partition(groups, r):
    uniq = np.array(sorted(set(groups)))
    rs = np.random.default_rng(r).permutation(len(uniq))
    assign = {u: int(rs[i] % NSPLIT) for i, u in enumerate(uniq)}
    fa = np.array([assign[x] for x in groups])
    return [(np.where(fa != k)[0], np.where(fa == k)[0]) for k in range(NSPLIT)]


def oof(X, y_train, idx_eval_local, folds, kind, seed=0, es=False, y_eval=None):
    """Pooled out-of-fold prediction over idx_eval_local.

    y_train is the training target over ALL rows of X; idx_eval_local selects the rows the
    prediction is read on. A scaffold in a test fold never appears in that fold's training set,
    whichever arm is fitted, because the folds are built on the union groups.
    """
    s = np.full(len(X), np.nan)
    for tr, te in folds:
        te_eval = np.intersect1d(te, idx_eval_local, assume_unique=False)
        if len(te_eval) == 0:
            continue
        ytr = y_train[tr]
        keep = np.isfinite(ytr)
        if keep.sum() < 20:
            continue
        if kind == "clf":
            yv = ytr[keep].astype(int)
            if yv.sum() < 1 or yv.sum() == len(yv):
                continue
            m = HistGradientBoostingClassifier(early_stopping=es, random_state=seed)
            m.fit(X[tr][keep], yv)
            s[te_eval] = m.predict_proba(X[te_eval])[:, 1]
        else:
            m = HistGradientBoostingRegressor(early_stopping=es, random_state=seed)
            m.fit(X[tr][keep], ytr[keep])
            s[te_eval] = m.predict(X[te_eval])
    return s


# ======================= fold axis =======================
def job_fold(spec):
    task, rep, variant, r = spec
    mask = M_PRIMARY if task == "F-RNA-primary" else M_SILENT
    filt = variant not in ("rawZ",)
    how = "mean" if variant == "mean" else "max"
    ranked = variant == "ranked"
    dz = build_dz_fold(filtered=filt, how=how, ranked=ranked)
    mm = mask & np.isfinite(dz)
    idx = np.where(mm)[0]
    X, g = REPS[rep][idx], SCAF[idx]
    yb = Y_FOLD[idx].astype(float)
    yc = dz[idx]
    folds = partition(g, r)
    if min(int(yb[te].sum()) for _, te in folds) < 1:
        return None
    ev = np.arange(len(idx))
    sb = oof(X, yb, ev, folds, "clf")
    sc = oof(X, yc, ev, folds, "reg")
    ok = np.isfinite(sb) & np.isfinite(sc)
    if ok.sum() < 50 or len(set(yb[ok].astype(int))) < 2:
        return None
    return dict(axis="fold", task=task, representation=rep, variant=variant, partition=r,
                n=int(ok.sum()), n_pos=int(yb[ok].sum()),
                auroc_binary=round(float(roc_auc_score(yb[ok], sb[ok])), 4),
                auroc_deltaz=round(float(roc_auc_score(yb[ok], sc[ok])), 4),
                spearman_binary=round(float(spearmanr(sb[ok], yc[ok]).statistic), 4),
                spearman_deltaz=round(float(spearmanr(sc[ok], yc[ok]).statistic), 4))


def job_fold_seed(spec):
    """Secondary, pre-registered bar: Phase 2's own protocol, default GroupKFold, 10 seeds."""
    task, rep = spec
    mask = M_PRIMARY if task == "F-RNA-primary" else M_SILENT
    dz = build_dz_fold()
    mm = mask & np.isfinite(dz)
    idx = np.where(mm)[0]
    X, g = REPS[rep][idx], SCAF[idx]
    yb = Y_FOLD[idx].astype(float)
    yc = dz[idx]
    folds = list(GroupKFold(n_splits=NSPLIT).split(X, yb, g))
    ev = np.arange(len(idx))
    rows = []
    for seed in SEEDS:
        sb = oof(X, yb, ev, folds, "clf", seed=seed, es=True)
        sc = oof(X, yc, ev, folds, "reg", seed=seed, es=True)
        ok = np.isfinite(sb) & np.isfinite(sc)
        rows.append((roc_auc_score(yb[ok], sb[ok]), roc_auc_score(yb[ok], sc[ok])))
    b = np.array([r[0] for r in rows]); c = np.array([r[1] for r in rows])
    return dict(axis="fold_seed", task=task, representation=rep, variant="filtered_max",
                n=int(len(idx)), n_pos=int(yb.sum()), n_seeds=len(rows),
                auroc_binary=round(float(b.mean()), 4),
                auroc_binary_min=round(float(b.min()), 4),
                auroc_binary_max=round(float(b.max()), 4),
                auroc_deltaz=round(float(c.mean()), 4),
                auroc_deltaz_min=round(float(c.min()), 4),
                auroc_deltaz_max=round(float(c.max()), 4),
                binary_seed_spread=round(float(np.ptp(b)), 4))


# ======================= within-fold axis =======================
ZG4_F = zmat(TGT, True)          # filtered Z over the 14 G4 targets, cache-row aligned
ZG4_R = zmat(TGT, False)
STRATUM = {}
for i, j in itertools.combinations(range(len(TGT)), 2):
    a, b = TGT[i], TGT[j]
    ka = "DNA" if a in DNA_G4 else "RNA"
    kb = "DNA" if b in DNA_G4 else "RNA"
    STRATUM[(i, j)] = "-".join(sorted([ka, kb]))


def job_pair(spec):
    i, j, rep, variant, r = spec
    Z = ZG4_R if variant == "rawZ" else ZG4_F
    dz = Z[:, i] - Z[:, j]
    wide = np.isfinite(dz)
    xor = (H[:, i] != H[:, j]) & ((H[:, i] + H[:, j]) == 1)
    ev_mask = xor & wide
    if ev_mask.sum() < 40:
        return None
    idx = np.where(wide)[0]                      # the union/wide set carries the folds
    pos_in_idx = {gi: k for k, gi in enumerate(idx)}
    ev_local = np.array([pos_in_idx[gi] for gi in np.where(ev_mask)[0]])
    X, g = REPS[rep][idx], SCAF[idx]
    yb = np.full(len(idx), np.nan)
    yb[ev_local] = H[np.where(ev_mask)[0], i]    # binary arm trains on XOR rows only
    yc = dz[idx]
    folds = partition(g, r)
    sb = oof(X, yb, ev_local, folds, "clf")
    sc = oof(X, yc, ev_local, folds, "reg")
    ok = np.isfinite(sb) & np.isfinite(sc) & np.isfinite(yb)
    yy = yb[ok].astype(int)
    if ok.sum() < 40 or yy.sum() < 5 or yy.sum() == len(yy):
        return None
    return dict(axis="pair", task=f"{TGT[i]}|{TGT[j]}", representation=rep, variant=variant,
                partition=r, stratum=STRATUM[(i, j)],
                n_xor=int(ok.sum()), n_wide=int(len(idx)), n_pos=int(yy.sum()),
                auroc_binary=round(float(roc_auc_score(yy, sb[ok])), 4),
                auroc_deltaz=round(float(roc_auc_score(yy, sc[ok])), 4))


FIELDS = ["axis", "task", "representation", "variant", "partition", "stratum", "n", "n_pos",
          "n_xor", "n_wide", "n_seeds", "auroc_binary", "auroc_binary_min", "auroc_binary_max",
          "auroc_deltaz", "auroc_deltaz_min", "auroc_deltaz_max", "binary_seed_spread",
          "spearman_binary", "spearman_deltaz"]


def run(path, specs, fn, label):
    done = set()
    if os.path.exists(path):
        with open(path) as f:
            for row in csv.DictReader(f):
                done.add(json.dumps([row.get(k, "") for k in ("task", "representation",
                                                              "variant", "partition")]))
    else:
        with open(path, "w", newline="") as f:
            csv.DictWriter(f, FIELDS).writeheader()
    todo = []
    for s in specs:
        key = json.dumps([str(x) for x in fn(s)])
        if key not in done:
            todo.append(s)
    return todo


if __name__ == "__main__":
    t0 = time.time()
    path = os.path.join(OUT, "s0_deltaZ_cells.csv")
    if not os.path.exists(path):
        with open(path, "w", newline="") as f:
            csv.DictWriter(f, FIELDS).writeheader()
    seen = set()
    with open(path) as f:
        for row in csv.DictReader(f):
            seen.add((row["axis"], row["task"], row["representation"], row["variant"],
                      row["partition"]))

    specs = []
    if AXIS in ("both", "fold"):
        for task in ("F-RNA-primary", "F-RNA-vs-silent"):
            for rep in ("desc", "ecfp"):
                for r in range(NPART_FOLD if task == "F-RNA-primary" else 10):
                    specs.append(("fold", (task, rep, "filtered_max", r)))
        for task in ("F-RNA-primary",):
            for variant in ("rawZ", "mean", "ranked"):
                for r in range(NPART_FOLD):
                    specs.append(("fold", (task, "desc", variant, r)))
        for task in ("F-RNA-primary", "F-RNA-vs-silent"):
            for rep in ("desc", "ecfp"):
                specs.append(("fold_seed", (task, rep)))
    if AXIS in ("both", "pair"):
        for i, j in itertools.combinations(range(len(TGT)), 2):
            for r in range(NPART_PAIR):
                specs.append(("pair", (i, j, "desc", "filtered_max", r)))
            if STRATUM[(i, j)] == "RNA-RNA":
                for r in range(NPART_PAIR):
                    specs.append(("pair", (i, j, "ecfp", "filtered_max", r)))
                    specs.append(("pair", (i, j, "desc", "rawZ", r)))

    def key_of(kind, s):
        if kind == "fold":
            return ("fold", s[0], s[1], s[2], str(s[3]))
        if kind == "fold_seed":
            return ("fold_seed", s[0], s[1], "filtered_max", "")
        return ("pair", f"{TGT[s[0]]}|{TGT[s[1]]}", s[2], s[3], str(s[4]))

    todo = [(k, s) for k, s in specs if key_of(k, s) not in seen]
    print(f"{len(specs)} cells, {len(todo)} to run, {NJOBS} workers", flush=True)

    DISPATCH = {"fold": job_fold, "fold_seed": job_fold_seed, "pair": job_pair}

    def work(item):
        kind, s = item
        try:
            return DISPATCH[kind](s)
        except Exception as e:
            return {"axis": kind, "task": str(s), "representation": "ERROR",
                    "variant": repr(e)[:200]}

    with Pool(NJOBS) as pool, open(path, "a", newline="") as fh:
        w = csv.DictWriter(fh, FIELDS, extrasaction="ignore")
        for n, r in enumerate(pool.imap_unordered(work, todo, chunksize=1), 1):
            if r:
                w.writerow(r); fh.flush()
            if n % 25 == 0:
                print(f"  {n}/{len(todo)}  {time.time()-t0:.0f}s", flush=True)
    print(f"done in {time.time()-t0:.0f}s", flush=True)
