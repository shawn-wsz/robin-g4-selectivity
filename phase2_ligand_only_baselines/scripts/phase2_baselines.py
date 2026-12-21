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
    # Enrichment at the top 1, 5 and 10 per cent. AUPRC is the primary metric and carries its
    # own base rate; EF is the plain-language companion ("x times better than picking at
    # random"), and AUROC stays beside both as the cross-study comparator.
    for pct in (1, 5, 10):
        k = max(1, int(round(pct / 100 * n)))
        out["ef%d" % pct] = round(float(y[order[:k]].mean() / base), 3) if base else None
        out["n_top%d" % pct] = int(k)
    cum = np.cumsum(y[order])
    want = min(10, npos)
    idx = np.searchsorted(cum, want) + 1
    out["screen_for_10"] = int(idx) if want == 10 else None
    return out


def _fit_fold(X, y, tr, te, seed):
    clf = HistGradientBoostingClassifier(early_stopping=True, random_state=seed)
    clf.fit(X[tr], y[tr])
    return clf.predict_proba(X[te])[:, 1]


def run_cell(X, y, groups, split="scaffold", permute=False, keep_scores=False):
    """Pooled out-of-fold metrics, one value per seed. Returns None if underpowered.

    With keep_scores, the per-seed pooled out-of-fold score vector is returned alongside, so a
    precision-recall curve can be drawn later without refitting.
    """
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
    per_seed, kept = [], []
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
        if keep_scores:
            fold_of = np.empty(len(y), dtype=np.int8)
            for fi, (_, te) in enumerate(folds):
                fold_of[te] = fi
            kept.append((seed, yy.copy(), s.copy(), fold_of))
    if not per_seed:
        return None
    agg = {"n": per_seed[0]["n"], "n_pos": per_seed[0]["n_pos"],
           "base_rate": per_seed[0]["base_rate"], "n_seeds": len(per_seed)}
    for k in ("auroc", "auprc", "auprc_lift", "ef1", "ef5", "ef10", "screen_for_10"):
        v = [p[k] for p in per_seed if p[k] is not None]
        if v:
            agg[k] = round(float(np.mean(v)), 4)
            agg[k + "_min"] = round(float(np.min(v)), 4)
            agg[k + "_max"] = round(float(np.max(v)), 4)
    return (agg, kept) if keep_scores else agg


def subset(mask, rep):
    X = REPS[rep]
    if rep == "geom3d":
        mask = mask & HAS3D
    return np.where(mask)[0], X


def job(spec):
    kind, rep, key, mask, y_full, permute, split = spec
    idx, X = subset(mask, rep)
    keep = kind in SCORE_TASKS and rep in ("ecfp", "desc") and split == "scaffold"
    out = run_cell(X[idx], y_full[idx], SCAF[idx], split=split, permute=permute,
                   keep_scores=keep)
    if keep and out is not None:
        r, kept = out
        rows = []
        for seed, yy, sc, fold_of in kept:
            for pos, gi in enumerate(idx):
                rows.append((kind, key, rep, "permuted" if permute else "real", seed,
                             int(fold_of[pos]), int(gi), int(yy[pos]), round(float(sc[pos]), 6)))
        return (kind, rep, key, permute, split, r, rows)
    if keep:
        return (kind, rep, key, permute, split, None, [])
    return (kind, rep, key, permute, split, out, [])


# ---------------- task definitions ----------------
jobs = []
# Tasks whose per-compound out-of-fold scores are written to disk, for the PR curve.
SCORE_TASKS = ("F", "F-RNA", "F-DNA")

DNA_G4 = ["BCL2", "CKIT", "KRAS", "MTOR", "MYB", "MYC_Pu22", "RB1", "VEGF"]
RNA_G4 = ["AKTIP", "EWSR1", "NRAS", "TERRA", "Zika3PrimeUTR", "Zika_NS5"]
i_dna = [TGT.index(t) for t in DNA_G4]
i_rna = [TGT.index(t) for t in RNA_G4]
nb_dna = H[:, i_dna].sum(1)
nb_rna = H[:, i_rna].sum(1)

# Task F — fold selectivity, every complete-case compound
allmask = np.ones(len(H), dtype=bool)
yF = BINDER.astype(int)
for rep in REPS:
    for perm in (False, True):
        jobs.append(("F", rep, "any_G4", allmask, yF, perm, "scaffold"))
jobs.append(("F_random", "ecfp", "any_G4", allmask, yF, False, "random"))
jobs.append(("F_random", "desc", "any_G4", allmask, yF, False, "random"))

# Task F-RNA — the backbone-matched fold task, Amendment 1's primary.
# Task F's positive class is backbone-mixed while every one of ROBIN's 21 non-G4 targets is
# RNA, so a compound can score as fold-selective by preferring DNA rather than by preferring
# quadruplexes. Here the positives are the RNA-quadruplex binders alone and the DNA-only G4
# binders are dropped from the comparison entirely, so neither class is a mixture of
# backbones. F-DNA is the mirror image, reported as Amendment 1's declared secondary.
m_rna = (nb_rna > 0) | (NB == 0)                 # RNA-G4 binders vs compounds binding no G4
m_dna = (nb_dna > 0) | (NB == 0)
y_rna = (nb_rna > 0).astype(int)
y_dna = (nb_dna > 0).astype(int)
for rep in REPS:
    jobs.append(("F-RNA", rep, "any_RNA_G4", m_rna, y_rna, False, "scaffold"))
jobs.append(("F-RNA", "ecfp", "any_RNA_G4", m_rna, y_rna, True, "scaffold"))
for rep in REPS:
    jobs.append(("F-DNA", rep, "any_DNA_G4", m_dna, y_dna, False, "scaffold"))
jobs.append(("F-DNA", "ecfp", "any_DNA_G4", m_dna, y_dna, True, "scaffold"))
# Kept-in variant: DNA-only binders left in the negative class, so the row count matches
# Task F exactly and only the labels change.
jobs.append(("F-RNA-keepDNA", "ecfp", "any_RNA_G4", allmask, y_rna, False, "scaffold"))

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
    import csv, gzip
    import pandas as pd
    t0 = time.time()

    # Per-cell checkpointing: a long run on a container that can restart must not lose
    # everything it has done. Each finished cell is appended before the next starts, and a
    # re-run skips what is already on disk.
    cells_path = os.path.join(OUT, "phase2_cells.csv")
    scores_path = os.path.join(OUT, "phase2_fold_task_scores.csv.gz")
    FIELDS = ["task", "representation", "unit", "labels", "split", "status", "n", "n_pos",
              "base_rate", "n_seeds",
              *[f"{m}{suf}" for m in ("auroc", "auprc", "auprc_lift", "ef1", "ef5", "ef10",
                                      "screen_for_10") for suf in ("", "_min", "_max")]]
    SFIELDS = ["task", "unit", "representation", "labels", "seed", "fold", "compound_row",
               "y_true", "score"]
    done = set()
    if os.path.exists(cells_path):
        with open(cells_path) as f:
            for r in csv.DictReader(f):
                done.add((r["task"], r["representation"], r["unit"], r["labels"], r["split"]))
        print(f"resuming: {len(done)} cells already on disk", flush=True)
    else:
        with open(cells_path, "w", newline="") as f:
            csv.DictWriter(f, FIELDS).writeheader()
        with gzip.open(scores_path, "wt", newline="") as f:
            csv.writer(f).writerow(SFIELDS)

    todo = [j for j in jobs
            if (j[0], j[1], j[2], "permuted" if j[5] else "real", j[6]) not in done]
    print(f"{len(jobs)} cells, {len(todo)} still to run, on {NJOBS} workers", flush=True)

    with Pool(NJOBS) as pool, open(cells_path, "a", newline="") as fh, \
            gzip.open(scores_path, "at", newline="") as sfh:
        w, sw = csv.DictWriter(fh, FIELDS), csv.writer(sfh)
        for n, (kind, rep, key, perm, split, r, sr) in enumerate(
                pool.imap_unordered(job, todo, chunksize=1), 1):
            row = {"task": kind, "representation": rep, "unit": key,
                   "labels": "permuted" if perm else "real", "split": split,
                   "status": "ok" if r else "skipped_underpowered"}
            if r:
                row.update({k: v for k, v in r.items() if k in FIELDS})
            w.writerow(row); fh.flush()
            if sr:
                sw.writerows(sr); sfh.flush()
            if n % 25 == 0:
                print(f"  {n}/{len(todo)}  {time.time()-t0:.0f}s", flush=True)

    df = pd.read_csv(cells_path).sort_values(["task", "representation", "labels", "unit"])
    df.to_csv(cells_path, index=False)
    print(f"wrote {len(df)} cells in {time.time()-t0:.0f}s")
