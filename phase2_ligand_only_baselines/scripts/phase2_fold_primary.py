#!/usr/bin/env python3
"""Phase 2 — the backbone-matched primary fold task (Amendment 1).

Task F's positive class is backbone-mixed (14 quadruplexes, 8 DNA + 6 RNA) while every one of
ROBIN's 21 non-G4 targets is RNA, so a compound can score as fold-selective by preferring DNA
rather than by preferring quadruplexes. `panels_v2_spec.md` §1 re-specifies the primary fold
task as the **6 RNA quadruplexes against the 21 non-G4 RNA targets**, on the same scaffold
GroupKFold(5) splits and the same 10 seeds. That cell did not exist; this script fits it.

  F-RNA-primary   positives: compounds hitting >=1 of the 6 RNA quadruplexes
                  negatives: compounds hitting >=1 of the 21 non-G4 RNA targets and no RNA G4
                  (both classes are RNA binders, so the contrast is the fold and nothing else)

  F-RNA-vs-silent a declared variant with the negative pool widened to every compound that
                  hits no quadruplex at all, so the effect of the negative-pool choice is
                  visible rather than assumed

Run with:
    OMP_NUM_THREADS=1 python3 -I phase2_fold_primary.py <robin_repo> <cache_dir> <out_dir> [n_jobs]
"""
import sys, os, json, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import pandas as pd
from multiprocessing import Pool
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score, average_precision_score

REPO, CACHE, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
NJOBS = int(sys.argv[4]) if len(sys.argv) > 4 else 4
os.makedirs(OUT, exist_ok=True)
SEEDS, NSPLIT = list(range(10)), 5
SMM = os.path.join(REPO, "SMM_full_results")

RNA_G4 = ["AKTIP", "EWSR1", "NRAS", "TERRA", "Zika3PrimeUTR", "Zika_NS5"]

d = np.load(os.path.join(CACHE, "phase2_features.npz"), allow_pickle=True)
NAMES = d["name"].astype(str)
SCAF = d["scaffold"].astype(str)
TGT = list(d["targets"])
H = d["H"]
REPS = {"ecfp": d["Xfp"].astype(np.float32), "desc": d["Xdesc"], "geom3d": d["X3d"]}
HAS3D = d["has3d"]
nb_rna_g4 = H[:, [TGT.index(t) for t in RNA_G4]].sum(1)

# ---------- the 21 non-G4 RNA targets, from the raw sequence table ----------
seq = pd.read_csv(os.path.join(SMM, "SMM_Sequence_Table_hit_rates.csv"))
rna_non_g4 = sorted(seq.loc[(seq["Biomolecule Type"] == "RNA") &
                            (seq["Structure Type"] != "G-quadruplex"),
                            "Nucleic Acid Target"])
hits = pd.read_csv(os.path.join(SMM, "SMM_Target_Hits.csv"))
cols = [t + "_hit" for t in rna_non_g4 if t + "_hit" in hits.columns]
missing = [t for t in rna_non_g4 if t + "_hit" not in hits.columns]
sub = hits[["Name"] + cols].set_index("Name")
# complete case on the negative pool too: a compound never tested on a target cannot be called
# a non-binder of it (ROBIN's coverage is ragged; a blank means not tested)
sub = sub.dropna(subset=cols)
pool = sub.reindex(NAMES)
in_pool = pool[cols].notna().all(axis=1).to_numpy()
hits_non_g4 = np.where(in_pool, pool[cols].fillna(0).to_numpy().sum(1), np.nan)

print(f"non-G4 RNA targets: {len(rna_non_g4)} {rna_non_g4}", flush=True)
if missing:
    print(f"  no _hit column for: {missing}", flush=True)
print(f"compounds of the 19,190 with a complete call on all of them: {int(in_pool.sum())}",
      flush=True)


def metrics(y, s):
    y = np.asarray(y); s = np.asarray(s)
    n, npos = len(y), int(y.sum())
    base = npos / n
    out = {"n": n, "n_pos": npos, "base_rate": round(base, 6),
           "auroc": round(float(roc_auc_score(y, s)), 4),
           "auprc": round(float(average_precision_score(y, s)), 4)}
    out["auprc_lift"] = round(out["auprc"] / base, 3)
    order = np.argsort(-s, kind="stable")
    for pct in (1, 5, 10):
        k = max(1, int(round(pct / 100 * n)))
        out["ef%d" % pct] = round(float(y[order[:k]].mean() / base), 3)
    cum = np.cumsum(y[order])
    want = min(10, npos)
    out["screen_for_10"] = int(np.searchsorted(cum, want) + 1) if want == 10 else None
    return out


def job(spec):
    task, rep, mask, y_full, permute = spec
    m = mask & HAS3D if rep == "geom3d" else mask
    idx = np.where(m)[0]
    X, y, g = REPS[rep][idx], y_full[idx].astype(int), SCAF[idx]
    folds = list(GroupKFold(n_splits=NSPLIT).split(X, y, g))
    per_seed, rows = [], []
    for seed in SEEDS:
        yy = np.random.default_rng(1000 + seed).permutation(y) if permute else y
        s = np.empty(len(y), dtype=float)
        fold_of = np.empty(len(y), dtype=np.int8)
        for fi, (tr, te) in enumerate(folds):
            clf = HistGradientBoostingClassifier(early_stopping=True, random_state=seed)
            clf.fit(X[tr], yy[tr])
            s[te] = clf.predict_proba(X[te])[:, 1]
            fold_of[te] = fi
        per_seed.append(metrics(yy, s))
        if rep in ("ecfp", "desc"):
            for pos, gi in enumerate(idx):
                rows.append((task, "any_RNA_G4", rep, "permuted" if permute else "real", seed,
                             int(fold_of[pos]), int(gi), int(yy[pos]), round(float(s[pos]), 6)))
    agg = {"task": task, "representation": rep, "unit": "any_RNA_G4",
           "labels": "permuted" if permute else "real", "split": "scaffold", "status": "ok",
           "n": per_seed[0]["n"], "n_pos": per_seed[0]["n_pos"],
           "base_rate": per_seed[0]["base_rate"], "n_seeds": len(per_seed)}
    for k in ("auroc", "auprc", "auprc_lift", "ef1", "ef5", "ef10", "screen_for_10"):
        v = [p[k] for p in per_seed if p[k] is not None]
        if v:
            agg[k] = round(float(np.mean(v)), 4)
            agg[k + "_min"] = round(float(np.min(v)), 4)
            agg[k + "_max"] = round(float(np.max(v)), 4)
    return agg, rows


if __name__ == "__main__":
    t0 = time.time()
    y_rna = (nb_rna_g4 > 0).astype(int)
    # primary: RNA-G4 binders against binders of the 21 non-G4 RNA targets
    m_primary = in_pool & ((nb_rna_g4 > 0) | (hits_non_g4 > 0)) & (
        (nb_rna_g4 > 0) | (H.sum(1) == 0))
    # variant: negative pool widened to every compound that hits no quadruplex at all
    m_silent = (nb_rna_g4 > 0) | (H.sum(1) == 0)

    specs = []
    for rep in REPS:
        specs.append(("F-RNA-primary", rep, m_primary, y_rna, False))
    specs.append(("F-RNA-primary", "ecfp", m_primary, y_rna, True))
    for rep in REPS:
        specs.append(("F-RNA-vs-silent", rep, m_silent, y_rna, False))
    specs.append(("F-RNA-vs-silent", "ecfp", m_silent, y_rna, True))

    print(f"primary task: n={int(m_primary.sum())}, positives={int(y_rna[m_primary].sum())}; "
          f"variant: n={int(m_silent.sum())}, positives={int(y_rna[m_silent].sum())}", flush=True)

    with Pool(NJOBS) as pool_:
        res = pool_.map(job, specs)
    rows = [a for a, _ in res]
    scores = [r for _, sr in res for r in sr]
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "phase2_fold_primary_cells.csv"), index=False)
    pd.DataFrame(scores, columns=["task", "unit", "representation", "labels", "seed", "fold",
                                  "compound_row", "y_true", "score"]).to_csv(
        os.path.join(OUT, "phase2_fold_primary_scores.csv.gz"), index=False, compression="gzip")
    with open(os.path.join(OUT, "phase2_fold_primary_log.json"), "w") as f:
        json.dump({"rna_g4": RNA_G4, "rna_non_g4": rna_non_g4,
                   "n_rna_non_g4_columns": len(cols), "missing_columns": missing,
                   "n_complete_on_negative_pool": int(in_pool.sum()),
                   "n_primary": int(m_primary.sum()),
                   "n_primary_positives": int(y_rna[m_primary].sum()),
                   "n_variant": int(m_silent.sum()),
                   "seconds": round(time.time() - t0, 1)}, f, indent=2)
    print(pd.DataFrame(rows)[["task", "representation", "labels", "n", "n_pos", "base_rate",
                              "auroc", "auprc", "auprc_lift", "ef1", "ef5", "ef10"]].to_string(
        index=False))
    print(f"done in {time.time()-t0:.0f}s")
