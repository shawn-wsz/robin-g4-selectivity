#!/usr/bin/env python3
"""Plan v5 §1 — the spine: an explainable boosting machine with named terms, and the controls.

Fits on the 19,035-row declared variant and checks on the 438-row backbone-matched primary, as
§1 specifies. Feature blocks are compared so the licence claim is a measurement rather than an
assertion, and the four controls are reported as retention percentages.

Retention % = (AUROC_control - 0.5) / (AUROC_full - 0.5) * 100.

    OMP_NUM_THREADS=1 python3 -I s1_spine.py <robin_repo> <cache_dir> <out_dir> [n_jobs] [npart]
"""
import sys, os, json, time, csv
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score
from sklearn.ensemble import HistGradientBoostingClassifier
from interpret.glassbox import ExplainableBoostingClassifier

REPO, CACHE, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
NJOBS = int(sys.argv[4]) if len(sys.argv) > 4 else 4
NPART = int(sys.argv[5]) if len(sys.argv) > 5 else 10
os.makedirs(OUT, exist_ok=True)
NSPLIT = 5
SMM = os.path.join(REPO, "SMM_full_results")
RNA_G4 = ["AKTIP", "EWSR1", "NRAS", "TERRA", "Zika3PrimeUTR", "Zika_NS5"]

d = np.load(os.path.join(CACHE, "phase2_features.npz"), allow_pickle=True)
NAMES = d["name"].astype(str); SCAF = d["scaffold"].astype(str)
TGT = list(d["targets"]); H = d["H"]
XDESC = d["Xdesc"]; DESC_NAMES = [str(x) for x in d["desc_names"]]
XFP = d["Xfp"].astype(np.float32)

s1 = np.load(os.path.join(CACHE, "s1_intensive.npz"), allow_pickle=True)
XINT = s1["X"]; INT_NAMES = [str(x) for x in s1["names"]]
INT_OK = s1["ok"]
I_HEAVY = INT_NAMES.index("heavy_atoms")
INT_TERMS = [i for i in range(len(INT_NAMES)) if i != I_HEAVY]

seq = pd.read_csv(os.path.join(SMM, "SMM_Sequence_Table_hit_rates.csv"))
rna_non_g4 = sorted(seq.loc[(seq["Biomolecule Type"] == "RNA") &
                            (seq["Structure Type"] != "G-quadruplex"),
                            "Nucleic Acid Target"])
hits = pd.read_csv(os.path.join(SMM, "SMM_Target_Hits.csv"))
ng = [t + "_hit" for t in rna_non_g4 if t + "_hit" in hits.columns]
sub = hits[["Name"] + ng].set_index("Name").dropna(subset=ng)
pool = sub.reindex(NAMES)
in_pool = pool[ng].notna().all(axis=1).to_numpy()
h_ng = np.where(in_pool, pool[ng].fillna(0).to_numpy().sum(1), np.nan)
i_rna = [TGT.index(t) for t in RNA_G4]
nb = H[:, i_rna].sum(1)
Y = (nb > 0).astype(int)
M_PRIMARY = in_pool & ((nb > 0) | (h_ng > 0)) & ((nb > 0) | (H.sum(1) == 0))
M_SILENT = (nb > 0) | (H.sum(1) == 0)

BLOCKS = {
    "desc207":       (XDESC, DESC_NAMES),
    "intensive":     (XINT[:, INT_TERMS], [INT_NAMES[i] for i in INT_TERMS]),
    "desc+intensive": (np.hstack([XDESC, XINT[:, INT_TERMS]]),
                       DESC_NAMES + [INT_NAMES[i] for i in INT_TERMS]),
    "size_only":     (XINT[:, [I_HEAVY]], ["heavy_atoms"]),
    "ecfp":          (XFP, None),
}


def partition(groups, r):
    uniq = np.array(sorted(set(groups)))
    rs = np.random.default_rng(r).permutation(len(uniq))
    a = {u: int(rs[i] % NSPLIT) for i, u in enumerate(uniq)}
    fa = np.array([a[x] for x in groups])
    return [(np.where(fa != k)[0], np.where(fa == k)[0]) for k in range(NSPLIT)]


def metrics(y, s):
    base = y.mean()
    ap = average_precision_score(y, s)
    return dict(auroc=float(roc_auc_score(y, s)), auprc=float(ap),
                auprc_lift=float(ap / base) if base else None, base_rate=float(base))


def fit_oof(X, y, folds, kind="ebm", seed=0):
    s = np.empty(len(y), dtype=float)
    for tr, te in folds:
        if kind == "ebm":
            m = ExplainableBoostingClassifier(random_state=seed, n_jobs=1,
                                              interactions=0, outer_bags=8)
        else:
            m = HistGradientBoostingClassifier(early_stopping=False, random_state=seed)
        m.fit(X[tr], y[tr])
        s[te] = m.predict_proba(X[te])[:, 1]
    return s


if __name__ == "__main__":
    t0 = time.time()
    rows = []
    path = os.path.join(OUT, "s1_spine_cells.csv")
    FIELDS = ["task", "block", "model", "labels", "partition", "n", "n_pos", "base_rate",
              "auroc", "auprc", "auprc_lift", "n_features"]
    done = set()
    if os.path.exists(path):
        for r in csv.DictReader(open(path)):
            done.add((r["task"], r["block"], r["model"], r["labels"], r["partition"]))
    else:
        with open(path, "w", newline="") as f:
            csv.DictWriter(f, FIELDS).writeheader()
    fh = open(path, "a", newline="")
    W = csv.DictWriter(fh, FIELDS, extrasaction="ignore")

    tasks = [("F-RNA-vs-silent", M_SILENT), ("F-RNA-primary", M_PRIMARY)]
    for task, mask in tasks:
        mm = mask & INT_OK
        idx = np.where(mm)[0]
        g = SCAF[idx]; y = Y[idx]
        for block, (Xall, names) in BLOCKS.items():
            X = Xall[idx]
            model = "ebm" if block not in ("ecfp",) else "hgb"
            for r in range(NPART):
                key = (task, block, model, "real", str(r))
                if key in done:
                    continue
                folds = partition(g, r)
                if min(int(y[te].sum()) for _, te in folds) < 1:
                    continue
                s = fit_oof(X, y, folds, kind=model)
                mt = metrics(y, s)
                W.writerow(dict(task=task, block=block, model=model, labels="real",
                                partition=r, n=len(idx), n_pos=int(y.sum()),
                                n_features=X.shape[1], **mt))
                fh.flush()
                print(f"  {task:16s} {block:15s} p{r} auroc {mt['auroc']:.4f} "
                      f"({time.time()-t0:.0f}s)", flush=True)
            # permutation null, on the full block only
            if block == "desc+intensive":
                for r in range(min(5, NPART)):
                    key = (task, block, model, "permuted", str(r))
                    if key in done:
                        continue
                    folds = partition(g, r)
                    yy = np.random.default_rng(1000 + r).permutation(y)
                    s = fit_oof(X, yy, folds, kind=model)
                    mt = metrics(yy, s)
                    W.writerow(dict(task=task, block=block, model=model, labels="permuted",
                                    partition=r, n=len(idx), n_pos=int(yy.sum()),
                                    n_features=X.shape[1], **mt))
                    fh.flush()
                    print(f"  {task:16s} {block:15s} p{r} PERMUTED auroc {mt['auroc']:.4f}",
                          flush=True)
    fh.close()

    # ---- leave-one-target-out on the fold axis ----
    lpath = os.path.join(OUT, "s1_loto.csv")
    lrows = []
    mm = M_SILENT & INT_OK
    idx = np.where(mm)[0]
    Xf = BLOCKS["desc+intensive"][0][idx]
    g = SCAF[idx]
    for t in RNA_G4:
        j = TGT.index(t)
        hit_t = H[idx, j] > 0
        hit_other = H[idx][:, [k for k in i_rna if k != j]].sum(1) > 0
        # train label excludes target t entirely; evaluation is t's own hits against
        # compounds that hit no quadruplex at all
        y_tr = hit_other.astype(int)
        keep_eval = hit_t & (~hit_other)
        neg = (H[idx].sum(1) == 0)
        ev = np.where(keep_eval | neg)[0]
        if keep_eval.sum() < 10:
            lrows.append(dict(held_out=t, n_eval_pos=int(keep_eval.sum()), auroc=None,
                              note="fewer than 10 exclusive hits"))
            continue
        aur = []
        for r in range(min(5, NPART)):
            folds = partition(g, r)
            s = fit_oof(Xf, y_tr, folds, kind="ebm")
            yev = keep_eval[ev].astype(int)
            aur.append(roc_auc_score(yev, s[ev]))
        lrows.append(dict(held_out=t, n_eval_pos=int(keep_eval.sum()),
                          n_eval=int(len(ev)), auroc=round(float(np.mean(aur)), 4),
                          auroc_min=round(float(np.min(aur)), 4),
                          auroc_max=round(float(np.max(aur)), 4), note=""))
        print(f"  LOTO {t:14s} n_pos={int(keep_eval.sum()):3d} auroc={np.mean(aur):.4f}",
              flush=True)
    pd.DataFrame(lrows).to_csv(lpath, index=False)

    # ---- per-term curves from one EBM on the full variant ----
    mm = M_SILENT & INT_OK
    idx = np.where(mm)[0]
    Xf, names = BLOCKS["desc+intensive"][0][idx], BLOCKS["desc+intensive"][1]
    ebm = ExplainableBoostingClassifier(random_state=0, n_jobs=NJOBS, interactions=0,
                                        outer_bags=8, feature_names=names)
    ebm.fit(Xf, Y[idx])
    ex = ebm.explain_global()
    imp = ex.data()
    terms = pd.DataFrame({"term": imp["names"], "importance": imp["scores"]}) \
        .sort_values("importance", ascending=False)
    terms.to_csv(os.path.join(OUT, "s1_ebm_term_importance.csv"), index=False)
    curves = []
    for k, nm in enumerate(ebm.term_names_):
        dd = ex.data(k)
        if dd is None or dd.get("type") != "univariate":
            continue
        xs = dd.get("names", []); ys = dd.get("scores", [])
        for a, b in zip(xs[:len(ys)], ys):
            curves.append(dict(term=nm, x=a, score=b))
    pd.DataFrame(curves).to_csv(os.path.join(OUT, "s1_ebm_curves.csv"), index=False)
    print(f"\ntop terms:\n{terms.head(20).to_string(index=False)}")
    print(f"done in {time.time()-t0:.0f}s")
