#!/usr/bin/env python3
"""Plan v5 §2 — evaluate the GFN2-xTB electronic bet against the thresholds in
prereg_s2_xtb.md, which was committed before any of these fits.

    OMP_NUM_THREADS=1 python3 -I s2_xtb_eval.py <robin_repo> <cache_dir> <out_dir> [npart]
"""
import sys, os, csv, time, json
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score

REPO, CACHE, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
NPART = int(sys.argv[4]) if len(sys.argv) > 4 else 10
os.makedirs(OUT, exist_ok=True)
NSPLIT = 5
SMM = os.path.join(REPO, "SMM_full_results")
RNA_G4 = ["AKTIP", "EWSR1", "NRAS", "TERRA", "Zika3PrimeUTR", "Zika_NS5"]

d = np.load(os.path.join(CACHE, "phase2_features.npz"), allow_pickle=True)
NAMES = d["name"].astype(str); SCAF = d["scaffold"].astype(str)
TGT = list(d["targets"]); H = d["H"]
XDESC = d["Xdesc"]; X3D = d["X3d"]; HAS3D = d["has3d"]
s1 = np.load(os.path.join(CACHE, "s1_intensive.npz"), allow_pickle=True)
XINT = s1["X"]; INT_NAMES = [str(x) for x in s1["names"]]
I_HEAVY = INT_NAMES.index("heavy_atoms")
INT_T = [i for i in range(len(INT_NAMES)) if i != I_HEAVY]
s2 = np.load(os.path.join(CACHE, "s2_xtb.npz"), allow_pickle=True)
XE = s2["X"]; E_NAMES = [str(x) for x in s2["names"]]; E_OK = s2["ok"]
# the pre-registered size control: intensive electronic terms only
E_INTENSIVE = ["gap_eV", "hardness_eV", "electronegativity_eV", "electrophilicity_eV",
               "alpha_per_heavy", "dipole_per_heavy", "quad_norm_per_heavy",
               "etot_per_heavy_Eh"]
E_I = [E_NAMES.index(n) for n in E_INTENSIVE]

seq = pd.read_csv(os.path.join(SMM, "SMM_Sequence_Table_hit_rates.csv"))
rng = sorted(seq.loc[(seq["Biomolecule Type"] == "RNA") &
                     (seq["Structure Type"] != "G-quadruplex"), "Nucleic Acid Target"])
hits = pd.read_csv(os.path.join(SMM, "SMM_Target_Hits.csv"))
cols = [t + "_hit" for t in rng if t + "_hit" in hits.columns]
sub = hits[["Name"] + cols].set_index("Name").dropna(subset=cols)
pool = sub.reindex(NAMES); in_pool = pool[cols].notna().all(axis=1).to_numpy()
hng = np.where(in_pool, pool[cols].fillna(0).to_numpy().sum(1), np.nan)
nb = H[:, [TGT.index(t) for t in RNA_G4]].sum(1)
Y = (nb > 0).astype(int)
MASKS = {"F-RNA-vs-silent": (nb > 0) | (H.sum(1) == 0),
         "F-RNA-primary": in_pool & ((nb > 0) | (hng > 0)) & ((nb > 0) | (H.sum(1) == 0))}

BASE = np.hstack([XDESC, XINT[:, INT_T]])
BLOCKS = {
    "geom3d":                 X3D,
    "electronic":             XE,
    "electronic_intensive":   XE[:, E_I],
    "desc+intensive":         BASE,
    "desc+intensive+elec":    np.hstack([BASE, XE]),
    "desc+intensive+elec_int": np.hstack([BASE, XE[:, E_I]]),
}


def partition(g, r):
    u = np.array(sorted(set(g)))
    rs = np.random.default_rng(r).permutation(len(u))
    a = {x: int(rs[i] % NSPLIT) for i, x in enumerate(u)}
    fa = np.array([a[x] for x in g])
    return [(np.where(fa != k)[0], np.where(fa == k)[0]) for k in range(NSPLIT)]


if __name__ == "__main__":
    t0 = time.time()
    path = os.path.join(OUT, "s2_xtb_cells.csv")
    F = ["task", "block", "partition", "n", "n_pos", "n_features", "auroc"]
    seen = set()
    if os.path.exists(path):
        for r in csv.DictReader(open(path)):
            seen.add((r["task"], r["block"], r["partition"]))
    else:
        with open(path, "w", newline="") as f:
            csv.DictWriter(f, F).writeheader()
    fh = open(path, "a", newline="")
    W = csv.DictWriter(fh, F)
    # every block is evaluated on the SAME rows: compounds with 3D, intensive and xTB all present
    common = HAS3D & s1["ok"] & E_OK
    for task, mask in MASKS.items():
        idx = np.where(mask & common)[0]
        g = SCAF[idx]; y = Y[idx]
        for block, Xall in BLOCKS.items():
            X = Xall[idx]
            for r in range(NPART):
                if (task, block, str(r)) in seen:
                    continue
                folds = partition(g, r)
                if min(int(y[te].sum()) for _, te in folds) < 1:
                    continue
                s = np.empty(len(y))
                for tr, te in folds:
                    m = HistGradientBoostingClassifier(early_stopping=False, random_state=0)
                    m.fit(X[tr], y[tr]); s[te] = m.predict_proba(X[te])[:, 1]
                W.writerow(dict(task=task, block=block, partition=r, n=len(idx),
                                n_pos=int(y.sum()), n_features=X.shape[1],
                                auroc=round(float(roc_auc_score(y, s)), 4)))
                fh.flush()
            print(f"  {task:16s} {block:24s} done ({time.time()-t0:.0f}s)", flush=True)
    fh.close()

    df = pd.read_csv(path)
    lines = []
    def P(s=""):
        lines.append(s); print(s)
    P("## GFN2-xTB electronic bet — results against prereg_s2_xtb.md\n")
    for task in MASKS:
        sub_ = df[df.task == task]
        if not len(sub_):
            continue
        piv = sub_.pivot_table(index="partition", columns="block", values="auroc")
        P(f"### {task}  (n = {int(sub_.n.iloc[0])}, positives = {int(sub_.n_pos.iloc[0])})\n")
        P("| block | features | mean AUROC | min | max |")
        P("|---|---|---|---|---|")
        for b in BLOCKS:
            if b not in piv:
                continue
            v = piv[b].dropna()
            nf = int(sub_[sub_.block == b].n_features.iloc[0])
            P(f"| {b} | {nf} | {v.mean():.4f} | {v.min():.4f} | {v.max():.4f} |")
        P()
        def paired(a, b):
            if a not in piv or b not in piv:
                return None
            x = (piv[a] - piv[b]).dropna()
            return x.mean(), x.std(ddof=1), len(x)
        P("| test | paired diff | sd | partitions | verdict |")
        P("|---|---|---|---|---|")
        w = paired("electronic", "geom3d")
        if w:
            P(f"| **Bar 1** electronic > geom3d | {w[0]:+.4f} | {w[1]:.4f} | {w[2]} | "
              f"**{'PASS' if w[0] > 0 else 'FAIL'}** |")
        w = paired("desc+intensive+elec", "desc+intensive")
        if w:
            P(f"| **Bar 2** the bet: +elec over base | {w[0]:+.4f} | {w[1]:.4f} | {w[2]} | "
              f"**{'PASS' if w[0] > w[1] else 'FAIL'}** |")
        w = paired("desc+intensive+elec_int", "desc+intensive")
        if w:
            P(f"| size control: +intensive elec only | {w[0]:+.4f} | {w[1]:.4f} | {w[2]} | "
              f"**{'PASS' if w[0] > w[1] else 'FAIL'}** |")
        P()
    with open(os.path.join(OUT, "s2_xtb_summary.md"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"done in {time.time()-t0:.0f}s")
