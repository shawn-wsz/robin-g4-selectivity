#!/usr/bin/env python3
"""Phase 8, post-hoc amendment A3.

Does the external G4-activity set need the 224-term model, or does the single
committed planarity term account for it?

Takes T6's committed per-compound table (which carries both cells' predictions
for every external compound) and adds one column the T6 run never computed:
`pbf`, the plane-of-best-fit value, from the same `s1_intensive_features`
featuriser the shipped model uses, so the term definition cannot drift.

Three questions, in order:
  1. Does the committed 0.758 A crossing -- fitted inside ROBIN on
     F-RNA-vs-silent and never exposed to these compounds or this assay --
     separate external actives from external inactives?
  2. How does `pbf` alone rank the external set against each fitted cell,
     paired on the same compounds?
  3. Does either cell's top-of-list beat the single term's top-of-list?

Usage: t1_pbf_baseline.py <t6a_external_compounds.csv> <spine_scripts_dir> <out_dir>
"""
import os, sys, numpy as np, pandas as pd

EXT, SPINE, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(OUT, exist_ok=True)

# the intensive featuriser reads sys.argv at import, so set it before importing
sys.argv = ["s1_intensive_features.py", OUT, "4"]
sys.path.insert(0, SPINE)
import s1_intensive_features as sif
from rdkit import RDLogger
RDLogger.DisableLog("rdApp.*")

CROSSING = 0.758          # rerun_2026-12-23 s1 curve table, F-RNA-vs-silent
SILENT, PRIMARY = "pred_F-RNA-vs-silent", "pred_F-RNA-primary"

d = pd.read_csv(EXT)
# T6's own primary stratum: in domain, label unambiguous, deduplicated, AND with
# ROBIN library members excluded. The exclusion is T6's pre-registered leakage
# filter and it matters: three compounds in the stratum (CHEMBL2312756,
# CHEMBL101309 avasimibe, CHEMBL405759) sit at Tanimoto 1.0 to the library, so
# they are training compounds for anything fitted on ROBIN. All three are
# inactive, so including them moves the base rate from 0.6271 to 0.6232. An
# unfitted baseline such as `pbf` may legitimately be scored on all 483, but a
# fitted cell may not, and comparing the two requires one population, so every
# figure below uses 480.
sub = d[(d.in_domain & ~d.label_ambiguous & d.dedup_keep
         & ~d.in_robin_library)].reset_index(drop=True)
assert len(sub) == 480, f"expected T6's 480-row stratum, got {len(sub)}"

i_pbf = list(sif.NAMES).index("pbf")
from multiprocessing import Pool
with Pool(4) as pool:
    rows = pool.map(sif.row, list(enumerate(sub.smiles_parent.astype(str))))
vals = np.full(len(sub), np.nan)
for i, r in rows:
    if r is not None:
        vals[i] = float(r[i_pbf])
sub["pbf"] = vals
assert np.isfinite(sub.pbf).all(), "pbf did not compute for every compound"
sub.to_csv(f"{OUT}/t1_external_with_pbf.csv", index=False)

y = sub.y_external.to_numpy().astype(int)
n, base = len(y), y.mean()
S = {"pbf_alone": -sub.pbf.to_numpy(), "F-RNA-vs-silent": sub[SILENT].to_numpy(),
     "F-RNA-primary": sub[PRIMARY].to_numpy()}
rng = np.random.default_rng(0)

# --- 1. the committed crossing, applied unchanged ----------------------------
from scipy.stats import fisher_exact, mannwhitneyu
flat = (sub.pbf < CROSSING).to_numpy()
tab = np.array([[int((flat & (y == 1)).sum()), int((flat & (y == 0)).sum())],
                [int((~flat & (y == 1)).sum()), int((~flat & (y == 0)).sum())]])
orr, pfish = fisher_exact(tab)
u = mannwhitneyu(sub.pbf[y == 1], sub.pbf[y == 0])
pd.DataFrame([{
    "crossing_angstrom": CROSSING, "n": n, "base_rate": base,
    "flat_active": tab[0, 0], "flat_inactive": tab[0, 1],
    "nonflat_active": tab[1, 0], "nonflat_inactive": tab[1, 1],
    "flat_precision": tab[0, 0] / tab[0].sum(), "nonflat_precision": tab[1, 0] / tab[1].sum(),
    "flat_lift_over_base": (tab[0, 0] / tab[0].sum()) / base,
    "odds_ratio": orr, "fisher_p": pfish,
    "median_pbf_active": float(sub.pbf[y == 1].median()),
    "median_pbf_inactive": float(sub.pbf[y == 0].median()),
    "mannwhitney_p": float(u.pvalue),
}]).to_csv(f"{OUT}/t1_pbf_crossing_transfer.csv", index=False)

# --- 2. pbf alone against each fitted cell, paired ---------------------------
from sklearn.metrics import roc_auc_score, average_precision_score

def boot_auc(s, m=2000):
    o = np.empty(m)
    for b in range(m):
        i = rng.integers(0, n, n)
        o[b] = roc_auc_score(y[i], s[i]) if 0 < y[i].sum() < n else np.nan
    return np.nanpercentile(o, [2.5, 97.5])

recs = []
for name, s in S.items():
    lo, hi = boot_auc(s)
    ap = average_precision_score(y, s)
    recs.append({"ranking": name, "n": n, "n_pos": int(y.sum()), "base_rate": base,
                 "auroc": roc_auc_score(y, s), "auroc_lo": lo, "auroc_hi": hi,
                 "auprc": ap, "auprc_lift": ap / base})
pd.DataFrame(recs).to_csv(f"{OUT}/t1_pbf_vs_cells.csv", index=False)

diffs = []
for cell in ("F-RNA-vs-silent", "F-RNA-primary"):
    dd = np.empty(2000)
    for b in range(2000):
        i = rng.integers(0, n, n)
        dd[b] = (np.nan if not 0 < y[i].sum() < n
                 else roc_auc_score(y[i], S["pbf_alone"][i]) - roc_auc_score(y[i], S[cell][i]))
    lo, hi = np.nanpercentile(dd, [2.5, 97.5])
    diffs.append({"comparison": f"pbf_alone minus {cell}", "mean_diff": float(np.nanmean(dd)),
                  "lo": lo, "hi": hi, "excludes_tie": bool(lo > 0 or hi < 0)})
pd.DataFrame(diffs).to_csv(f"{OUT}/t1_pbf_paired_auroc.csv", index=False)

# --- 3. top of list, paired --------------------------------------------------
rows = []
for k in (5, 10, 24, 48, 97):
    cnt = {m: int(y[np.argsort(-s)[:k]].sum()) for m, s in S.items()}
    dd = np.empty(2000)
    for b in range(2000):
        i = rng.integers(0, n, n)
        yb = y[i]
        dd[b] = (yb[np.argsort(-S["F-RNA-primary"][i])[:k]].sum()
                 - yb[np.argsort(-S["pbf_alone"][i])[:k]].sum())
    lo, hi = np.percentile(dd, [2.5, 97.5])
    # and the cell-against-cell comparison, the one the shipped list turns on
    dc = np.empty(2000)
    for b in range(2000):
        i = rng.integers(0, n, n)
        yb = y[i]
        dc[b] = (yb[np.argsort(-S["F-RNA-primary"][i])[:k]].sum()
                 - yb[np.argsort(-S["F-RNA-vs-silent"][i])[:k]].sum())
    clo, chi = np.percentile(dc, [2.5, 97.5])
    rows.append({"k": k, "expected_by_chance": k * base,
                 "primary": cnt["F-RNA-primary"], "pbf_alone": cnt["pbf_alone"],
                 "silent": cnt["F-RNA-vs-silent"],
                 "primary_minus_pbf": cnt["F-RNA-primary"] - cnt["pbf_alone"],
                 "lo": lo, "hi": hi, "p_pbf_ge_primary": float(np.mean(dd <= 0)),
                 "primary_minus_silent": cnt["F-RNA-primary"] - cnt["F-RNA-vs-silent"],
                 "cell_lo": clo, "cell_hi": chi,
                 "p_silent_ge_primary": float(np.mean(dc <= 0))})
pd.DataFrame(rows).to_csv(f"{OUT}/t1_pbf_top_of_list.csv", index=False)

from scipy.stats import spearmanr
print(f"n={n} actives={int(y.sum())} base={base:.4f}")
print(f"crossing: flat {tab[0,0]}/{tab[0].sum()} active vs {tab[1,0]}/{tab[1].sum()}, OR {orr:.3f}, p {pfish:.3g}")
for r in recs:
    print(f"  {r['ranking']:16s} AUROC {r['auroc']:.4f} [{r['auroc_lo']:.4f},{r['auroc_hi']:.4f}] AUPRC {r['auprc']:.4f}")
for r in diffs:
    print(f"  {r['comparison']:34s} {r['mean_diff']:+.4f} [{r['lo']:+.4f},{r['hi']:+.4f}] tie excluded: {r['excludes_tie']}")
for c, lab in ((SILENT, "silent"), (PRIMARY, "primary")):
    print(f"  pbf vs {lab:8s} rho {spearmanr(sub.pbf, sub[c]).statistic:+.4f}")
print("  k  primary pbf silent | primary-silent 95% CI, P(silent>=primary)")
for r in rows:
    print(f"  {r['k']:>3} {r['primary']:>7} {r['pbf_alone']:>3} {r['silent']:>6} | "
          f"{r['primary_minus_silent']:+d} [{r['cell_lo']:+.0f},{r['cell_hi']:+.0f}] "
          f"p={r['p_silent_ge_primary']:.3f}")
