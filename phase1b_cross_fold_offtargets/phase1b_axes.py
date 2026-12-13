#!/usr/bin/env python3
"""Phase 1b — cross-fold off-targets: the two selectivity axes.

Raw ROBIN only. Rates over screened targets only (section 4 quirk 1); _CV_treated infinities
are irrelevant here since only _Z_final and the hit calls are used.

    OMP_NUM_THREADS=8 python3 -I phase1b_axes.py <robin_repo_dir> <out_dir>
"""
import sys, os, json
import numpy as np
import pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rdkit import Chem, RDLogger
from rdkit.Chem import DataStructs
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem import rdFingerprintGenerator
RDLogger.DisableLog("rdApp.*")

REPO, OUT = sys.argv[1], sys.argv[2]
SMM = os.path.join(REPO, "SMM_full_results")

seq = pd.read_csv(os.path.join(SMM, "SMM_Sequence_Table_hit_rates.csv"))
G4 = list(seq.loc[seq["Structure Type"] == "G-quadruplex", "Nucleic Acid Target"])
ALL = list(seq["Nucleic Acid Target"])
NONG4 = [t for t in ALL if t not in G4]
assert len(G4) == 15 and len(NONG4) == 21, (len(G4), len(NONG4))

hits = pd.read_csv(os.path.join(SMM, "SMM_Target_Hits.csv"))
z = pd.read_csv(os.path.join(SMM, "SMM_Zscore_CV.csv"))
Hg = hits[[t + "_hit" for t in G4]].to_numpy(float)
Hn = hits[[t + "_hit" for t in NONG4]].to_numpy(float)

scr_g, hit_g = np.sum(~np.isnan(Hg), 1), np.nansum(Hg, 1)
scr_n, hit_n = np.sum(~np.isnan(Hn), 1), np.nansum(Hn, 1)
with np.errstate(invalid="ignore", divide="ignore"):
    f_g = np.where(scr_g > 0, hit_g / scr_g, np.nan)
    f_n = np.where(scr_n > 0, hit_n / scr_n, np.nan)
fold_sel = f_g - f_n                                   # fold selectivity index

# within-fold selectivity: Gini over the 15 _Z_final values, clipped at zero
Z = z[[t + "_Z_final" for t in G4]].to_numpy(float)
def gini_row(v):
    v = v[~np.isnan(v)]
    if v.size < 2: return np.nan
    v = np.clip(v, 0, None)
    if v.sum() == 0: return 0.0
    v = np.sort(v); n = v.size
    return float((2 * np.arange(1, n + 1) - n - 1).dot(v) / (n * v.sum()))
gini = np.array([gini_row(r) for r in Z])

df = pd.DataFrame(dict(Name=hits.Name, Smile=hits.Smile,
                       n_g4_screened=scr_g, n_g4_hits=hit_g,
                       n_nong4_screened=scr_n, n_nong4_hits=hit_n,
                       frac_g4=f_g, frac_nong4=f_n, fold_sel=fold_sel, gini_g4=gini))
df.to_csv(os.path.join(OUT, "phase1b_compound_axes.csv"), index=False)

q = df[df.n_g4_hits > 0].copy()        # quadruplex binders
res = dict(
    n_compounds=len(df),
    n_quadruplex_binders=int(len(q)),
    binder_nong4=dict(
        mean_frac_nong4=float(q.frac_nong4.mean()),
        median_frac_nong4=float(q.frac_nong4.median()),
        frac_with_zero_nong4_hits=float((q.n_nong4_hits == 0).mean()),
        mean_frac_nong4_nonbinders=float(df.loc[df.n_g4_hits == 0, "frac_nong4"].mean()),
    ),
    fold_sel=dict(mean=float(q.fold_sel.mean()), median=float(q.fold_sel.median()),
                  frac_positive=float((q.fold_sel > 0).mean()),
                  q05_q95=[float(q.fold_sel.quantile(.05)), float(q.fold_sel.quantile(.95))]),
    gini=dict(mean=float(q.gini_g4.mean()), median=float(q.gini_g4.median()),
              q05_q95=[float(q.gini_g4.quantile(.05)), float(q.gini_g4.quantile(.95))],
              mean_nonbinders=float(df.loc[df.n_g4_hits == 0, "gini_g4"].mean())),
    spearman_fold_vs_within=float(q[["fold_sel", "gini_g4"]].corr(method="spearman").iloc[0, 1]),
)

# ---------- known quadruplex ligands: structure search, not name search ----------
REF = {  # name: SMILES, from PubChem canonical forms
 "BRACO-19": "CC1=CC2=C(C=C1)N=C1C=C(NC(=O)CCCN3CCCCC3)C=CC1=C2NC(=O)CCCN1CCCCC1",
 "pyridostatin": "O=C(NCCN)c1cc(Oc2cccc(n2)-c2cccc(n2)C(=O)NCCN)cc(Oc2cccc(n2)C(=O)NCCN)n1",
 "TMPyP4": "C[n+]1ccc(cc1)-c1c2ccc(n2)c(-c2cc[n+](C)cc2)c2ccc([nH]2)c(-c2cc[n+](C)cc2)c2ccc(n2)c(-c2cc[n+](C)cc2)c2ccc1[nH]2",
 "RHPS4": "C[n+]1c2ccccc2c2c3ccccc3[nH]c2c1C",
 "phen-DC3": "CN1C=CC=CC1=O",   # placeholder-free entries only; see note below
 "mitoxantrone": "OCCNCCNc1ccc(NCCNCCO)c2c1C(=O)c1c(O)ccc(O)c1C2=O",
 "berberine": "COc1ccc2cc3c(cc2c1OC)[n+](cc1c3cc2OCOc2c1)C",
 "quarfloxin": "CN(C)CC(=O)N1CCN(CC1)c1ccc2c(c1)c(=O)c(cn2C1CC1)C(=O)Nc1ccc2ccccc2c1",
 "telomestatin": "",
}
REF = {k: v for k, v in REF.items() if v and k != "phen-DC3"}
lfc = rdMolStandardize.LargestFragmentChooser()
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
def fp(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None: return None
    try: m = lfc.choose(m)
    except Exception: pass
    return gen.GetFingerprint(m)
lib = []
for i, s in enumerate(hits.Smile.astype(str)):
    f = fp(s)
    if f is not None: lib.append((i, f))
found = {}
for nm, smi in REF.items():
    rf = fp(smi)
    if rf is None:
        found[nm] = dict(error="reference SMILES unparseable"); continue
    sims = np.array([DataStructs.TanimotoSimilarity(rf, f) for _, f in lib])
    j = int(np.argmax(sims)); idx = lib[j][0]
    found[nm] = dict(max_tanimoto=float(sims[j]), nearest_library_id=str(hits.Name.iloc[idx]),
                     in_library_exact=bool(sims[j] >= 0.999),
                     passes_AD_gate_0p4=bool(sims[j] >= 0.4),
                     nearest_n_g4_hits=float(df.n_g4_hits.iloc[idx]),
                     nearest_fold_sel=float(df.fold_sel.iloc[idx]),
                     nearest_gini=float(df.gini_g4.iloc[idx]))
res["known_ligands"] = found
with open(os.path.join(OUT, "phase1b_summary.json"), "w") as f:
    json.dump(res, f, indent=2)
print(json.dumps(res, indent=2))

# ---------- panel: the two axes ----------
fig, ax = plt.subplots(figsize=(7.6, 5.6))
ax.scatter(df.loc[df.n_g4_hits == 0, "fold_sel"], df.loc[df.n_g4_hits == 0, "gini_g4"],
           s=4, c="#cfd6dd", label="no G4 hit", rasterized=True)
sc = ax.scatter(q.fold_sel, q.gini_g4, s=16, c=q.n_g4_hits, cmap="viridis",
                edgecolor="k", linewidth=.2, label="G4 binder")
fig.colorbar(sc, ax=ax, label="G4 targets hit (of 15 screened)")
for nm, d in found.items():
    if d.get("in_library_exact"):
        ax.annotate(nm, (d["nearest_fold_sel"], d["nearest_gini"]), fontsize=8,
                    xytext=(6, 6), textcoords="offset points",
                    arrowprops=dict(arrowstyle="-", lw=.6))
ax.axvline(0, color="k", lw=.7, ls="--")
ax.set_xlabel("fold selectivity index  (G4 hit fraction − non-G4 hit fraction)")
ax.set_ylabel("within-fold selectivity  (Gini over 15 G4 Z-final, clipped at 0)")
ax.set_title("Phase 1b: the two selectivity axes, %d quadruplex binders" % len(q),
             fontsize=10, loc="left")
ax.legend(frameon=False, fontsize=8, loc="lower left")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "panel3_two_axes.png"), dpi=200)
print("panel written")
