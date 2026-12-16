#!/usr/bin/env python3
"""Phase 1 — does discrimination between G-quadruplexes exist?

Reads the RAW ROBIN repo only (no derived files). Run with:
    OMP_NUM_THREADS=8 python3 -I phase1_overlap.py <robin_repo_dir> <out_dir>
"""
import sys, os, json, itertools
import numpy as np
import pandas as pd

REPO, OUT = sys.argv[1], sys.argv[2]
# optional: argv[3] = comma-separated targets to exclude, argv[4] = filename suffix
EXCL = [x for x in (sys.argv[3].split(",") if len(sys.argv) > 3 and sys.argv[3] else [])]
SUF = sys.argv[4] if len(sys.argv) > 4 else ""
os.makedirs(OUT, exist_ok=True)
SMM = os.path.join(REPO, "SMM_full_results")
RNG = np.random.default_rng(0)
NPERM = 1000

# ---------- 1. targets, from the raw sequence table ----------
seq = pd.read_csv(os.path.join(SMM, "SMM_Sequence_Table_hit_rates.csv"))
g4 = seq[seq["Structure Type"] == "G-quadruplex"]
dna = sorted(g4.loc[g4["Biomolecule Type"] == "DNA", "Nucleic Acid Target"])
rna = sorted(g4.loc[g4["Biomolecule Type"] == "RNA", "Nucleic Acid Target"])
dna = [t for t in dna if t not in EXCL]
rna = [t for t in rna if t not in EXCL]
TGT = dna + rna                      # blocked: DNA first, then RNA
NDNA = len(dna)                      # backbone boundary: index < NDNA is DNA, >= NDNA is RNA
# Never hard-code the boundary. With EXCL=["MYCN"] it is 8, not 9, and a literal 9 silently
# moves AKTIP (first RNA target alphabetically) into the DNA block. The earlier form of this
# assert was skipped whenever EXCL was non-empty, i.e. in exactly the run that needed it.
assert sorted(dna + rna + EXCL) == sorted(
    g4["Nucleic Acid Target"].tolist()), (dna, rna, EXCL)
assert NDNA == 9 - len([t for t in EXCL if t in set(g4.loc[
    g4["Biomolecule Type"] == "DNA", "Nucleic Acid Target"])]), (dna, EXCL)
assert len(rna) == 6 - len([t for t in EXCL if t in set(g4.loc[
    g4["Biomolecule Type"] == "RNA", "Nucleic Acid Target"])]), (rna, EXCL)

hits = pd.read_csv(os.path.join(SMM, "SMM_Target_Hits.csv"))
cols = [t + "_hit" for t in TGT]
missing = [c for c in cols if c not in hits.columns]
assert not missing, missing

# ---------- 2. restrict to compounds with non-null calls on all 15 ----------
sub = hits[["Name", "Smile"] + cols]
full = sub.dropna(subset=cols).copy()
H = full[cols].to_numpy(dtype=np.int8)
n_all, n_full = len(sub), len(full)
marg = H.mean(0)                                  # per-target hit rate in this subset
per_cmpd = H.sum(1)

# ---------- 3. pairwise Jaccard and observed/expected ----------
k = len(TGT)
co = H.T.astype(np.int64) @ H.astype(np.int64)    # k x k co-hit counts
J = np.zeros((k, k)); OE = np.full((k, k), np.nan)
for i in range(k):
    for j in range(k):
        union = co[i, i] + co[j, j] - co[i, j]
        J[i, j] = co[i, j] / union if union else np.nan
        exp = n_full * marg[i] * marg[j]
        OE[i, j] = co[i, j] / exp if exp > 0 else np.nan
np.fill_diagonal(J, np.nan)
np.fill_diagonal(OE, np.nan)

# ---------- 4. permutation null: shuffle each compound's hits across the 15 ----------
# degree-preserving: every compound keeps its number of G4 hits, loses which ones.
null_co = np.zeros((NPERM, k, k), dtype=np.int32)
order = np.argsort(per_cmpd, kind="stable")
Hs = H[order]
degs = per_cmpd[order]
for p in range(NPERM):
    P = np.zeros_like(Hs)
    for d in np.unique(degs):
        if d == 0:
            continue
        idx = np.flatnonzero(degs == d)
        # for each row, choose d of k columns
        picks = np.argsort(RNG.random((len(idx), k)), axis=1)[:, :d]
        P[idx[:, None], picks] = 1
    null_co[p] = P.T.astype(np.int64) @ P.astype(np.int64)

pairs = list(itertools.combinations(range(k), 2))
rows = []
for i, j in pairs:
    obs = co[i, j]
    nd = null_co[:, i, j]
    # two-sided empirical p with +1 smoothing
    p_hi = (np.sum(nd >= obs) + 1) / (NPERM + 1)
    p_lo = (np.sum(nd <= obs) + 1) / (NPERM + 1)
    p = min(1.0, 2 * min(p_hi, p_lo))
    disc = int(np.sum((H[:, i] == 1) ^ (H[:, j] == 1)))      # hits one, not the other
    rows.append(dict(
        a=TGT[i], b=TGT[j],
        type=("DNA-DNA" if i < NDNA and j < NDNA
              else "RNA-RNA" if i >= NDNA and j >= NDNA else "DNA-RNA"),
        n_a=int(co[i, i]), n_b=int(co[j, j]), n_both=int(obs),
        jaccard=J[i, j], oe=OE[i, j],
        null_mean=float(nd.mean()), null_oe=obs / nd.mean() if nd.mean() > 0 else np.nan,
        p_perm=p, n_discriminating=disc,
        n_a_not_b=int(np.sum((H[:, i] == 1) & (H[:, j] == 0))),
        n_b_not_a=int(np.sum((H[:, j] == 1) & (H[:, i] == 0))),
    ))
pt = pd.DataFrame(rows)
# Benjamini-Hochberg
m = len(pt)
o = np.argsort(pt.p_perm.values)
q = np.empty(m); run = 1.0
for r in range(m - 1, -1, -1):
    run = min(run, pt.p_perm.values[o[r]] * m / (r + 1))
    q[o[r]] = run
pt["q_bh"] = q
pt.to_csv(os.path.join(OUT, "phase1_pair_table" + SUF + ".csv"), index=False)

# ---------- 5. hits-per-compound distribution ----------
dist = pd.Series(per_cmpd).value_counts().sort_index()
dist.index.name = "n_quadruplexes_hit"
dist.name = "n_compounds"
dist.to_csv(os.path.join(OUT, "phase1_hits_per_compound" + SUF + ".csv"))

pos = per_cmpd[per_cmpd > 0]
strict = int(np.sum((per_cmpd > 0) & (per_cmpd < k)))

# ---------- 6. DNA vs RNA stratification ----------
def grp(name):
    s = pt[pt.type == name]
    return dict(n_pairs=len(s), mean_oe=s.oe.mean(), median_oe=s.oe.median(),
                mean_jaccard=s.jaccard.mean(), median_jaccard=s.jaccard.median(),
                median_n_disc=s.n_discriminating.median())
strata = {t: grp(t) for t in ["DNA-DNA", "RNA-RNA", "DNA-RNA"]}

# per-compound backbone preference: of a compound's G4 hits, how many are DNA?
nd_hits = H[:, :NDNA].sum(1); nr_hits = H[:, NDNA:].sum(1)
both = (nd_hits > 0) & (nr_hits > 0)
only_dna = (nd_hits > 0) & (nr_hits == 0)
only_rna = (nr_hits > 0) & (nd_hits == 0)
# expected under the degree-preserving null
null_mix = []
for p in range(200):
    P = np.zeros_like(Hs)
    for d in np.unique(degs):
        if d == 0: continue
        idx = np.flatnonzero(degs == d)
        picks = np.argsort(RNG.random((len(idx), k)), axis=1)[:, :d]
        P[idx[:, None], picks] = 1
    a = P[:, :NDNA].sum(1); b = P[:, NDNA:].sum(1)
    null_mix.append([int(np.sum((a > 0) & (b == 0))), int(np.sum((b > 0) & (a == 0))),
                     int(np.sum((a > 0) & (b > 0)))])
null_mix = np.array(null_mix)

# ---------- 7. sufficiency gate ----------
floor = 50
clear = pt[pt.n_discriminating >= floor]
# pooled: union of compounds that discriminate at least one pair
disc_any = np.zeros(n_full, dtype=bool)
for i, j in pairs:
    disc_any |= (H[:, i] == 1) ^ (H[:, j] == 1)
pooled = int(disc_any.sum())

summary = dict(
    n_compounds_in_file=int(n_all), n_full_calls_15=int(n_full),
    marginal_hit_rate={t: float(r) for t, r in zip(TGT, marg)},
    marginal_hit_count={t: int(c) for t, c in zip(TGT, np.diag(co))},
    n_compounds_with_any_g4_hit=int((per_cmpd > 0).sum()),
    n_strict_subset=strict,
    frac_strict_subset_of_positives=float(strict / max(1, (per_cmpd > 0).sum())),
    max_hits_per_compound=int(per_cmpd.max()),
    mean_hits_given_positive=float(pos.mean()),
    median_jaccard=float(np.nanmedian(pt.jaccard)),
    jaccard_range=[float(pt.jaccard.min()), float(pt.jaccard.max())],
    median_oe=float(np.nanmedian(pt.oe)),
    oe_range=[float(pt.oe.min()), float(pt.oe.max())],
    n_pairs_p05=int((pt.p_perm < 0.05).sum()),
    n_pairs_q05=int((pt.q_bh < 0.05).sum()),
    n_pairs_above_null=int((pt.n_both > pt.null_mean).sum()),
    strata=strata,
    backbone_observed=dict(only_dna=int(only_dna.sum()), only_rna=int(only_rna.sum()),
                           both=int(both.sum())),
    backbone_null_mean=dict(only_dna=float(null_mix[:, 0].mean()),
                            only_rna=float(null_mix[:, 1].mean()),
                            both=float(null_mix[:, 2].mean())),
    sufficiency_floor=floor,
    n_pairs_clearing_floor=int(len(clear)),
    min_n_discriminating=int(pt.n_discriminating.min()),
    median_n_discriminating=float(pt.n_discriminating.median()),
    pooled_discriminating_compounds=pooled,
)
with open(os.path.join(OUT, "phase1_summary" + SUF + ".json"), "w") as f:
    json.dump(summary, f, indent=2)

pd.DataFrame(OE, index=TGT, columns=TGT).to_csv(os.path.join(OUT, "phase1_oe_matrix" + SUF + ".csv"))
pd.DataFrame(J, index=TGT, columns=TGT).to_csv(os.path.join(OUT, "phase1_jaccard_matrix" + SUF + ".csv"))
print(json.dumps(summary, indent=2))
