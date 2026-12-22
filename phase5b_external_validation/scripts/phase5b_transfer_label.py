#!/usr/bin/env python3
"""Phase 5b, experiment 5b-1 — cross-backbone transfer at the label level.

Pre-registered in prereg_addendum_2026-12-21.md section 2, committed before this ran.

Of the compounds that hit ROBIN's KRAS promoter DNA quadruplex, how many hit an RNA
quadruplex, against a null that preserves both margins? This is the KRAS-specific version of
Phase 1's dual-backbone finding (O/E 0.80, p = 0.002), which was only ever computed in
aggregate over all dual-backbone binders.

NOT the external validation. The external KRAS 5'UTR quadruplexes have no ROBIN labels and do
not appear on any axis here. What this produces is the ROBIN-side half of prereg.md test 1 and
the prediction that Phase 4b's model-based half will be checked against.

The curveball null is the same algorithm, burn-in and gap as
phase1_discrimination_gate/scripts/phase1_backbone_null.py, so the numbers are comparable with
Phase 1's. Duplicated rather than imported: this repository has no shared module by design.

    OMP_NUM_THREADS=4 python3 -I phase5b_transfer_label.py <robin_repo_dir> <out_dir>
"""
import sys, os, json
import numpy as np
import pandas as pd

REPO, OUT = sys.argv[1], sys.argv[2]
EXCL = [x for x in (sys.argv[3].split(",") if len(sys.argv) > 3 and sys.argv[3] else ["MYCN"])]
SUF = sys.argv[4] if len(sys.argv) > 4 else ""
os.makedirs(OUT, exist_ok=True)
SMM = os.path.join(REPO, "SMM_full_results")
RNG = np.random.default_rng(2)
NDRAW, BURN, GAP = 2000, 20000, 2000
GENE = "KRAS"

# ---------- 1. targets, from the raw sequence table ----------
seq = pd.read_csv(os.path.join(SMM, "SMM_Sequence_Table_hit_rates.csv"))
g4 = seq[seq["Structure Type"] == "G-quadruplex"]
dna = sorted(g4.loc[g4["Biomolecule Type"] == "DNA", "Nucleic Acid Target"])
rna = sorted(g4.loc[g4["Biomolecule Type"] == "RNA", "Nucleic Acid Target"])
dna = [t for t in dna if t not in EXCL]
rna = [t for t in rna if t not in EXCL]
TGT = dna + rna                       # blocked: DNA first, then RNA
k, nd = len(TGT), len(dna)            # never hard-code nd; EXCL changes it (Phase 1 bug)
assert GENE in dna, (GENE, dna)
assert sorted(dna + rna + EXCL) == sorted(g4["Nucleic Acid Target"].tolist()), (dna, rna, EXCL)
KI = TGT.index(GENE)

# ---------- 2. complete-case hit matrix ----------
hits = pd.read_csv(os.path.join(SMM, "SMM_Target_Hits.csv"))
cols = [t + "_hit" for t in TGT]
H = hits[cols].dropna().to_numpy(dtype=np.int8)
deg = H.sum(1)
act = np.flatnonzero(deg > 0)
co_obs = (H.T.astype(np.int64) @ H.astype(np.int64))
n_compounds, n_binders = int(H.shape[0]), int(act.size)
print(f"[shape] targets={k} (dna={nd}, rna={k-nd}) compounds={n_compounds} g4_binders={n_binders}")
if EXCL == ["MYCN"]:                  # Phase 1's primary set, reproduced as a guard
    assert (n_compounds, n_binders) == (19190, 759), (n_compounds, n_binders)

# ---------- 3. curveball null (plain; both margins preserved) ----------
BLOCKS = [list(range(k))]

def curveball():
    sets = [set(np.flatnonzero(H[r])) for r in act]
    na = len(sets)

    def trades(n):
        for _ in range(n):
            i, j = RNG.integers(na), RNG.integers(na)
            if i == j:
                continue
            for bl in BLOCKS:
                bs = set(bl)
                A, B = sets[i] & bs, sets[j] & bs
                shared = A & B
                free = list((A | B) - shared)
                if not free:
                    continue
                need = len(A) - len(shared)
                RNG.shuffle(free)
                sets[i] = (sets[i] - bs) | shared | set(free[:need])
                sets[j] = (sets[j] - bs) | shared | set(free[need:])

    trades(BURN)
    co = np.zeros((NDRAW, k, k), dtype=np.int32)
    pooled = np.zeros((NDRAW, 2), dtype=np.int32)      # KRAS & any-RNA, KRAS & any-other-DNA
    other_dna = [i for i in range(nd) if i != KI]
    for d in range(NDRAW):
        trades(GAP)
        P = np.zeros((na, k), dtype=np.int8)
        for r, s in enumerate(sets):
            P[r, list(s)] = 1
        co[d] = P.T.astype(np.int64) @ P.astype(np.int64)
        kr = P[:, KI] > 0
        pooled[d] = [int(np.sum(kr & (P[:, nd:].sum(1) > 0))),
                     int(np.sum(kr & (P[:, other_dna].sum(1) > 0)))]
    return co, pooled

co_null, pooled_null = curveball()

def two_sided(draws, obs):
    hi = (np.sum(draws >= obs) + 1) / (len(draws) + 1)
    lo = (np.sum(draws <= obs) + 1) / (len(draws) + 1)
    return float(min(1.0, 2 * min(hi, lo)))

# ---------- 4. per-target rows ----------
rows = []
for i, t in enumerate(TGT):
    if i == KI:
        continue
    draws = co_null[:, KI, i].astype(float)
    obs = int(co_obs[KI, i])
    mu = float(draws.mean())
    rows.append(dict(
        comparison=f"{GENE}_vs_{t}", target=t,
        backbone="RNA" if i >= nd else "DNA",
        arm="cross_backbone" if i >= nd else "within_backbone_reference",
        kras_hits=int(co_obs[KI, KI]), target_hits=int(co_obs[i, i]),
        observed=obs, null_mean=mu,
        null_ci95_lo=float(np.percentile(draws, 2.5)),
        null_ci95_hi=float(np.percentile(draws, 97.5)),
        oe=float(obs / mu) if mu > 0 else float("nan"),
        p_two_sided=two_sided(draws, obs)))

# ---------- 5. pooled rows ----------
kr_obs = H[:, KI] > 0
other_dna = [i for i in range(nd) if i != KI]
for c, (nm, obs) in enumerate([
        (f"{GENE}_vs_any_RNA_G4", int(np.sum(kr_obs & (H[:, nd:].sum(1) > 0)))),
        (f"{GENE}_vs_any_other_DNA_G4", int(np.sum(kr_obs & (H[:, other_dna].sum(1) > 0))))]):
    draws = pooled_null[:, c].astype(float)
    mu = float(draws.mean())
    rows.append(dict(
        comparison=nm, target="any_RNA_G4" if c == 0 else "any_other_DNA_G4",
        backbone="RNA" if c == 0 else "DNA",
        arm="cross_backbone_pooled" if c == 0 else "within_backbone_reference_pooled",
        kras_hits=int(co_obs[KI, KI]),
        target_hits=int(np.sum(H[:, nd:].sum(1) > 0)) if c == 0
        else int(np.sum(H[:, other_dna].sum(1) > 0)),
        observed=obs, null_mean=mu,
        null_ci95_lo=float(np.percentile(draws, 2.5)),
        null_ci95_hi=float(np.percentile(draws, 97.5)),
        oe=float(obs / mu) if mu > 0 else float("nan"),
        p_two_sided=two_sided(draws, obs)))

df = pd.DataFrame(rows)

# BH across the 13 per-target comparisons only; the pooled rows are not independent of them
per = df[~df["arm"].str.endswith("pooled")].copy()
order = np.argsort(per["p_two_sided"].to_numpy())
m = len(per)
q = np.empty(m)
prev = 1.0
for rank, idx in enumerate(order[::-1]):
    prev = min(prev, per["p_two_sided"].to_numpy()[idx] * m / (m - rank))
    q[idx] = prev
per["q_bh"] = q
df = df.merge(per[["comparison", "q_bh"]], on="comparison", how="left")
df.to_csv(os.path.join(OUT, f"phase5b_transfer_label{SUF}.csv"), index=False)

summary = dict(
    experiment="5b-1 cross-backbone transfer, label level",
    note=("ROBIN labels only. The external KRAS 5'UTR rG4s have no labels and are not in this "
          "table. Consistent-with evidence for prereg.md test 1, not the test itself."),
    excluded=EXCL, n_compounds=n_compounds, n_g4_binders=n_binders,
    targets_dna=dna, targets_rna=rna, kras_hits=int(co_obs[KI, KI]),
    null=dict(kind="curveball, both margins preserved", draws=NDRAW, burn=BURN, gap=GAP, seed=2),
    pooled={r["comparison"]: {kk: r[kk] for kk in
                              ("observed", "null_mean", "oe", "p_two_sided", "target_hits")}
            for r in rows if r["arm"].endswith("pooled")},
    cross_backbone_oe_median=float(df.loc[df["arm"] == "cross_backbone", "oe"].median()),
    within_backbone_oe_median=float(
        df.loc[df["arm"] == "within_backbone_reference", "oe"].median()),
    phase1_reference=dict(dual_backbone_oe=0.80, p=0.002, provenance="INHERITED from Phase 1"))
with open(os.path.join(OUT, f"phase5b_transfer_label_summary{SUF}.json"), "w") as f:
    json.dump(summary, f, indent=2)

print(df.to_string(index=False))
print(json.dumps(summary["pooled"], indent=2))
