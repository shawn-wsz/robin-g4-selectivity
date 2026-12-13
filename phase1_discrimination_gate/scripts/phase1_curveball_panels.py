#!/usr/bin/env python3
"""Phase 1, part 2 — margin-preserving (curveball) null + the two deliverable panels.

The spec's null (shuffle each compound's hits across the targets it was screened on) preserves
compound hit counts but NOT target hit counts, so for a low-hit-rate target it over-predicts
overlap. This script adds the curveball null, which preserves BOTH margins, and is the null
that isolates pair-specific preference. Both nulls are reported.

    OMP_NUM_THREADS=8 python3 -I phase1_curveball_panels.py <robin_repo_dir> <out_dir>
"""
import sys, os, json, itertools
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

REPO, OUT = sys.argv[1], sys.argv[2]
# optional: argv[3] = comma-separated targets to exclude, argv[4] = filename suffix
EXCL = [x for x in (sys.argv[3].split(",") if len(sys.argv) > 3 and sys.argv[3] else [])]
SUF = sys.argv[4] if len(sys.argv) > 4 else ""
SMM = os.path.join(REPO, "SMM_full_results")
RNG = np.random.default_rng(1)
NDRAW, BURN, GAP = 1000, 20000, 2000

seq = pd.read_csv(os.path.join(SMM, "SMM_Sequence_Table_hit_rates.csv"))
g4 = seq[seq["Structure Type"] == "G-quadruplex"]
dna = sorted(g4.loc[g4["Biomolecule Type"] == "DNA", "Nucleic Acid Target"])
rna = sorted(g4.loc[g4["Biomolecule Type"] == "RNA", "Nucleic Acid Target"])
dna = [t for t in dna if t not in EXCL]
rna = [t for t in rna if t not in EXCL]
TGT = dna + rna
k, nd = len(TGT), len(dna)

hits = pd.read_csv(os.path.join(SMM, "SMM_Target_Hits.csv"))
cols = [t + "_hit" for t in TGT]
full = hits[["Name", "Smile"] + cols].dropna(subset=cols)
H = full[cols].to_numpy(dtype=np.int8)
deg = H.sum(1)
n_full = len(H)

# ---------- curveball on the positive rows only (degree-0 rows never trade) ----------
act = np.flatnonzero(deg > 0)
sets = [set(np.flatnonzero(H[r])) for r in act]
na = len(sets)

def trades(n):
    for _ in range(n):
        i, j = RNG.integers(na), RNG.integers(na)
        if i == j:
            continue
        A, B = sets[i], sets[j]
        shared = A & B
        free = list((A | B) - shared)
        if not free:
            continue
        need = len(A) - len(shared)
        RNG.shuffle(free)
        sets[i] = shared | set(free[:need])
        sets[j] = shared | set(free[need:])

def comat():
    P = np.zeros((na, k), dtype=np.int8)
    for r, s in enumerate(sets):
        P[r, list(s)] = 1
    return P.T.astype(np.int64) @ P.astype(np.int64), P

co_obs = H.T.astype(np.int64) @ H.astype(np.int64)
trades(BURN)
null_co = np.zeros((NDRAW, k, k), dtype=np.int32)
back = np.zeros((NDRAW, 3), dtype=np.int32)
for d in range(NDRAW):
    trades(GAP)
    c, P = comat()
    null_co[d] = c
    a, b = P[:, :nd].sum(1), P[:, nd:].sum(1)
    back[d] = [np.sum((a > 0) & (b == 0)), np.sum((b > 0) & (a == 0)), np.sum((a > 0) & (b > 0))]

pairs = list(itertools.combinations(range(k), 2))
rows = []
for i, j in pairs:
    obs = co_obs[i, j]
    s = null_co[:, i, j]
    p_hi = (np.sum(s >= obs) + 1) / (NDRAW + 1)
    p_lo = (np.sum(s <= obs) + 1) / (NDRAW + 1)
    rows.append(dict(
        a=TGT[i], b=TGT[j],
        type=("DNA-DNA" if i < nd and j < nd else "RNA-RNA" if i >= nd and j >= nd else "DNA-RNA"),
        n_both=int(obs), cb_null_mean=float(s.mean()),
        cb_null_lo=float(np.percentile(s, 2.5)), cb_null_hi=float(np.percentile(s, 97.5)),
        cb_oe=float(obs / s.mean()) if s.mean() > 0 else np.nan,
        p_cb=float(min(1.0, 2 * min(p_hi, p_lo))),
        n_a_not_b=int(np.sum((H[:, i] == 1) & (H[:, j] == 0))),
        n_b_not_a=int(np.sum((H[:, j] == 1) & (H[:, i] == 0))),
    ))
cb = pd.DataFrame(rows)
cb["n_discriminating"] = cb.n_a_not_b + cb.n_b_not_a
cb["min_direction"] = cb[["n_a_not_b", "n_b_not_a"]].min(axis=1)
m = len(cb); o = np.argsort(cb.p_cb.values); q = np.empty(m); run = 1.0
for r in range(m - 1, -1, -1):
    run = min(run, cb.p_cb.values[o[r]] * m / (r + 1)); q[o[r]] = run
cb["q_bh"] = q
cb.to_csv(os.path.join(OUT, "phase1_curveball_pairs" + SUF + ".csv"), index=False)

marg = H.mean(0)
OE_indep = np.full((k, k), np.nan)
for i in range(k):
    for j in range(k):
        if i != j:
            e = n_full * marg[i] * marg[j]
            OE_indep[i, j] = co_obs[i, j] / e if e > 0 else np.nan

summ = dict(
    null="curveball, both margins preserved, %d draws, burn-in %d, gap %d" % (NDRAW, BURN, GAP),
    median_cb_oe=float(cb.cb_oe.median()),
    cb_oe_range=[float(cb.cb_oe.min()), float(cb.cb_oe.max())],
    n_pairs_p05=int((cb.p_cb < 0.05).sum()), n_pairs_q05=int((cb.q_bh < 0.05).sum()),
    n_pairs_above_null=int((cb.n_both > cb.cb_null_mean).sum()),
    strata={t: dict(n=int((cb.type == t).sum()),
                    mean_cb_oe=float(cb.loc[cb.type == t, "cb_oe"].mean()),
                    median_cb_oe=float(cb.loc[cb.type == t, "cb_oe"].median()),
                    n_sig_q05=int(((cb.type == t) & (cb.q_bh < 0.05)).sum()))
            for t in ["DNA-DNA", "RNA-RNA", "DNA-RNA"]},
    backbone_observed=dict(
        only_dna=int(np.sum((H[:, :nd].sum(1) > 0) & (H[:, nd:].sum(1) == 0))),
        only_rna=int(np.sum((H[:, nd:].sum(1) > 0) & (H[:, :nd].sum(1) == 0))),
        both=int(np.sum((H[:, :nd].sum(1) > 0) & (H[:, nd:].sum(1) > 0)))),
    backbone_cb_null=dict(only_dna=[float(back[:, 0].mean()), float(np.percentile(back[:, 0], 2.5)), float(np.percentile(back[:, 0], 97.5))],
                          only_rna=[float(back[:, 1].mean()), float(np.percentile(back[:, 1], 2.5)), float(np.percentile(back[:, 1], 97.5))],
                          both=[float(back[:, 2].mean()), float(np.percentile(back[:, 2], 2.5)), float(np.percentile(back[:, 2], 97.5))]),
    sufficiency=dict(
        floor=50,
        n_pairs_xor_ge50=int((cb.n_discriminating >= 50).sum()),
        n_pairs_both_directions_ge25=int((cb.min_direction >= 25).sum()),
        median_min_direction=float(cb.min_direction.median()),
        min_min_direction=int(cb.min_direction.min()),
        pooled=int((deg > 0).sum())),
)
with open(os.path.join(OUT, "phase1_curveball_summary" + SUF + ".json"), "w") as f:
    json.dump(summ, f, indent=2)
print(json.dumps(summ, indent=2))

# ---------- PANEL 1: 15x15 observed/expected, DNA and RNA blocked ----------
M = np.full((k, k), np.nan)
for i, j in pairs:
    v = cb.loc[(cb.a == TGT[i]) & (cb.b == TGT[j]), "cb_oe"].values[0]
    M[i, j] = M[j, i] = v
L = np.log2(M)
fig, axes = plt.subplots(1, 2, figsize=(15.5, 6.6))
for ax, (Z, ttl, cbl) in zip(axes, [
        (np.log2(OE_indep), "A  vs marginal independence", "log$_2$ observed/expected"),
        (L, "B  vs curveball null (both margins preserved)", "log$_2$ observed/expected")]):
    vmax = np.nanmax(np.abs(Z[np.isfinite(Z)]))
    im = ax.imshow(Z, cmap="RdBu_r", norm=TwoSlopeNorm(vcenter=0, vmin=-vmax, vmax=vmax))
    ax.set_xticks(range(k)); ax.set_yticks(range(k))
    ax.set_xticklabels(TGT, rotation=90, fontsize=8); ax.set_yticklabels(TGT, fontsize=8)
    for p in ([nd - 0.5] if 0 < nd < k else []):
        ax.axhline(p, color="k", lw=1.6); ax.axvline(p, color="k", lw=1.6)
    ax.set_title(ttl, fontsize=10, loc="left")
    ax.text((nd - 1) / 2, -1.4, "DNA (%d)" % nd, ha="center", fontsize=8)
    ax.text(nd + (k - nd - 1) / 2, -1.4, "RNA (%d)" % (k - nd), ha="center", fontsize=8)
    fig.colorbar(im, ax=ax, fraction=0.046, label=cbl)
fig.suptitle("Pairwise hit-set overlap, %d G-quadruplex targets (%d DNA, %d RNA); n = %d compounds with calls on all %d%s"
             % (k, nd, k - nd, n_full, k, (" (excluding %s)" % ",".join(EXCL)) if EXCL else ""), fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "panel1_overlap_matrix" + SUF + ".png"), dpi=200)

# ---------- PANEL 2: quadruplexes hit per compound ----------
vc = pd.Series(deg[deg > 0]).value_counts().sort_index()
fig, ax = plt.subplots(figsize=(7.2, 4.4))
ax.bar(vc.index, vc.values, color="#3b6ea5", width=0.75)
for x, y in zip(vc.index, vc.values):
    ax.text(x, y + 2, str(y), ha="center", fontsize=7)
ax.set_xlabel("number of the %d G-quadruplexes hit" % k)
ax.set_ylabel("compounds")
ax.set_xticks(range(1, k + 1))
ax.set_title("Quadruplexes hit per compound (%d compounds with >=1 G4 hit, of %d screened on all %d)"
             % (int((deg > 0).sum()), n_full, k), fontsize=9, loc="left")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "panel2_hits_per_compound" + SUF + ".png"), dpi=200)
print("panels written")
