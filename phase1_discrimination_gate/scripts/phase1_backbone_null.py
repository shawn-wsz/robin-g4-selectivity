#!/usr/bin/env python3
"""Phase 1, part 3 — section 9 step 5: backbone versus fold.

Two questions:
 (a) Do compounds segregate by sugar backbone (DNA G4 vs RNA G4) more than a both-margins-
     preserving null allows? Tested by the curveball p-value on the DNA-only / RNA-only /
     both counts.
 (b) Does any pair-specific structure survive once the backbone is held fixed? Tested with a
     block-restricted curveball that preserves each compound's DNA-hit count AND RNA-hit count
     separately, plus every target margin. If within-block observed/expected collapses to 1
     under this null, the separation measured in part 2 is a backbone effect and not a
     fold-level one.

    OMP_NUM_THREADS=8 python3 -I phase1_backbone_null.py <robin_repo_dir> <out_dir>
"""
import sys, os, json, itertools
import numpy as np
import pandas as pd

REPO, OUT = sys.argv[1], sys.argv[2]
# optional: argv[3] = comma-separated targets to exclude, argv[4] = filename suffix
EXCL = [x for x in (sys.argv[3].split(",") if len(sys.argv) > 3 and sys.argv[3] else [])]
SUF = sys.argv[4] if len(sys.argv) > 4 else ""
SMM = os.path.join(REPO, "SMM_full_results")
RNG = np.random.default_rng(2)
NDRAW, BURN, GAP = 1000, 20000, 2000

seq = pd.read_csv(os.path.join(SMM, "SMM_Sequence_Table_hit_rates.csv"))
g4 = seq[seq["Structure Type"] == "G-quadruplex"]
dna = sorted(g4.loc[g4["Biomolecule Type"] == "DNA", "Nucleic Acid Target"])
rna = sorted(g4.loc[g4["Biomolecule Type"] == "RNA", "Nucleic Acid Target"])
dna = [t for t in dna if t not in EXCL]
rna = [t for t in rna if t not in EXCL]
TGT = dna + rna; k, nd = len(TGT), len(dna)

hits = pd.read_csv(os.path.join(SMM, "SMM_Target_Hits.csv"))
cols = [t + "_hit" for t in TGT]
H = hits[cols].dropna().to_numpy(dtype=np.int8)
deg = H.sum(1)
act = np.flatnonzero(deg > 0)
co_obs = H.T.astype(np.int64) @ H.astype(np.int64)

BLOCKS = [list(range(nd)), list(range(nd, k))]

def curveball(block_restricted):
    sets = [set(np.flatnonzero(H[r])) for r in act]
    na = len(sets)
    def trades(n):
        for _ in range(n):
            i, j = RNG.integers(na), RNG.integers(na)
            if i == j: continue
            blks = BLOCKS if block_restricted else [list(range(k))]
            for bl in blks:
                bs = set(bl)
                A, B = sets[i] & bs, sets[j] & bs
                shared = A & B
                free = list((A | B) - shared)
                if not free: continue
                need = len(A) - len(shared)
                RNG.shuffle(free)
                sets[i] = (sets[i] - bs) | shared | set(free[:need])
                sets[j] = (sets[j] - bs) | shared | set(free[need:])
    trades(BURN)
    out = np.zeros((NDRAW, k, k), dtype=np.int32)
    back = np.zeros((NDRAW, 3), dtype=np.int32)
    for d in range(NDRAW):
        trades(GAP)
        P = np.zeros((na, k), dtype=np.int8)
        for r, s in enumerate(sets): P[r, list(s)] = 1
        out[d] = P.T.astype(np.int64) @ P.astype(np.int64)
        a, b = P[:, :nd].sum(1), P[:, nd:].sum(1)
        back[d] = [np.sum((a > 0) & (b == 0)), np.sum((b > 0) & (a == 0)), np.sum((a > 0) & (b > 0))]
    return out, back

# (a) backbone segregation p-values under the plain curveball null
_, back = curveball(False)
obs_back = [int(np.sum((H[:, :nd].sum(1) > 0) & (H[:, nd:].sum(1) == 0))),
            int(np.sum((H[:, nd:].sum(1) > 0) & (H[:, :nd].sum(1) == 0))),
            int(np.sum((H[:, :nd].sum(1) > 0) & (H[:, nd:].sum(1) > 0)))]
names = ["only_dna", "only_rna", "both_backbones"]
res_a = {}
for c, nm in enumerate(names):
    s, obs = back[:, c], obs_back[c]
    hi = (np.sum(s >= obs) + 1) / (NDRAW + 1); lo = (np.sum(s <= obs) + 1) / (NDRAW + 1)
    res_a[nm] = dict(observed=obs, null_mean=float(s.mean()),
                     null_ci95=[float(np.percentile(s, 2.5)), float(np.percentile(s, 97.5))],
                     oe=float(obs / s.mean()), p=float(min(1.0, 2 * min(hi, lo))))

# (b) block-restricted null: residual fold-level structure
blk, _ = curveball(True)
pairs = [(i, j) for i, j in itertools.combinations(range(k), 2)
         if (i < nd) == (j < nd)]           # within-backbone pairs only
rows = []
for i, j in pairs:
    s, obs = blk[:, i, j], co_obs[i, j]
    hi = (np.sum(s >= obs) + 1) / (NDRAW + 1); lo = (np.sum(s <= obs) + 1) / (NDRAW + 1)
    rows.append(dict(a=TGT[i], b=TGT[j], type="DNA-DNA" if i < nd else "RNA-RNA",
                     n_both=int(obs), null_mean=float(s.mean()),
                     oe=float(obs / s.mean()) if s.mean() else np.nan,
                     p=float(min(1.0, 2 * min(hi, lo)))))
df = pd.DataFrame(rows)
m = len(df); o = np.argsort(df.p.values); q = np.empty(m); run = 1.0
for r in range(m - 1, -1, -1):
    run = min(run, df.p.values[o[r]] * m / (r + 1)); q[o[r]] = run
df["q_bh"] = q
df.to_csv(os.path.join(OUT, "phase1_blockrestricted_pairs" + SUF + ".csv"), index=False)

res = dict(backbone_segregation=res_a,
           within_backbone_block_restricted=dict(
               n_pairs=m, median_oe=float(df.oe.median()),
               oe_range=[float(df.oe.min()), float(df.oe.max())],
               n_p05=int((df.p < 0.05).sum()), n_q05=int((df.q_bh < 0.05).sum()),
               by_type={t: dict(n=int((df.type == t).sum()),
                                median_oe=float(df.loc[df.type == t, "oe"].median()),
                                n_q05=int(((df.type == t) & (df.q_bh < 0.05)).sum()))
                        for t in ["DNA-DNA", "RNA-RNA"]}))
with open(os.path.join(OUT, "phase1_backbone_summary" + SUF + ".json"), "w") as f:
    json.dump(res, f, indent=2)
print(json.dumps(res, indent=2))
