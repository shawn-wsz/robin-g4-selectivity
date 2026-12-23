#!/usr/bin/env python3
"""Where the 0.4 applicability floor comes from, and what published rules give instead.

Written 2026-12-23 because the floor had been used in eight documents without ever being
derived, which is the kind of unsourced constant a reviewer is entitled to challenge. It
answers two questions with numbers rather than assertion: how strict 0.4 actually is on this
library, and what the standard applicability-domain constructions would set it to here.

The applicability domain literature does not prescribe a universal Tanimoto cutoff. It
prescribes deriving one from the training set's own distribution, which is what this script
does, in the two families that are actually used:

  APD (Tropsha-style)  threshold distance = mean + Z * sd of the training set's
                       nearest-neighbour distances, so the Tanimoto floor is 1 - that.
  percentile           the floor is the p-th percentile of the training set's own
                       nearest-neighbour similarity.

Both are computed from `phase5b_library_nn_tanimoto.csv`, the committed leave-one-out
nearest-neighbour sample that `phase5b_ligand_domain.py` wrote (2,000 compounds, seed 0, ECFP4
radius 2 / 2048 bits, over the full 24,572-compound screened library). Nothing is refitted and
no network is needed.

The point of the output is the sensitivity, not the selection of a winner: a conclusion that
survives every rule in the table does not depend on the threshold at all.

    python3 -I phase5b_ad_threshold.py <tables_dir> <out_dir>
"""
import sys, os, json
import numpy as np
import pandas as pd

IN, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
CURRENT = 0.4                       # the project's standing floor, the thing being audited

nn = pd.read_csv(os.path.join(IN, "phase5b_library_nn_tanimoto.csv"))["nn_tanimoto"].to_numpy()
lig = pd.read_csv(os.path.join(IN, "phase5b_ligand_domain.csv"))
lig = lig[lig["status"] == "resolved"].copy()
d = 1.0 - nn                        # nearest-neighbour DISTANCE, what the APD family uses

rules = [("APD, mean + 0.5 sd", 1.0 - (d.mean() + 0.5 * d.std(ddof=1))),
         ("APD, mean + 1.0 sd", 1.0 - (d.mean() + 1.0 * d.std(ddof=1))),
         ("APD, mean + 1.5 sd", 1.0 - (d.mean() + 1.5 * d.std(ddof=1))),
         ("APD, mean + 2.0 sd", 1.0 - (d.mean() + 2.0 * d.std(ddof=1))),
         ("1st percentile", float(np.percentile(nn, 1))),
         ("5th percentile", float(np.percentile(nn, 5))),
         ("10th percentile", float(np.percentile(nn, 10))),
         ("the project's standing floor", CURRENT)]

rows = []
for name, t in rules:
    inn = sorted(lig.loc[lig["max_tanimoto"] >= t, "ligand"])
    rows.append(dict(rule=name, tanimoto_floor=round(float(t), 3),
                     pct_of_library_excluded=round(float((nn < t).mean() * 100), 1),
                     n_published_ligands_in_domain=len(inn),
                     published_ligands_in_domain="|".join(inn)))
df = pd.DataFrame(rows).sort_values("tanimoto_floor", ascending=False)
df.to_csv(os.path.join(OUT, "phase5b_ad_threshold_rules.csv"), index=False)

floors = [t for _, t in rules if _ != "the project's standing floor"]
summary = dict(
    question="how strict is the project's 0.4 applicability floor, on this library's own scale",
    source="phase5b_library_nn_tanimoto.csv, 2000 leave-one-out NN similarities, seed 0",
    library_nn_similarity=dict(
        n=int(nn.size), median=round(float(np.median(nn)), 3),
        p05=round(float(np.percentile(nn, 5)), 3),
        p10=round(float(np.percentile(nn, 10)), 3)),
    library_nn_distance=dict(mean=round(float(d.mean()), 4),
                             sd=round(float(d.std(ddof=1)), 4)),
    current_floor=CURRENT,
    current_floor_percentile=round(float((nn < CURRENT).mean() * 100), 1),
    published_rule_floor_range=[round(min(floors), 3), round(max(floors), 3)],
    current_floor_inside_published_range=bool(min(floors) <= CURRENT <= max(floors)),
    n_in_domain_across_all_rules=sorted({r["n_published_ligands_in_domain"] for r in rows}),
    always_in_domain=sorted(set.intersection(*[
        set(r["published_ligands_in_domain"].split("|")) for r in rows])))
with open(os.path.join(OUT, "phase5b_ad_threshold_summary.json"), "w") as f:
    json.dump(summary, f, indent=2)

print(df.to_string(index=False))
print(json.dumps(summary, indent=2))
