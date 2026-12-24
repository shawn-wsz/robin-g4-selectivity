#!/usr/bin/env python3
"""Plan v7 T1 - Library A: the ROBIN compounds excluded from the complete-case set.

Plan v7's second-choice library, and the only one in scope that carries ROBIN labels, so it
is the one where enrichment can be **measured** instead of projected. These rows are excluded
from the 19,190 complete-case set because at least one of the 14 powered targets has no call
for them - overwhelmingly MYCN, which was screened on 5,756 compounds alone - and not because
of anything about the compound. None of them is in the fitted cell.

A label is kept only where it is determinable. The spine's `F-RNA-vs-silent` rule is positive
for a compound binding at least one of the 6 RNA quadruplexes and negative for one binding no
quadruplex at all, so a row needs every one of the 15 quadruplex columns present before it can
be placed on either side; rows binding a DNA quadruplex but no RNA one are in neither class,
exactly as the spine has it.

    python3 -I t1_library_robin.py <robin_repo> <out_csv>
"""
import sys
import os
import json

import numpy as np
import pandas as pd

REPO, OUT_CSV = sys.argv[1], sys.argv[2]
SMM = os.path.join(REPO, "SMM_full_results")
os.makedirs(os.path.dirname(os.path.abspath(OUT_CSV)), exist_ok=True)

EXCLUDE = ["MYCN"]
RNA_G4 = ["AKTIP", "EWSR1", "NRAS", "TERRA", "Zika3PrimeUTR", "Zika_NS5"]

seq = pd.read_csv(os.path.join(SMM, "SMM_Sequence_Table_hit_rates.csv"))
g4 = seq[seq["Structure Type"] == "G-quadruplex"]
dna = sorted(t for t in g4.loc[g4["Biomolecule Type"] == "DNA", "Nucleic Acid Target"]
             if t not in EXCLUDE)
rna = sorted(t for t in g4.loc[g4["Biomolecule Type"] == "RNA", "Nucleic Acid Target"]
             if t not in EXCLUDE)
TGT14 = dna + rna                                   # the 14 powered targets
ALL_G4 = sorted(g4["Nucleic Acid Target"])          # all 15, MYCN included

hits = pd.read_csv(os.path.join(SMM, "SMM_Target_Hits.csv"))
c14 = [t + "_hit" for t in TGT14]
c15 = [t + "_hit" for t in ALL_G4]
crna = [t + "_hit" for t in RNA_G4]

complete = hits[c14].notna().all(axis=1)
ex = hits.loc[~complete].reset_index(drop=True)
print(f"ROBIN rows: {len(hits)}; complete-case on {len(TGT14)}: {int(complete.sum())}; "
      f"excluded (Library A): {len(ex)}")

have_rna = ex[crna].notna().all(axis=1).to_numpy()
have_all = ex[c15].notna().all(axis=1).to_numpy()
nb = ex[crna].fillna(0).to_numpy().sum(1)
n_any = ex[c15].fillna(0).to_numpy().sum(1)

y = (nb > 0).astype(int)
# determinable under the spine's silent rule: positive, or demonstrably binding no G4
has_label = have_rna & have_all & ((nb > 0) | (n_any == 0))

print(f"  with all 6 RNA-G4 calls      : {int(have_rna.sum())}")
print(f"  with all 15 G4 calls         : {int(have_all.sum())}")
print(f"  determinable label           : {int(has_label.sum())} "
      f"({int(y[has_label].sum())} positive, "
      f"base rate {y[has_label].mean() if has_label.sum() else float('nan'):.4f})")

# ---- the restricted label (prereg amendment A1, 2026-12-24) ----
# The missingness is structured rather than random: MYCN is absent for every excluded row,
# NRAS, MTOR and TERRA for 3,462 of them and Zika3PrimeUTR for the other 1,920. So no
# excluded compound has all six RNA-quadruplex calls and the silent rule is undeterminable
# for all 5,382. Three RNA quadruplexes are called for every one of them, and ten
# quadruplex targets in total, which is enough for a restricted task that is determinable
# on the excluded rows and on the complete-case rows alike.
miss_ex = ex[c15].isna().mean()
RNA_ALWAYS = [t for t in RNA_G4 if miss_ex[t + "_hit"] == 0.0]
G4_ALWAYS = [t for t in ALL_G4 if miss_ex[t + "_hit"] == 0.0]
cra, cga = [t + "_hit" for t in RNA_ALWAYS], [t + "_hit" for t in G4_ALWAYS]
nb_r = ex[cra].to_numpy().sum(1)
n_any_r = ex[cga].to_numpy().sum(1)
y_restricted = (nb_r > 0).astype(int)
has_restricted = (ex[cga].notna().all(axis=1).to_numpy() &
                  ((nb_r > 0) | (n_any_r == 0)))
print(f"\n  restricted task: positives bind >=1 of {RNA_ALWAYS}")
print(f"                   negatives bind none of {len(G4_ALWAYS)} targets {G4_ALWAYS}")
print(f"  determinable restricted label: {int(has_restricted.sum())} "
      f"({int(y_restricted[has_restricted].sum())} positive, base rate "
      f"{y_restricted[has_restricted].mean() if has_restricted.sum() else float('nan'):.4f})")

out = pd.DataFrame({
    "id": ex["Name"].astype(str),
    "name": ex["Name"].astype(str),
    "smiles": ex["Smile"].astype(str),
    "y": y,
    "has_label": has_label.astype(int),
    "y_restricted": y_restricted,
    "has_restricted": has_restricted.astype(int),
})
out.to_csv(OUT_CSV, index=False)
log = {"robin_rows": int(len(hits)), "complete_case": int(complete.sum()),
       "excluded_rows": int(len(ex)), "with_all_rna_g4_calls": int(have_rna.sum()),
       "with_all_15_g4_calls": int(have_all.sum()),
       "determinable_label": int(has_label.sum()),
       "determinable_positive": int(y[has_label].sum()),
       "determinable_base_rate": (float(y[has_label].mean()) if has_label.sum() else None),
       "missing_fraction_among_excluded":
           {k.replace("_hit", ""): round(float(v), 4) for k, v in miss_ex.items() if v > 0},
       "restricted_rna_targets": RNA_ALWAYS, "restricted_g4_targets": G4_ALWAYS,
       "determinable_restricted": int(has_restricted.sum()),
       "determinable_restricted_positive": int(y_restricted[has_restricted].sum()),
       "determinable_restricted_base_rate":
           (float(y_restricted[has_restricted].mean()) if has_restricted.sum() else None),
       "targets_14": TGT14, "targets_all_g4": ALL_G4}
with open(OUT_CSV.replace(".csv", "_log.json"), "w") as f:
    json.dump(log, f, indent=2)
print(json.dumps(log, indent=2))
