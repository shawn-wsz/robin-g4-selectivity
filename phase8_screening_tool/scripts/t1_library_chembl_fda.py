#!/usr/bin/env python3
"""Plan v7 T1 - Library B: the ChEMBL approved-drug subset, reached by a third-party join.

Plan v7 asks for ChEMBL's approved-drug subset. This environment's proxy serves
`www.ebi.ac.uk` and `ftp.ebi.ac.uk` only for requests another plugin declares, and PubChem
answers every request from this container with HTTP 503 PUGREST.ServerBusy - the same refusal
Phase 5b recorded on 2026-12-21 - so neither ChEMBL directly nor a name-resolution service is
reachable. What is reachable is a published CC BY 4.0 compilation on GitHub that joins the FDA
UNII substance registry to ChEMBL and carries `ChEMBL_ID` and `ChEMBL_max_phase` on every row:

    Osuna-Ramos JF, FDA-Approved Drug-Like Compound Library for Structure-Based Virtual
    Screening (v1.0.0), GitHub 2026, github.com/osram90/rsvf-fda-approved-library

Filtering that join to `ChEMBL_max_phase == 4` and taking `ChEMBL_SMILES` gives ChEMBL's own
approved structures with ChEMBL's own identifiers, so every row is checkable against ChEMBL by
accession even though the bulk file could not be downloaded here. The compilation is a
**third-party** source and its numbers are `[INHERITED]`, not `[VERIFIED]`: its own README
reports the master file as 16,777 rows where the published file holds 5,539, so its prose has
drifted from its files and nothing in it is taken on trust without a check.

Two checks run here and both are reported:
  * every structure must parse in RDKit, and the largest fragment is taken (standing rule 7);
  * the drugs this project has already resolved independently - berberine, mitoxantrone and
    CX-5461, from Phase 5b's committed table - must come back with the same parent InChIKey
    skeleton. A mismatch is printed and the row is dropped.

    python3 -I t1_library_chembl_fda.py <master_csv> <phase5b_table> <out_csv>
"""
import sys
import os
import json

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.inchi import MolToInchiKey
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")
MASTER, P5B, OUT_CSV = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(os.path.dirname(os.path.abspath(OUT_CSV)), exist_ok=True)
_chooser = rdMolStandardize.LargestFragmentChooser()

CROSSCHECK = ["berberine", "mitoxantrone", "CX-5461"]


def parent_key(smiles):
    """Largest-fragment parent, its InChIKey skeleton block and its formula."""
    m = Chem.MolFromSmiles(str(smiles))
    if m is None:
        return None, None, None
    try:
        p = _chooser.choose(m)
    except Exception:
        return None, None, None
    try:
        k = MolToInchiKey(p)
    except Exception:
        k = None
    return (Chem.MolToSmiles(p), (k.split("-")[0] if k else None),
            rdMolDescriptors.CalcMolFormula(p))


def main():
    df = pd.read_csv(MASTER, low_memory=False)
    print(f"master join rows: {len(df)}")
    print(f"  README claims 16,777 for this file; the published file holds {len(df)}")

    ph = pd.to_numeric(df["ChEMBL_max_phase"], errors="coerce")
    print("\nChEMBL_max_phase distribution:")
    print(ph.value_counts(dropna=False).sort_index().to_string())

    keep = (ph == 4) & df["ChEMBL_SMILES"].notna() & \
           (df["ChEMBL_molecule_type"].astype(str) == "Small molecule")
    sub = df.loc[keep].copy()
    print(f"\napproved (max_phase 4) small molecules with a ChEMBL structure: {len(sub)}")

    rows, unparsed = [], 0
    seen = {}
    for _, r in sub.iterrows():
        smi, skel, formula = parent_key(r["ChEMBL_SMILES"])
        if smi is None:
            unparsed += 1
            continue
        nm = str(r.get("ChEMBL_Display_Name") or r.get("Display Name") or "").strip()
        if not nm or nm.lower() == "nan":
            nm = str(r.get("Display Name", "")).strip()
        key = skel or smi
        if key in seen:                      # one structure, several registry entries
            continue
        seen[key] = True
        rows.append({"id": str(r["ChEMBL_ID"]), "name": nm, "smiles": smi,
                     "chembl_id": str(r["ChEMBL_ID"]), "unii": str(r["UNII"]),
                     "inchikey_skeleton": skel, "formula": formula,
                     "withdrawn": r.get("ChEMBL_withdrawn_flag"),
                     "oral": r.get("ChEMBL_oral")})
    print(f"  unparsed structures dropped : {unparsed}")
    print(f"  duplicate structures dropped: {len(sub) - unparsed - len(rows)}")
    print(f"  library rows                : {len(rows)}")

    # ---- cross-check against structures this project resolved independently ----
    p5 = pd.read_csv(P5B)
    checks = []
    by_name = {r["name"].strip().lower(): r for r in rows}
    for lig in CROSSCHECK:
        src = p5[p5["ligand"].str.lower() == lig.lower()]
        if src.empty:
            checks.append({"ligand": lig, "status": "not in the Phase 5b table"})
            continue
        _, skel_ref, f_ref = parent_key(src.iloc[0]["smiles"])
        hit = by_name.get(lig.lower())
        if hit is None:
            checks.append({"ligand": lig, "status": "not in Library B",
                           "phase5b_skeleton": skel_ref})
            continue
        agree = (hit["inchikey_skeleton"] == skel_ref)
        checks.append({"ligand": lig, "status": ("agrees" if agree else "DISAGREES"),
                       "library_skeleton": hit["inchikey_skeleton"],
                       "phase5b_skeleton": skel_ref,
                       "library_formula": hit["formula"], "phase5b_formula": f_ref,
                       "chembl_id": hit["chembl_id"]})
        if not agree:
            rows = [x for x in rows if x is not hit]
    for c in checks:
        print(f"  cross-check {c['ligand']:14s} {c['status']}")

    pd.DataFrame(rows).to_csv(OUT_CSV, index=False)
    log = {"source": "osram90/rsvf-fda-approved-library v1.0.0 (CC BY 4.0), "
                     "data/unii_chembl_limpio_master.csv",
           "provenance_tag": "INHERITED",
           "master_rows": int(len(df)), "readme_claims_master_rows": 16777,
           "approved_small_molecules": int(len(sub)), "unparsed_dropped": unparsed,
           "library_rows": len(rows), "cross_checks": checks,
           "max_phase_counts": {str(k): int(v) for k, v in
                                ph.value_counts(dropna=False).sort_index().items()}}
    with open(OUT_CSV.replace(".csv", "_log.json"), "w") as f:
        json.dump(log, f, indent=2, default=str)
    print("\n" + json.dumps(log, indent=2, default=str))


if __name__ == "__main__":
    main()
