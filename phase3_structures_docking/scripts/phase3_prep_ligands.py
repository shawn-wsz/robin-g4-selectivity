#!/usr/bin/env python3
"""Phase 3 -- ligand preparation for the score-validation experiment.

Usage:
    python3 -I phase3_prep_ligands.py <robin_repo_dir> <out_dir> <target> \
        [n_nonhits] [seed]

Builds one SDF of every ROBIN hit for <target> plus a random sample of non-hits,
both drawn from the 19,190-compound complete-case set that every earlier phase
used (the 14-target set; MYCN excluded -- it was screened on 5,756 compounds
only and alone caps the complete-case set).

Standing rules applied, in order:
  3. desalt before anything -- rdMolStandardize.LargestFragmentChooser
     (ROBIN has ~400 multi-component SMILES carrying a counterion)
  6. symmetric holdouts -- the known drugs in the library (imatinib, ibrutinib,
     lovastatin, nevirapine) are flagged, not silently kept
     Note on applicability domain (rule 5): it gates *predictions for compounds
     outside the library*. Every compound here is inside the library and was
     screened against this target, so the gate does not apply and is not invoked.

3D: ETKDG v3, one conformer, MMFF94s minimised. One conformer is handed over
because the docking program searches torsions itself; ring conformation is not
searched, and that is recorded as a limitation rather than hidden.
"""
import csv
import os
import sys

TARGETS_14 = ["KRAS", "MTOR", "MYB", "MYC_Pu22", "VEGF", "RB1", "BCL2", "CKIT",
              "NRAS", "TERRA", "EWSR1", "AKTIP", "Zika_NS5", "Zika3PrimeUTR"]
KNOWN_DRUGS = {"imatinib", "ibrutinib", "lovastatin", "nevirapine"}


def load_complete_case(robin_dir):
    """The 19,190-compound complete-case set, derived, never hard-coded."""
    path = os.path.join(robin_dir, "SMM_full_results", "SMM_Target_Hits.csv")
    rows = list(csv.DictReader(open(path, newline="")))
    cols = [t + "_hit" for t in TARGETS_14]
    missing = [c for c in cols if c not in rows[0]]
    if missing:
        raise SystemExit(f"hit columns absent from SMM_Target_Hits.csv: {missing}")
    out = []
    for r in rows:
        vals = [r[c].strip() for c in cols]
        if any(v == "" for v in vals):
            continue                      # blank means NOT TESTED (quirk 1)
        out.append(r)
    return out


def main(robin_dir, out_dir, target, n_nonhits=400, seed=0):
    import random
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem
    from rdkit.Chem.MolStandardize import rdMolStandardize
    RDLogger.DisableLog("rdApp.*")

    if target not in TARGETS_14:
        raise SystemExit(f"{target} is not in the 14-target complete-case set")
    rows = load_complete_case(robin_dir)
    print(f"complete-case compounds: {len(rows)}")
    col = target + "_hit"
    hits = [r for r in rows if r[col].strip() in ("1", "1.0")]
    nonhits = [r for r in rows if r[col].strip() in ("0", "0.0")]
    print(f"{target}: {len(hits)} hits, {len(nonhits)} non-hits")

    rng = random.Random(seed)
    sample = rng.sample(nonhits, min(n_nonhits, len(nonhits)))
    chosen = [(r, 1) for r in hits] + [(r, 0) for r in sample]

    chooser = rdMolStandardize.LargestFragmentChooser()
    os.makedirs(out_dir, exist_ok=True)
    sdf_path = os.path.join(out_dir, f"phase3_ligands_{target}.sdf")
    writer = Chem.SDWriter(sdf_path)
    meta, n_fail, n_desalted = [], 0, 0
    for i, (r, label) in enumerate(chosen):
        name = (r.get("Name") or f"cmpd{i}").strip()
        smi = (r.get("Smile") or "").strip()
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            n_fail += 1
            meta.append({"ligand_id": f"L{i:05d}", "name": name, "smiles": smi,
                         "label": label, "status": "smiles_parse_failed",
                         "n_heavy": "", "n_rotatable": "", "mw": ""})
            continue
        multi = "." in smi
        if multi:
            mol = chooser.choose(mol)
            n_desalted += 1
        try:
            molh = Chem.AddHs(mol)
            params = AllChem.ETKDGv3()
            params.randomSeed = 0xC0FFEE + i
            if AllChem.EmbedMolecule(molh, params) != 0:
                raise ValueError("embedding failed")
            AllChem.MMFFOptimizeMolecule(molh, mmffVariant="MMFF94s", maxIters=500)
        except Exception as exc:                            # noqa: BLE001
            n_fail += 1
            meta.append({"ligand_id": f"L{i:05d}", "name": name, "smiles": smi,
                         "label": label, "status": f"3d_failed:{type(exc).__name__}",
                         "n_heavy": mol.GetNumHeavyAtoms(), "n_rotatable": "",
                         "mw": ""})
            continue
        from rdkit.Chem import Descriptors, rdMolDescriptors
        lid = f"L{i:05d}"
        molh.SetProp("_Name", lid)
        molh.SetProp("robin_name", name)
        molh.SetProp("hit_label", str(label))
        writer.write(molh)
        meta.append({
            "ligand_id": lid, "name": name, "smiles": smi, "label": label,
            "status": "ok", "n_heavy": mol.GetNumHeavyAtoms(),
            "n_rotatable": rdMolDescriptors.CalcNumRotatableBonds(mol),
            "mw": round(Descriptors.MolWt(mol), 2),
            "desalted": int(multi),
            "known_drug": int(name.lower() in KNOWN_DRUGS),
        })
    writer.close()
    ok = [m for m in meta if m["status"] == "ok"]
    tab = os.path.join(out_dir, f"phase3_ligands_{target}.csv")
    keys = ["ligand_id", "name", "smiles", "label", "status", "n_heavy",
            "n_rotatable", "mw", "desalted", "known_drug"]
    with open(tab, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(meta)
    print(f"prepared {len(ok)} ligands ({sum(m['label'] for m in ok)} hits, "
          f"{sum(1 for m in ok if not m['label'])} non-hits); "
          f"{n_desalted} desalted, {n_fail} failed")
    print(f"base rate in this set: {sum(m['label'] for m in ok) / len(ok):.4f}")
    print(f"wrote {sdf_path}\nwrote {tab}")


if __name__ == "__main__":
    if len(sys.argv) < 4:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3],
         int(sys.argv[4]) if len(sys.argv) > 4 else 400,
         int(sys.argv[5]) if len(sys.argv) > 5 else 0)
