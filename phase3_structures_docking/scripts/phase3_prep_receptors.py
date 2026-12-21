#!/usr/bin/env python3
"""Phase 3 -- receptor preparation.

Usage:
    python3 -I phase3_prep_receptors.py <struct_cache_dir> <out_dir>

Applies prereg.md section 2 exactly: keep the nucleic acid and any channel
cation, drop waters, cryoprotectants and buffer additives, drop the
co-crystallised ligand (written out separately so it can be redocked), take
model 1 where an NMR ensemble is deposited, and protonate at pH 7.4 -- which is
the pH ROBIN states for its own screening buffer.

Writes, per retained structure:
    receptors/<PDB>.pdb        cleaned receptor, cation kept, hydrogens added
    cognate/<PDB>_<COMP>.sdf   each co-crystallised ligand, for redocking
    tables/phase3_receptors.csv
"""
import csv
import os
import sys

# Targets and structures come from Phase 4x audit A2.  Only E1-or-better targets
# appear, and only where a structure exists to dock into: an E1 target whose
# evidence is solution biophysics alone has nothing to dock, so it is absent here
# rather than docked into a prediction of the thing being tested.
RECEPTORS = [
    # (target, grade, pdb_id, note)
    ("CKIT", "E3", "4WO2", "native X-ray, K+ modelled, exact construct"),
    ("CKIT", "E3", "4WO3", "native X-ray, K+ modelled, exact construct"),
    ("CKIT", "E3", "2O3M", "solution NMR, exact construct, model 1"),
    ("TERRA", "E2", "2M18", "solution NMR, exact 10-mer, model 1"),
    ("TERRA", "E2", "3MIJ", "X-ray, close variant, K+ modelled, ligand R14 bound"),
    ("TERRA", "E2", "3IBK", "X-ray, close variant, cation modelled"),
    ("NRAS", "E2", "7SXP", "X-ray 2.90 A, G8U variant, K+ modelled, ligand CAD bound"),
    ("VEGF", "E2", "2M27", "solution NMR, 2-substitution variant, model 1"),
    ("VEGF", "E2", "6LNZ", "solution NMR, ligand EL9 bound"),
    ("VEGF", "E2", "6JWD", "RET quadruplex, 2-substitution variant, berberine (BER) bound"),
    ("VEGF", "E2", "6JWE", "RET quadruplex, 2-substitution variant, colchicine (LOC) bound"),
    ("VEGF", "E2", "8GP7", "trioxacarcin A COVALENTLY bound; not redockable"),
    ("KRAS", "E2", "6T2G", "solution NMR, same-gene partial overlap, K+ modelled"),
    ("KRAS", "E2", "7X8M", "solution NMR, same gene, berberine (BER) bound 2:1"),
    ("KRAS", "E2", "7X8N", "solution NMR, same gene, wild-type bulge-containing"),
    ("KRAS", "E2", "7X8O", "solution NMR, same gene, coptisine (KPT) bound 2:1"),
    ("BCL2", "E2", "6ZX6", "solution NMR, deposited 25-mer inside ROBIN's 30-mer"),
    ("MYC_Pu22", "E2", "6YY4", "close variant by sequence; NOT a MYC construct"),
    ("MYB", "E2", "1MYQ", "(GGA)4 repeat quadruplex; NOT a MYB construct"),
    # Decoy receptor, prereg.md section 4 control 2. RRE2B is one of ROBIN's 21
    # non-quadruplex RNA targets, so these compounds were screened against it
    # too; 1CSL is that site's RNA alone, without the Rev peptide of 1ETF.
    ("RRE2B_decoy", "decoy", "1CSL", "RRE high-affinity site, a NON-quadruplex "
     "ROBIN RNA target: the control for whether the score is a ligand property"),
]

NUCLEOTIDES = {"DA", "DC", "DG", "DT", "DU", "DI", "A", "C", "G", "U", "I",
               "BRU", "5BU", "BGM", "8OG", "6OG", "2MG", "7MG", "1MG", "G7M",
               "OMG", "OMC", "OMU", "5MC", "PSU", "THM", "T", "DOC"}
CHANNEL_CATIONS = {"K", "NA", "TL", "NH4", "SR", "RB", "CS", "BA"}
# Solvent, cryoprotectant and buffer: removed, per prereg.md section 2.
DISCARD = {
    "HOH", "DOD", "WAT", "GOL", "EDO", "PEG", "PG4", "PGE", "MPD", "SO4", "PO4",
    "CL", "BR", "IOD", "ACT", "ACY", "DMS", "TRS", "EPE", "MES", "CAC", "NO3",
    "FMT", "IPA", "MOH", "SPM", "SPD", "PUT", "1PE", "P6G", "2PE", "CA", "MG",
    "ZN", "CD", "CO", "NI", "MN", "CAD", "AST", "TAR", "CIT", "MLI",
}

# Cognate ligands that exist but cannot serve as a redocking test, with the reason.
# Declared here rather than discovered in the results.
NOT_REDOCKABLE = {
    "EL9": "platinum(II) N-heterocyclic carbene complex; Vina-family scoring "
           "functions have no parameters for Pt",
    "JOC": "trioxacarcin A, COVALENTLY bound to the nucleic acid; redocking a "
           "covalent adduct as a non-covalent pose is not a geometry test",
}


def split_entry(path):
    """Return (nucleic+cation lines, {comp_id: [ligand lines]}) for model 1."""
    keep, ligands = [], {}
    in_model = 0
    with open(path, errors="replace") as fh:
        for line in fh:
            rec = line[:6]
            if rec == "MODEL ":
                in_model += 1
                if in_model > 1:
                    break
                continue
            if rec == "ENDMDL":
                break
            if rec not in ("ATOM  ", "HETATM"):
                continue
            resn = line[17:20].strip()
            if resn in NUCLEOTIDES or resn in CHANNEL_CATIONS:
                keep.append(line)
            elif resn in DISCARD:
                continue
            else:
                ligands.setdefault(resn, []).append(line)
    return keep, ligands


def main(cache, out_dir):
    rec_dir = os.path.join(out_dir, "receptors")
    lig_dir = os.path.join(out_dir, "cognate")
    tab_dir = os.path.join(out_dir, "tables")
    for d in (rec_dir, lig_dir, tab_dir):
        os.makedirs(d, exist_ok=True)
    from openbabel import pybel
    pybel.ob.obErrorLog.SetOutputLevel(0)

    rows = []
    for target, grade, pid, note in RECEPTORS:
        src = os.path.join(cache, f"{pid}.pdb")
        if not os.path.exists(src):
            print(f"  {pid}: no .pdb in cache, skipped")
            continue
        keep, ligands = split_entry(src)
        n_cat = sum(1 for l in keep if l[17:20].strip() in CHANNEL_CATIONS)
        if not keep:
            print(f"  {pid}: no nucleic acid atoms found, skipped")
            continue
        # Two files per receptor, and the reason matters.
        #   <PID>_heavy.pdb  the deposited lines unchanged: residue and atom
        #                    names as the depositor wrote them. Open Babel's PDB
        #                    writer renames residues (7SXP's became UNL) and uses
        #                    the old O5* convention, which silently breaks any
        #                    analysis that looks up G/N1/N2/O6/N7 or O5'. Region
        #                    assignment reads THIS file.
        #   <PID>.pdb        protonated at pH 7.4 for docking. Adding hydrogens
        #                    does not move heavy atoms, so the two share a frame
        #                    and poses docked against one can be measured on the
        #                    other.
        heavy_path = os.path.join(rec_dir, f"{pid}_heavy.pdb")
        with open(heavy_path, "w") as fh:
            fh.writelines(keep)
            fh.write("END\n")
        clean = os.path.join(rec_dir, f"{pid}.pdb")
        if os.path.exists(clean):
            mol = next(pybel.readfile("pdb", clean))
        else:
            mol = next(pybel.readfile("pdb", heavy_path))
            mol.OBMol.AddHydrogens(False, True, 7.4)
            mol.write("pdb", clean, overwrite=True)
        n_heavy = sum(1 for a in mol.atoms if a.atomicnum > 1)

        cognates = []
        for comp, lines in ligands.items():
            if len(lines) < 6:        # ions and fragments are not drug-like
                continue
            tmp = os.path.join(lig_dir, f"{pid}_{comp}_raw.pdb")
            with open(tmp, "w") as fh:
                fh.writelines(lines)
                fh.write("END\n")
            try:
                lm = next(pybel.readfile("pdb", tmp))
                lm.OBMol.AddHydrogens(False, True, 7.4)
                lm.write("sdf", os.path.join(lig_dir, f"{pid}_{comp}.sdf"),
                         overwrite=True)
                nh = len([a for a in lm.atoms if a.atomicnum > 1])
                tag = "" if comp not in NOT_REDOCKABLE else "(not redockable)"
                cognates.append(f"{comp}:{nh}{tag}")
            except Exception as exc:                       # noqa: BLE001
                print(f"  {pid} ligand {comp}: {type(exc).__name__}: {exc}")
            finally:
                if os.path.exists(tmp):
                    os.remove(tmp)
        rows.append({
            "target": target, "a2_grade": grade, "pdb_id": pid,
            "receptor_path": os.path.relpath(clean, out_dir),
            "heavy_path": os.path.relpath(heavy_path, out_dir),
            "n_heavy_atoms": n_heavy, "n_cation_atoms": n_cat,
            "cognate_ligands": "|".join(cognates), "note": note,
        })
        print(f"  {pid:5s} {target:9s} {grade}  heavy={n_heavy:4d} cations={n_cat} "
              f"cognate=[{'|'.join(cognates) or '-'}]")

    with open(os.path.join(tab_dir, "phase3_receptors.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\n{len(rows)} receptors prepared; "
          f"{sum(1 for r in rows if r['cognate_ligands'])} carry a cognate ligand")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2])
