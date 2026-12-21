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
    # 3MIJ's own deposited file holds ONE 12-nt strand of a bimolecular
    # quadruplex: the tetrad finder reports zero tetrads in it, and the R14
    # molecules sit at an interface that file does not contain. It is kept for
    # the record and NOT redocked; 3MIJ_asm1 is the same entry's first
    # biological assembly (both strands, 4 K+, 2 copies of R14), which is the
    # file the redocking test uses.
    ("TERRA", "E2", "3MIJ", "X-ray, close variant, K+ modelled, ligand R14 "
     "bound; deposited file is HALF the bimolecular assembly, not redocked"),
    ("TERRA", "E2", "3MIJ_asm1", "X-ray biological assembly 1 of 3MIJ: both "
     "strands of the bimolecular quadruplex, K+ modelled, 2x ligand R14"),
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


def assembly_lines(path):
    """PDB-format ATOM/HETATM lines from an mmCIF biological-assembly file.

    Written rather than delegated to Open Babel because the names matter: the
    region analysis looks up G/N1/N2/O6/N7 by name, and Open Babel's PDB writer
    renames residues.  Symmetry copies carry chain names like 'A-2', which have
    no single-character PDB equivalent, so chains are relettered in order of
    first appearance and the mapping is printed.
    """
    lines = open(path, errors="replace").read().splitlines()
    i = next(k for k, l in enumerate(lines) if l.strip().startswith("_atom_site."))
    cols = []
    while lines[i].strip().startswith("_atom_site."):
        cols.append(lines[i].strip().split(".", 1)[1])
        i += 1
    ci = {c: k for k, c in enumerate(cols)}
    chain_map, out = {}, []
    letters = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"
    while i < len(lines) and not lines[i].startswith("#"):
        row = lines[i].split()
        i += 1
        if len(row) != len(cols):
            continue
        asym = row[ci["auth_asym_id"]]
        if asym not in chain_map:
            chain_map[asym] = letters[len(chain_map)]
        name = row[ci["auth_atom_id"]].strip('"')
        resn = row[ci["label_comp_id"]]
        out.append(
            "%-6s%5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s\n"
            % (row[ci["group_PDB"]], len(out) + 1,
               (" " + name) if len(name) < 4 else name,
               resn[:3], chain_map[asym], int(row[ci["auth_seq_id"]]),
               float(row[ci["Cartn_x"]]), float(row[ci["Cartn_y"]]),
               float(row[ci["Cartn_z"]]), 1.0, 0.0,
               row[ci["type_symbol"]]))
    print(f"    assembly chains: "
          + ", ".join(f"{k}->{v}" for k, v in chain_map.items()))
    return out


def split_entry(src):
    """Return (nucleic+cation lines, {comp_id: [ligand lines]}) for model 1.

    `src` is a path to a PDB file, or an already-read list of PDB-format lines
    (what assembly_lines returns).
    """
    keep, ligands = [], {}
    in_model = 0
    handle = open(src, errors="replace") if isinstance(src, str) else iter(src)
    try:
        for line in handle:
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
    finally:
        if isinstance(src, str):
            handle.close()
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
        if pid.endswith("_asm1"):
            src = os.path.join(cache, f"{pid[:-5]}-assembly1.cif")
            if not os.path.exists(src):
                print(f"  {pid}: no assembly cif in cache, skipped")
                continue
            print(f"  {pid}: reading biological assembly 1")
            src = assembly_lines(src)
        else:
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
