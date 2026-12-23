#!/usr/bin/env python3
"""Phase 3 -- redocking validation.

Usage:
    python3 -I phase3_redock.py <phase3_dir> <smina_binary>

prereg.md section 3: for every retained target whose deposited entry contains a
drug-like co-crystallised ligand, strip the ligand, redock it, and report
symmetry-aware heavy-atom RMSD of the best-scoring pose, accepting under 2.0 A.

Pre-stated expectation, from prereg.md section 3: fewer than half below 2.0 A,
and the predicted failure mode is a slide or rotation ACROSS the correct face
rather than a pose at the wrong site. Both halves are measured: RMSD, and
whether the failing pose still contacts the same tetrad.

Ligands excluded, with the reason, rather than quietly dropped:
  7SXP CAD   cacodylate, a crystallisation buffer, not a ligand
  6LNZ EL9   platinum(II) NHC complex; Vina-family functions have no Pt
  8GP7 JOC   trioxacarcin A, covalently bound
A ligand deposited in two copies (the 2:1 complexes) is split and each copy is
redocked; RMSD is reported against the nearer deposited copy.
"""
import csv
import os
import subprocess
import sys

EXCLUDE = {
    ("7SXP", "CAD"): "cacodylate: a crystallisation buffer, not a ligand",
    ("6LNZ", "EL9"): "platinum(II) N-heterocyclic carbene complex: no Pt parameters",
    ("8GP7", "JOC"): "trioxacarcin A: covalently bound to the nucleic acid",
    # 3MIJ's deposited coordinates are one 12-nt strand of a bimolecular
    # quadruplex: the site R14 occupies is not in that file, so an RMSD against
    # it would measure the missing half, not the scoring function.  The same
    # entry's biological assembly, 3MIJ_asm1, carries both strands and both
    # copies of R14, and is the receptor the test uses instead.
    ("3MIJ", "R14"): "deposited file is half a bimolecular assembly; "
                     "redocked into 3MIJ_asm1 instead",
}
SEEDS = (1, 2, 3)
SCORINGS = ("vinardo", "vina")


def split_copies(mol):
    """Split a multi-copy cognate ligand into its separate molecules."""
    from rdkit import Chem
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
    return list(frags)


def strip_h(mol):
    """Heavy atoms only.

    MolFromMolFile(..., sanitize=False, removeHs=True) does NOT remove
    hydrogens -- RDKit needs a sanitised molecule for that -- so a cognate read
    that way still carries them, and an RMSD computed on it would be a
    hydrogen-weighted RMSD.  prereg.md section 3 asks for heavy-atom RMSD, so
    the hydrogens come off here, explicitly.
    """
    from rdkit import Chem
    try:
        return Chem.RemoveAllHs(mol, sanitize=False)
    except Exception:                                          # noqa: BLE001
        em = Chem.RWMol(mol)
        for idx in sorted((a.GetIdx() for a in mol.GetAtoms()
                           if a.GetAtomicNum() == 1), reverse=True):
            em.RemoveAtom(idx)
        return em.GetMol()


def main(phase3_dir, smina):
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdMolAlign
    RDLogger.DisableLog("rdApp.*")

    cog_dir = os.path.join(phase3_dir, "cognate")
    rec_dir = os.path.join(phase3_dir, "receptors")
    out_dir = os.path.join(phase3_dir, "docking", "redock")
    tab = os.path.join(phase3_dir, "tables")
    os.makedirs(out_dir, exist_ok=True)
    os.makedirs(tab, exist_ok=True)
    results_csv = os.path.join(tab, "phase3_redock_rmsd.csv")

    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "reg", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "phase3_regions.py"))
    reg = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(reg)

    done = set()
    if os.path.exists(results_csv):
        for r in csv.DictReader(open(results_csv, newline="")):
            done.add((r["pdb_id"], r["comp_id"], r["copy"], r["scoring"], r["seed"]))
    fields = ["pdb_id", "comp_id", "copy", "scoring", "seed", "n_heavy",
              "n_rotatable", "matched_copy", "n_copies_deposited",
              "best_score", "rmsd_best_pose", "rmsd_best_of_9",
              "under_2A", "deposited_top_region", "redocked_top_region",
              "same_region", "note"]
    fh = open(results_csv, "a", newline="")
    w = csv.DictWriter(fh, fieldnames=fields)
    if not done:
        w.writeheader()

    rows_printed = []
    for fn in sorted(os.listdir(cog_dir)):
        if not fn.endswith(".sdf"):
            continue
        # The component id is the last underscore-separated field: receptor ids
        # may themselves contain an underscore (3MIJ_asm1), so split from the
        # right, not the left.
        pid, comp = fn[:-4].rsplit("_", 1)
        if (pid, comp) in EXCLUDE:
            print(f"  {pid} {comp}: EXCLUDED -- {EXCLUDE[(pid, comp)]}")
            continue
        receptor = os.path.join(rec_dir, f"{pid}.pdb")
        heavy_rec = os.path.join(rec_dir, f"{pid}_heavy.pdb")
        if not os.path.exists(receptor):
            continue
        ref_all = Chem.MolFromMolFile(os.path.join(cog_dir, fn), sanitize=False,
                                      removeHs=True)
        if ref_all is None:
            print(f"  {pid} {comp}: cognate SDF would not parse, skipped")
            continue
        copies = [strip_h(c) for c in split_copies(ref_all)]
        from rdkit.Chem import rdMolDescriptors
        for ci, ref in enumerate(copies):
            if ref.GetNumAtoms() < 8:
                continue
            ref_path = os.path.join(out_dir, f"{pid}_{comp}_c{ci}_ref.sdf")
            wri = Chem.SDWriter(ref_path)
            ref.SetProp("_Name", f"{pid}_{comp}_c{ci}")
            wri.write(ref)
            wri.close()
            try:
                nrot = rdMolDescriptors.CalcNumRotatableBonds(ref)
            except Exception:                                  # noqa: BLE001
                nrot = ""
            for scoring in SCORINGS:
                for seed in SEEDS:
                    key = (pid, comp, str(ci), scoring, str(seed))
                    if key in done:
                        continue
                    out_sdf = os.path.join(
                        out_dir, f"{pid}_{comp}_c{ci}_{scoring}_s{seed}.sdf")
                    cmd = [smina, "-r", receptor, "-l", ref_path,
                           "--autobox_ligand", receptor, "--autobox_add", "8",
                           "--scoring", scoring, "--seed", str(seed),
                           "--exhaustiveness", "8", "--num_modes", "9",
                           "--cpu", "1", "-o", out_sdf, "--quiet"]
                    try:
                        subprocess.run(cmd, check=True, capture_output=True,
                                       timeout=1800)
                    except Exception as exc:                   # noqa: BLE001
                        print(f"  {pid} {comp} c{ci} {scoring} s{seed}: "
                              f"{type(exc).__name__}")
                        continue
                    poses = [m for m in Chem.SDMolSupplier(out_sdf, sanitize=False,
                                                           removeHs=True) if m]
                    if not poses:
                        continue
                    # RMSD against the NEAREST deposited copy, not against this
                    # copy alone.  Where a complex holds two symmetry-related
                    # copies of the ligand in two symmetry-related sites (3MIJ's
                    # acridine, the 2:1 berberine and coptisine complexes),
                    # docking cannot know which of the two it is being asked
                    # for, and scoring it against one copy only would charge it
                    # ~11 A for choosing the equivalent site at the other end of
                    # the quadruplex.  Which copy matched is recorded.
                    rmsds, matched = [], []
                    for p in poses:
                        ph = strip_h(p)
                        per_copy = []
                        for cj, other in enumerate(copies):
                            try:
                                per_copy.append((rdMolAlign.CalcRMS(ph, other), cj))
                            except Exception:                  # noqa: BLE001
                                continue
                        if per_copy:
                            v, cj = min(per_copy)
                            rmsds.append(v)
                            matched.append(cj)
                        else:
                            rmsds.append(float("nan"))
                            matched.append(-1)
                    best_pose_rmsd = rmsds[0]
                    best_any = min(x for x in rmsds if x == x) if any(
                        x == x for x in rmsds) else float("nan")
                    score = poses[0].GetProp("minimizedAffinity") \
                        if poses[0].HasProp("minimizedAffinity") else ""
                    # does the failing pose still sit on the same region?
                    dep_reg = redock_reg = same = ""
                    if os.path.exists(heavy_rec):
                        try:
                            tmp_ref = os.path.join(out_dir, "_tmp_ref.csv")
                            tmp_rd = os.path.join(out_dir, "_tmp_rd.csv")
                            top1 = os.path.join(out_dir, "_tmp_top1.sdf")
                            wq = Chem.SDWriter(top1)
                            poses[0].SetProp("_Name", "pose1")
                            wq.write(poses[0])
                            wq.close()
                            reg.cmd_classify(heavy_rec, ref_path, tmp_ref)
                            reg.cmd_classify(heavy_rec, top1, tmp_rd)
                            dep_reg = next(csv.DictReader(open(tmp_ref)))["top_region"]
                            redock_reg = next(csv.DictReader(open(tmp_rd)))["top_region"]
                            same = int(dep_reg == redock_reg)
                        except Exception:                      # noqa: BLE001
                            pass
                    row = {
                        "pdb_id": pid, "comp_id": comp, "copy": ci,
                        "scoring": scoring, "seed": seed,
                        "n_heavy": ref.GetNumHeavyAtoms(), "n_rotatable": nrot,
                        "matched_copy": matched[0] if matched else "",
                        "n_copies_deposited": len(copies),
                        "best_score": score,
                        "rmsd_best_pose": round(best_pose_rmsd, 3)
                        if best_pose_rmsd == best_pose_rmsd else "",
                        "rmsd_best_of_9": round(best_any, 3)
                        if best_any == best_any else "",
                        "under_2A": int(best_pose_rmsd < 2.0)
                        if best_pose_rmsd == best_pose_rmsd else "",
                        "deposited_top_region": dep_reg,
                        "redocked_top_region": redock_reg, "same_region": same,
                        "note": "",
                    }
                    w.writerow(row)
                    fh.flush()
                    rows_printed.append(row)
                    print(f"  {pid} {comp} copy{ci} {scoring:8s} seed{seed}  "
                          f"RMSD(top)={row['rmsd_best_pose']:>6} "
                          f"best-of-9={row['rmsd_best_of_9']:>6} "
                          f"score={score:>7} region {dep_reg}->{redock_reg}",
                          flush=True)
    fh.close()
    if rows_printed:
        ok = [r for r in rows_printed if r["under_2A"] == 1]
        print(f"\n{len(ok)}/{len(rows_printed)} redocked top poses under 2.0 A")
    print(f"wrote {results_csv}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2])
