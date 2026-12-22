"""Score generated quadruplex models against the three gates of prereg_f_structure_generation.md.

Written 2026-12-23, before any model existed, so that the scoring cannot be
tuned to the models.  Nothing here reads a gate result to decide a threshold:
every threshold is a constant at the top of this file, copied from the prereg.

    # Gate 1 + Gate 2, on generated models of PDB entries in the reference set
    python3 -I f3_score_gates.py topology <models_dir> <reference_csv> <ref_pdb_dir> <out_dir>

    # Gate 3, on docking cells
    python3 -I f3_score_gates.py docking <phase3_dir> <out_dir>

<models_dir> holds one file per reference, named <PDBID>.pdb or <PDBID>.cif,
built from that entry's sequence alone and blind to its coordinates.

Gate 1  topology match,   >= 0.70 overall AND >= 0.50 on non-parallel references
Gate 2  core heavy-atom RMSD over tetrad G residues, median <= 2.5 A and >= 60 %
        of references <= 2.5 A
Gate 3  |AUROC(generated) - AUROC(experimental)| <= the experimental cell's own
        bootstrap CI width, on >= 2 of the 3 qualifying cells
"""
import csv
import math
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "phase3_structures_docking", "scripts"))

ELT = "/home/yangmoshi/robin/.venv/bin/eltetrado"

# --- thresholds, from prereg_f_structure_generation.md section 3.  Constants. ---
G1_OVERALL = 0.70
G1_NONPARALLEL = 0.50
G2_RMSD_A = 2.5
G2_FRACTION_UNDER = 0.60
G3_MIN_CELLS_PASSING = 2
# Gate 3's qualifying cells: assignable targets that already have a deposited
# receptor in the benchmark.  Fixed in the prereg; not discovered from results.
G3_CELLS = {"MYC_Pu22": "myc_pu22_6yy4_rdock_blind_s1",
            "NRAS": "nras_7sxp_rdock_blind_s1",
            "VEGF": "vegf_2m27_rdock_blind_s1"}
# Tokens a generated-receptor cell's job id must carry to be matched to the
# experimental cell above.  A generated cell is named <target>_gen_<builder>_...
GEN_TOKEN = "_gen_"

TETRAD_RE = re.compile(r"^\s{4,}(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+c[WHS]{2}", re.M)
RESID_RE = re.compile(r"^(?:(\w+)\.)?([A-Za-z]*?)(-?\d+)$")


# ---------------------------------------------------------------- ElTetrado
def eltetrado(path):
    """-> (topology_class, [tetrad as 4 residue tokens], raw text)."""
    try:
        r = subprocess.run([ELT, "-i", path, "-m", "1"], timeout=600,
                           stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        txt = r.stdout.decode("utf-8", "replace")
    except Exception as e:
        return ("eltetrado failed: %s" % type(e).__name__, [], "")
    dirs = re.findall(r"direction=(\w+)", txt)
    if not dirs:
        cls = "no quadruplex found"
    elif all(d == "parallel" for d in dirs):
        cls = "parallel"
    elif all(d == "antiparallel" for d in dirs):
        cls = "antiparallel"
    else:
        cls = "hybrid"
    return (cls, [list(m) for m in TETRAD_RE.findall(txt)], txt)


# ------------------------------------------------------------------ geometry
def read_atoms(path):
    """-> {(chain, resseq): {atom_name: (x, y, z)}} for heavy atoms only."""
    out = {}
    for line in open(path, errors="replace"):
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        name = line[12:16].strip()
        if name.startswith("H") or (len(name) > 1 and name[0].isdigit()
                                    and name[1] == "H"):
            continue
        elem = line[76:78].strip()
        if elem == "H":
            continue
        key = (line[21].strip(), line[22:26].strip())
        out.setdefault(key, {})[name] = (float(line[30:38]), float(line[38:46]),
                                         float(line[46:54]))
    return out


def resid_key(token):
    m = RESID_RE.match(token)
    if not m:
        return None
    return (m.group(1) or "", m.group(3))


def kabsch_rmsd(P, Q):
    """RMSD after optimal superposition.  P, Q are equal-length lists of xyz."""
    n = len(P)
    if n < 3:
        return float("nan")
    cp = [sum(p[i] for p in P) / n for i in range(3)]
    cq = [sum(q[i] for q in Q) / n for i in range(3)]
    P = [[p[i] - cp[i] for i in range(3)] for p in P]
    Q = [[q[i] - cq[i] for i in range(3)] for q in Q]
    # H = P^T Q, then SVD by Jacobi eigen of H^T H (3x3; no numpy dependency
    # beyond what the venv already has -- use numpy when present, it is).
    import numpy as np
    H = np.array(P).T @ np.array(Q)
    U, S, Vt = np.linalg.svd(H)
    d = 1.0 if np.linalg.det(Vt.T @ U.T) > 0 else -1.0
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    diff = (R @ np.array(P).T).T - np.array(Q)
    return float(np.sqrt((diff ** 2).sum() / n))


def core_rmsd(model_path, ref_path, model_tetrads, ref_tetrads):
    """Heavy-atom RMSD over tetrad G residues, loops excluded.

    Correspondence is tetrad i <-> tetrad i, position j <-> position j, over the
    4 cyclic rotations and both ring directions, minimum taken.  The best-case
    alignment is the right convention for a geometry gate: a trivially relabelled
    identical structure must score 0, not fail."""
    nt = min(len(model_tetrads), len(ref_tetrads))
    if nt == 0:
        return (float("nan"), 0, "no tetrads")
    ma, ra = read_atoms(model_path), read_atoms(ref_path)
    best = (float("nan"), 0, "no common atoms")
    for rot in range(4):
        for direction in (1, -1):
            P, Q = [], []
            for i in range(nt):
                mt = model_tetrads[i]
                rt = ref_tetrads[i][::direction]
                rt = rt[rot:] + rt[:rot]
                for j in range(4):
                    mk, rk = resid_key(mt[j]), resid_key(rt[j])
                    if mk is None or rk is None:
                        continue
                    mres = ma.get(mk) or ma.get(("", mk[1]))
                    rres = ra.get(rk) or ra.get(("", rk[1]))
                    if not mres or not rres:
                        continue
                    for nm in sorted(set(mres) & set(rres)):
                        P.append(mres[nm])
                        Q.append(rres[nm])
            if len(P) >= 3:
                v = kabsch_rmsd(P, Q)
                if math.isnan(best[0]) or v < best[0]:
                    best = (v, len(P), "rot=%d dir=%d" % (rot, direction))
    return best


# -------------------------------------------------------------- Gates 1 and 2
def score_topology(models_dir, reference_csv, ref_pdb_dir, out_dir):
    refs = {r["pdb_id"]: r for r in csv.DictReader(open(reference_csv))
            if r["topology_class"] in ("parallel", "hybrid", "antiparallel")}
    rows = []
    for pid in sorted(refs):
        mp = None
        for ext in (".pdb", ".cif"):
            cand = os.path.join(models_dir, pid + ext)
            if os.path.exists(cand):
                mp = cand
                break
        if mp is None:
            continue
        exp_cls = refs[pid]["topology_class"]
        got_cls, mt, _ = eltetrado(mp)
        rp = os.path.join(ref_pdb_dir, pid + ".pdb")
        rmsd, natoms, how = (float("nan"), 0, "reference missing")
        rt = []
        if os.path.exists(rp):
            _, rt, _ = eltetrado(rp)
            rmsd, natoms, how = core_rmsd(mp, rp, mt, rt)
        rows.append({"pdb_id": pid, "expected_topology": exp_cls,
                     "model_topology": got_cls,
                     "topology_match": "yes" if got_cls == exp_cls else "no",
                     "is_non_parallel": "yes" if exp_cls != "parallel" else "no",
                     "model_tetrads": len(mt), "reference_tetrads": len(rt),
                     "core_rmsd_A": "" if math.isnan(rmsd) else round(rmsd, 3),
                     "n_core_atoms": natoms, "alignment": how,
                     "model_file": os.path.basename(mp)})
    os.makedirs(out_dir, exist_ok=True)
    if rows:
        with open(os.path.join(out_dir, "f3_gate12_cells.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    # The baseline a generator that has learned nothing would score.  Printed
    # whatever the result, so a pass cannot be claimed without beating it.
    base_overall = sum(1 for r in refs.values()
                       if r["topology_class"] == "parallel") / float(len(refs))
    n = len(rows)
    nmatch = sum(1 for r in rows if r["topology_match"] == "yes")
    npar = [r for r in rows if r["is_non_parallel"] == "yes"]
    npar_match = sum(1 for r in npar if r["topology_match"] == "yes")
    rmsds = [r["core_rmsd_A"] for r in rows if r["core_rmsd_A"] != ""]
    rmsds.sort()
    med = (rmsds[len(rmsds) // 2] if len(rmsds) % 2
           else 0.5 * (rmsds[len(rmsds) // 2 - 1] + rmsds[len(rmsds) // 2])) if rmsds else float("nan")
    frac_under = (sum(1 for v in rmsds if v <= G2_RMSD_A) / float(len(rmsds))
                  if rmsds else float("nan"))

    g1 = (n and nmatch / float(n) >= G1_OVERALL
          and len(npar) and npar_match / float(len(npar)) >= G1_NONPARALLEL)
    g2 = bool(rmsds) and med <= G2_RMSD_A and frac_under >= G2_FRACTION_UNDER
    verdict = [
        {"gate": "1 topology, overall", "value": round(nmatch / n, 4) if n else "",
         "threshold": G1_OVERALL, "n": n,
         "verdict": "PASS" if n and nmatch / float(n) >= G1_OVERALL else "FAIL"},
        {"gate": "1 topology, non-parallel only",
         "value": round(npar_match / len(npar), 4) if npar else "",
         "threshold": G1_NONPARALLEL, "n": len(npar),
         "verdict": "PASS" if npar and npar_match / float(len(npar)) >= G1_NONPARALLEL else "FAIL"},
        {"gate": "1 baseline: parallel-everything, overall",
         "value": round(base_overall, 4), "threshold": "", "n": len(refs),
         "verdict": "reference point, not a gate"},
        {"gate": "1 baseline: parallel-everything, non-parallel", "value": 0.0,
         "threshold": "", "n": len(npar), "verdict": "reference point, not a gate"},
        {"gate": "2 core RMSD, median A", "value": "" if math.isnan(med) else round(med, 3),
         "threshold": G2_RMSD_A, "n": len(rmsds),
         "verdict": "PASS" if rmsds and med <= G2_RMSD_A else "FAIL"},
        {"gate": "2 core RMSD, fraction <= threshold",
         "value": "" if math.isnan(frac_under) else round(frac_under, 4),
         "threshold": G2_FRACTION_UNDER, "n": len(rmsds),
         "verdict": "PASS" if rmsds and frac_under >= G2_FRACTION_UNDER else "FAIL"},
        {"gate": "GATE 1 OVERALL", "value": "", "threshold": "", "n": n,
         "verdict": "PASS" if g1 else "FAIL"},
        {"gate": "GATE 2 OVERALL", "value": "", "threshold": "", "n": len(rmsds),
         "verdict": "PASS" if g2 else "FAIL"},
    ]
    with open(os.path.join(out_dir, "f3_gate12_verdict.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["gate", "value", "threshold", "n", "verdict"])
        w.writeheader()
        w.writerows(verdict)
    for v in verdict:
        print("  %-44s value=%-8s thr=%-6s n=%-4s %s"
              % (v["gate"], v["value"], v["threshold"], v["n"], v["verdict"]))
    if not rows:
        print("  no generated models found in %s -- nothing to score" % models_dir)


# --------------------------------------------------------------------- Gate 3
def score_docking(phase3_dir, out_dir):
    from phase3_analyse import auroc, boot_ci
    from phase3_rerun_analyse import read_rdock
    rdock = read_rdock(phase3_dir)
    rows = []
    for tgt, expcell in sorted(G3_CELLS.items()):
        gens = [j for j, c in rdock.items()
                if c["target"] == tgt and GEN_TOKEN in j]
        if expcell not in rdock:
            rows.append({"target": tgt, "experimental_cell": expcell,
                         "generated_cell": "", "n_shared": 0, "auroc_experimental": "",
                         "auroc_generated": "", "abs_difference": "",
                         "experimental_ci_width": "", "verdict": "experimental cell missing"})
            continue
        if not gens:
            rows.append({"target": tgt, "experimental_cell": expcell,
                         "generated_cell": "", "n_shared": 0, "auroc_experimental": "",
                         "auroc_generated": "", "abs_difference": "",
                         "experimental_ci_width": "", "verdict": "no generated cell yet"})
            continue
        er = rdock[expcell]["rows"]
        for gj in sorted(gens):
            gr = rdock[gj]["rows"]
            shared = sorted(set(er) & set(gr))
            if len(shared) < 10:
                continue
            y = [er[i][1] for i in shared]
            ae = auroc(y, [-er[i][0] for i in shared])
            ag = auroc(y, [-gr[i][0] for i in shared])
            lo, hi = boot_ci(y, [-er[i][0] for i in shared])
            width = hi - lo
            rows.append({"target": tgt, "experimental_cell": expcell,
                         "generated_cell": gj, "n_shared": len(shared),
                         "auroc_experimental": round(ae, 4),
                         "auroc_generated": round(ag, 4),
                         "abs_difference": round(abs(ae - ag), 4),
                         "experimental_ci_width": round(width, 4),
                         "verdict": "within" if abs(ae - ag) <= width else "outside"})
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "f3_gate3_cells.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    npass = sum(1 for r in rows if r["verdict"] == "within")
    print("  Gate 3: %d of %d comparisons within the experimental CI width; "
          "threshold is %d of %d cells -> %s"
          % (npass, len(rows), G3_MIN_CELLS_PASSING, len(G3_CELLS),
             "PASS" if npass >= G3_MIN_CELLS_PASSING else "FAIL"))
    for r in rows:
        print("    %-10s %-30s %s" % (r["target"], r["generated_cell"] or "-", r["verdict"]))


if __name__ == "__main__":
    if sys.argv[1] == "topology":
        score_topology(*sys.argv[2:6])
    elif sys.argv[1] == "docking":
        score_docking(*sys.argv[2:4])
    else:
        raise SystemExit(__doc__)
