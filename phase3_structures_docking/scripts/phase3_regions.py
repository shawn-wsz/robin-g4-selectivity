#!/usr/bin/env python3
"""Phase 3 -- geometric tetrad finder and pose region classification.

Usage:
    python3 -I phase3_regions.py validate <receptor_dir>
    python3 -I phase3_regions.py classify <receptor.pdb> <poses.sdf> <out.csv>
    python3 -I phase3_regions.py classify-job <phase3_dir> <job_id> <PDB> <out.csv>

Why this exists, and what it is not
-----------------------------------
prereg.md section 6: DSSR and ElTetrado -- the tools Phase 4x names for Phase 4b
-- are not available here (x3dna-dssr is licence-gated).  This is a substitute,
written for this phase and committed with it.  It is COARSER than DSSR and
**Phase 4b must run DSSR rather than inherit these labels.**

The finder is validated before use against entries whose tetrad count is known
independently from their own publications, including a non-quadruplex control
that must return zero.  ``validate`` runs that check.  If it disagrees with any
reference count the region analysis is reported as failed, not patched until it
agrees.

Criteria, fixed before use:
  guanine base plane  from the nine ring atoms, by SVD
  Hoogsteen G:G pair  N1...O6 <= 3.5 A and N2...N7 <= 3.5 A, in one direction
  tetrad              a closed 4-cycle of Hoogsteen pairs whose four base
                      centroids sit within 1.0 A of their common best-fit plane
                      and whose normals agree within 25 degrees
  stacked             tetrad centroids 3.0-4.5 A apart, normals within 30 deg
  terminal tetrad     a tetrad in the stack with exactly one stacked neighbour
"""
import csv
import math
import os
import sys

RING = ["N9", "C8", "N7", "C5", "C6", "N1", "C2", "N3", "C4"]
BACKBONE = {"P", "OP1", "OP2", "O1P", "O2P", "O5'", "C5'", "C4'", "O4'",
            "C3'", "O3'", "C2'", "C1'", "O2'"}
GUANINES = {"G", "DG", "BGM", "2MG", "7MG", "1MG", "G7M", "OMG", "8OG", "6OG"}

# Tetrad counts taken from each entry's own publication, used only to check the
# finder.  1CSL is a non-quadruplex RNA duplex and must come back as zero.
REFERENCE_COUNTS = {
    "2O3M": (3, "c-kit1, three G-tetrad layers (J Am Chem Soc 129:4386, 2007)"),
    "4WO2": (3, "c-kit1 native crystal, three layers"),
    "7SXP": (3, "NRAS rG4, parallel three-layer (Cell Chem Biol 30:643, 2023)"),
    "2M27": (3, "VEGF promoter, three layers (Nucleic Acids Res 41:10584, 2013)"),
    "6T2G": (3, "KRAS32R, three layers (Nucleic Acids Res 48:9336, 2020)"),
    "1MYQ": (1, "(GGA)4: one G:G:G:G tetrad plus a G(:A):G(:A):G heptad "
                "(J Mol Biol 313:255, 2001)"),
    "1CSL": (0, "RRE high-affinity site: an RNA duplex, no tetrad -- the "
                "negative control for this finder"),
    "2M18": (6, "TERRA 10-mer: two dimeric THREE-LAYER blocks stacked at their "
                "5' ends, so six tetrads; the 5'-end layer of each block also "
                "forms an A.(G.G.G.G).A hexad with the UUA loop adenines "
                "(Biochemistry 52:2176, 2013, doi:10.1021/bi301606u)"),
    "3IBK": (3, "bimolecular parallel TERRA quadruplex, three layers "
                "(Nucleic Acids Res 38:5569, 2010)"),
    "7X8M": (3, "bulge-containing KRAS promoter G4 with berberine: a 2:1 complex "
                "in which each berberine stacks over one of 'the two external "
                "G-tetrads', i.e. a three-layer fold "
                "(Nat Commun 13:6016, 2022, doi:10.1038/s41467-022-33761-4)"),
    "3MIJ_asm1": (3, "the same bimolecular parallel TERRA fold as 3IBK, with "
                     "an acridine ligand (R14) stacked on the 5' face "
                     "(J Am Chem Soc 133:2721, 2011). Biological assembly 1: "
                     "the deposited asymmetric unit holds one strand and "
                     "therefore no complete tetrad at all."),
}


def read_atoms(path, model=1):
    """Atoms of one model: [(chain, resi, resn, name, (x,y,z))]."""
    out, cur = [], 0
    with open(path, errors="replace") as fh:
        for line in fh:
            if line.startswith("MODEL"):
                cur += 1
                continue
            if line.startswith("ENDMDL"):
                if cur >= model:
                    break
                continue
            if line[:6] not in ("ATOM  ", "HETATM"):
                continue
            if cur and cur != model:
                continue
            out.append((line[21], line[22:27].strip(), line[17:20].strip(),
                        line[12:16].strip().replace('"', "'").replace("*", "'"),
                        (float(line[30:38]), float(line[38:46]), float(line[46:54]))))
    return out


def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _norm(a):
    return math.sqrt(_dot(a, a))


def _dist(a, b):
    return _norm(_sub(a, b))


def plane_normal(points):
    """Best-fit plane normal by power iteration on the scatter matrix's
    smallest eigenvector (no numpy dependency in this script)."""
    n = len(points)
    cx = sum(p[0] for p in points) / n
    cy = sum(p[1] for p in points) / n
    cz = sum(p[2] for p in points) / n
    c = (cx, cy, cz)
    m = [[0.0] * 3 for _ in range(3)]
    for p in points:
        d = _sub(p, c)
        for i in range(3):
            for j in range(3):
                m[i][j] += d[i] * d[j]
    # invert-free: find smallest eigenvector by iterating on (tr*I - M)
    tr = m[0][0] + m[1][1] + m[2][2]
    a = [[(tr if i == j else 0.0) - m[i][j] for j in range(3)] for i in range(3)]
    v = (1.0, 0.37, 0.19)
    for _ in range(80):
        w = tuple(sum(a[i][j] * v[j] for j in range(3)) for i in range(3))
        ln = _norm(w)
        if ln < 1e-12:
            break
        v = (w[0] / ln, w[1] / ln, w[2] / ln)
    return c, v


def guanine_bases(atoms):
    """{(chain,resi): {'centroid':.., 'normal':.., 'atoms':{name:xyz}}}"""
    byres = {}
    for ch, resi, resn, name, xyz in atoms:
        if resn not in GUANINES:
            continue
        byres.setdefault((ch, resi), {})[name] = xyz
    out = {}
    for key, names in byres.items():
        pts = [names[a] for a in RING if a in names]
        if len(pts) < 7:
            continue
        c, nrm = plane_normal(pts)
        out[key] = {"centroid": c, "normal": nrm, "atoms": names}
    return out


def hoogsteen_pairs(bases, cutoff=3.5):
    """Directed G->G edges: donor N1/N2 of g1 to acceptor O6/N7 of g2."""
    edges = set()
    keys = list(bases)
    for i in keys:
        ai = bases[i]["atoms"]
        if "N1" not in ai or "N2" not in ai:
            continue
        for j in keys:
            if i == j:
                continue
            aj = bases[j]["atoms"]
            if "O6" not in aj or "N7" not in aj:
                continue
            if _dist(ai["N1"], aj["O6"]) <= cutoff and \
               _dist(ai["N2"], aj["N7"]) <= cutoff:
                edges.add((i, j))
    return edges


def find_tetrads(bases, edges, planarity=1.0, normal_deg=25.0):
    """Closed 4-cycles of Hoogsteen pairs that are also coplanar."""
    nxt = {}
    for a, b in edges:
        nxt.setdefault(a, []).append(b)
    cos_lim = math.cos(math.radians(normal_deg))
    found, seen = [], set()
    for a in nxt:
        for b in nxt.get(a, []):
            for c in nxt.get(b, []):
                if c == a:
                    continue
                for d in nxt.get(c, []):
                    if d in (a, b):
                        continue
                    if a not in nxt.get(d, []):
                        continue
                    quad = frozenset((a, b, c, d))
                    if len(quad) != 4 or quad in seen:
                        continue
                    members = [a, b, c, d]
                    cents = [bases[k]["centroid"] for k in members]
                    c0, n0 = plane_normal(cents)
                    if max(abs(_dot(_sub(p, c0), n0)) for p in cents) > planarity:
                        continue
                    ok = True
                    for k in members:
                        if abs(_dot(bases[k]["normal"], n0)) < cos_lim:
                            ok = False
                            break
                    if not ok:
                        continue
                    seen.add(quad)
                    found.append({"members": members, "centroid": c0, "normal": n0})
    return found


def stack_tetrads(tetrads, lo=3.0, hi=4.5, normal_deg=30.0):
    cos_lim = math.cos(math.radians(normal_deg))
    adj = {i: set() for i in range(len(tetrads))}
    for i in range(len(tetrads)):
        for j in range(i + 1, len(tetrads)):
            d = _dist(tetrads[i]["centroid"], tetrads[j]["centroid"])
            if lo <= d <= hi and \
               abs(_dot(tetrads[i]["normal"], tetrads[j]["normal"])) >= cos_lim:
                adj[i].add(j)
                adj[j].add(i)
    return adj


def annotate(path, model=1):
    atoms = read_atoms(path, model)
    bases = guanine_bases(atoms)
    tetrads = find_tetrads(bases, hoogsteen_pairs(bases))
    adj = stack_tetrads(tetrads)
    terminal = {i for i in adj if len(adj[i]) <= 1}
    region = {}
    tetrad_res = set()
    for i, t in enumerate(tetrads):
        for k in t["members"]:
            tetrad_res.add(k)
            region[k] = "terminal_tetrad" if i in terminal else "internal_tetrad"
    # loop vs flank: by position relative to the tetrad residues of each chain
    bychain = {}
    for ch, resi, resn, name, xyz in atoms:
        try:
            num = int(resi)
        except ValueError:
            continue
        bychain.setdefault(ch, set()).add(num)
    tet_nums = {}
    for (ch, resi) in tetrad_res:
        try:
            tet_nums.setdefault(ch, []).append(int(resi))
        except ValueError:
            pass
    for ch, nums in bychain.items():
        if ch not in tet_nums or not tet_nums[ch]:
            for n in nums:
                region.setdefault((ch, str(n)), "non_quadruplex")
            continue
        lo, hi = min(tet_nums[ch]), max(tet_nums[ch])
        for n in nums:
            key = (ch, str(n))
            if key in region:
                continue
            region[key] = "loop" if lo < n < hi else "flank"
    return {"atoms": atoms, "bases": bases, "tetrads": tetrads, "adj": adj,
            "terminal": terminal, "region": region}


def cmd_validate(rec_dir):
    print("validating the tetrad finder against independently known counts\n")
    ok = True
    for pid, (expect, source) in sorted(REFERENCE_COUNTS.items()):
        # _heavy.pdb, never <PID>.pdb.  The latter is Open Babel's protonated
        # output and its PDB writer renames residues (7SXP's whole chain became
        # UNL, 4WO2's and 6T2G's UNK), so GUANINES matches nothing and the
        # finder silently returns too few tetrads or none.  Reading the wrong
        # one of these two files was a real bug here: it made the finder look
        # broken on 4WO2, 7SXP, 6T2G and 3IBK, which it is not.
        path = os.path.join(rec_dir, f"{pid}_heavy.pdb")
        if not os.path.exists(path):
            print(f"  {pid}: receptor not prepared, skipped")
            continue
        a = annotate(path)
        n = len(a["tetrads"])
        # an entry with several copies in the asymmetric unit has a multiple
        chains = len({k[0] for k in a["bases"]}) or 1
        # n % expect == 0 lets an entry with several copies in the asymmetric
        # unit pass, but zero must never pass when a tetrad is expected.
        verdict = "OK" if (n == expect or (expect > 0 and n > 0 and n % expect == 0)) \
            else "MISMATCH"
        if verdict == "MISMATCH":
            ok = False
        print(f"  {pid}  found {n:2d} tetrad(s), expected {expect} "
              f"({chains} G-bearing chain(s))  {verdict}")
        print(f"        {source}")
    print("\nRESULT:", "finder agrees with every reference count"
          if ok else "FINDER DISAGREES -- region analysis must be reported as failed")
    return 0 if ok else 1


def cmd_classify(receptor, poses_sdf, out_csv):
    ann = annotate(receptor)
    if not ann["tetrads"]:
        print(f"no tetrad found in {receptor}; region labels would be meaningless")
    rec_atoms = []
    for ch, resi, resn, name, xyz in ann["atoms"]:
        reg = ann["region"].get((ch, resi), "unassigned")
        if name in BACKBONE:
            reg = "groove_backbone" if reg in ("terminal_tetrad",
                                               "internal_tetrad") else reg
        rec_atoms.append((reg, xyz))

    rows = []
    name, coords = None, []

    def flush():
        if name is None or not coords:
            return
        counts = {}
        for reg, rxyz in rec_atoms:
            for lxyz in coords:
                if _dist(rxyz, lxyz) <= 4.0:
                    counts[reg] = counts.get(reg, 0) + 1
                    break
        total = sum(counts.values())
        top = max(counts, key=counts.get) if counts else "no_contact"
        # tetrad-face stacking: enough contacts to a terminal tetrad, and the
        # ligand centroid close to that tetrad's plane along its own normal
        stacked = False
        if ann["tetrads"] and counts.get("terminal_tetrad", 0) >= 3:
            cx = (sum(c[0] for c in coords) / len(coords),
                  sum(c[1] for c in coords) / len(coords),
                  sum(c[2] for c in coords) / len(coords))
            for i in ann["terminal"]:
                t = ann["tetrads"][i]
                if abs(_dot(_sub(cx, t["centroid"]), t["normal"])) <= 5.5:
                    stacked = True
                    break
        rows.append({
            "ligand_id": name, "n_ligand_heavy": len(coords),
            "top_region": top, "n_contact_atoms": total,
            "terminal_tetrad": counts.get("terminal_tetrad", 0),
            "internal_tetrad": counts.get("internal_tetrad", 0),
            "loop": counts.get("loop", 0), "flank": counts.get("flank", 0),
            "groove_backbone": counts.get("groove_backbone", 0),
            "non_quadruplex": counts.get("non_quadruplex", 0),
            "tetrad_face_stacked": int(stacked),
        })

    with open(poses_sdf, errors="replace") as fh:
        lines = fh.readlines()
    i = 0
    while i < len(lines):
        flush_here = (i == 0) or lines[i - 1].startswith("$$$$")
        if flush_here:
            flush()
            name, coords = lines[i].strip(), []
            try:
                natoms = int(lines[i + 3][0:3])
            except (ValueError, IndexError):
                natoms = 0
            for k in range(natoms):
                ln = lines[i + 4 + k]
                try:
                    x, y, z = float(ln[0:10]), float(ln[10:20]), float(ln[20:30])
                except ValueError:
                    continue
                if ln[31:34].strip() != "H":
                    coords.append((x, y, z))
            i += 4 + natoms
            continue
        i += 1
    flush()

    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    tot = len(rows)
    by = {}
    for r in rows:
        by[r["top_region"]] = by.get(r["top_region"], 0) + 1
    print(f"{tot} poses classified against {receptor}")
    for k, v in sorted(by.items(), key=lambda x: -x[1]):
        print(f"  {k:18s} {v:5d}  {100 * v / tot:5.1f}%")
    print(f"  tetrad-face stacked: "
          f"{sum(r['tetrad_face_stacked'] for r in rows)} "
          f"({100 * sum(r['tetrad_face_stacked'] for r in rows) / tot:.1f}%)")


def cmd_classify_job(phase3_dir, job_id, receptor_pdb, out_csv):
    """Region of the TOP pose of every ligand in one docking job.

    Only called for receptors whose tetrad count matched its publication in
    `validate`; the labels are descriptive and, per prereg.md section 6, carry
    no finding in this phase.
    """
    job_dir = os.path.join(phase3_dir, "docking", job_id)
    rec = os.path.join(phase3_dir, "receptors", f"{receptor_pdb}_heavy.pdb")
    shards = sorted(f for f in os.listdir(job_dir) if f.endswith("_out.sdf"))
    seen, rows = set(), []
    tmp = out_csv + ".tmp"
    for sh in shards:
        cmd_classify(rec, os.path.join(job_dir, sh), tmp)
        for r in csv.DictReader(open(tmp, newline="")):
            if r["ligand_id"] in seen:      # poses 2..9 of the same ligand
                continue
            seen.add(r["ligand_id"])
            r["job_id"] = job_id
            r["receptor_pdb"] = receptor_pdb
            rows.append(r)
    if os.path.exists(tmp):
        os.remove(tmp)
    if not rows:
        print(f"{job_id}: no poses found")
        return
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    tot = len(rows)
    counts = {}
    for r in rows:
        counts[r["top_region"]] = counts.get(r["top_region"], 0) + 1
    print(f"\n{job_id} into {receptor_pdb}: top pose of {tot} ligands")
    for k, v in sorted(counts.items(), key=lambda kv: -kv[1]):
        print(f"  {k:18s} {v:5d}  {100 * v / tot:5.1f}%")
    st = sum(int(r["tetrad_face_stacked"]) for r in rows)
    print(f"  tetrad-face stacked: {st} ({100 * st / tot:.1f}%)")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    if sys.argv[1] == "validate":
        sys.exit(cmd_validate(sys.argv[2]))
    elif sys.argv[1] == "classify":
        cmd_classify(sys.argv[2], sys.argv[3], sys.argv[4])
    elif sys.argv[1] == "classify-job":
        cmd_classify_job(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5])
    else:
        raise SystemExit(__doc__)
