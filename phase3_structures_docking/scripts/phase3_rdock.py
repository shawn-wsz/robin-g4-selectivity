"""Phase 3, rDock arm: dock the scored cells under RxDock's nucleic-acid scoring function.

Pre-registered in ../prereg.md Addendum C, committed before this script ran.

    python3 -I phase3_rdock.py <phase3_dir> <rxdock_prefix> [job_filter]

<rxdock_prefix> holds env/ (the RxDock install) and rbtroot/ (RBT_ROOT, whose data/
symlinks the shipped parameter files).

Checkpoints per shard, resumes, and writes one CSV per cell. Nothing here reads a
score before the gate script does; the ranking variable (rxdock.score, best of the 50
runs) was fixed in the addendum.
"""
import csv
import json
import math
import os
import re
import subprocess
import sys
import time

SHARD = 16          # ligands per shard, as in the Vina arm
N_PROC = 3          # one rxcmd process per core, one left for the Vina arm
N_RUNS = 5          # rDock's documented virtual-screening setting; see C.2.3
N_RUNS_CONVERGENCE = 50  # the one convergence cell, C.2.3
SEED = 1
SPHERE_PAD = 5.0    # radius = max heavy-atom distance from centroid + this
SMALL_SPHERE = 1.5  # rDock documented defaults
LARGE_SPHERE = 4.0
GRID_STEP = 0.5
MAX_CAVITIES = 99   # i.e. keep every cavity found

# (job_id, target, receptor_pdb, cavity_mode, reference, note)
# Order and cavity mode fixed in ../prereg.md Addendum C.2.1, written before any
# rDock score existed.  "blind" = SphereSiteMapper over the whole receptor, as
# pre-registered; "reference"/"tetrad-face" = declared site-placement cavity, used
# only where cavity detection returns nothing.  2M18 is reported unscorable.
JOBS = [
    ("terra_3ibk_rdock_face_s1", "TERRA", "3IBK", "tetrad-face", None,
     "TERRA cell; 2M18 has no cavity, 3IBK's vinardo cell exists for comparison"),
    ("ckit_2o3m_rdock_blind_s1", "CKIT", "2O3M", "blind", None,
     "E3 target, exact construct NMR, blind as pre-registered"),
    ("kras_7x8m_rdock_ref_s1", "KRAS", "7X8M", "reference", "BER",
     "Amendment 2; cavity on the deposited berberine"),
    ("terra_1csl_rdock_blind_s1", "TERRA", "1CSL", "blind", None,
     "DECOY receptor control"),
    ("kras_6t2g_rdock_blind_s1", "KRAS", "6T2G", "blind", None,
     "KRAS second structure, blind as pre-registered"),
    ("ckit_4wo2_rdock_blind_s1", "CKIT", "4WO2", "blind", None,
     "CKIT second structure, blind"),
    ("kras_6t2g_rdock_blind_s2", "KRAS", "6T2G", "blind", None,
     "second seed on the one cell that cleared the gate, on the precedent "
     "section 3 set for the Vina gate cell; added after the pass was seen "
     "and recorded as such in C.2.4"),
    ("ckit_2o3m_rdock_blind_n50_s1", "CKIT", "2O3M", "blind", None,
     "convergence check: the same cell at 50 runs per ligand (C.2.3)"),
    ("ckit_1csl_rdock_blind_s1", "CKIT", "1CSL", "blind", None,
     "DECOY receptor control"),
    ("kras_1csl_rdock_blind_s1", "KRAS", "1CSL", "blind", None,
     "DECOY receptor control"),
]


def env_for(prefix):
    env = dict(os.environ)
    env["LD_LIBRARY_PATH"] = os.path.join(prefix, "env", "lib")
    env["RBT_ROOT"] = os.path.join(prefix, "rbtroot")
    env["BABEL_DATADIR"] = os.path.join(prefix, "env", "share", "openbabel", "3.2.1")
    env["PATH"] = os.path.join(prefix, "env", "bin") + ":" + env.get("PATH", "")
    return env


def rxcmd(prefix):
    return os.path.join(prefix, "env", "bin", "rxcmd")


def read_heavy_atoms(pdb_path):
    """Heavy-atom coordinates from a deposited-lines PDB (no Open Babel output)."""
    out = []
    with open(pdb_path) as fh:
        for line in fh:
            if line[:6] not in ("ATOM  ", "HETATM"):
                continue
            el = line[76:78].strip().upper()
            name = line[12:16].strip()
            if el == "H" or (not el and name.startswith("H")):
                continue
            out.append((float(line[30:38]), float(line[38:46]), float(line[46:54]),
                        line[17:20].strip(), name))
    return out


def ligand_centroid(pdb_path, comp):
    pts = [a for a in read_heavy_atoms(pdb_path) if a[3] == comp]
    if not pts:
        raise SystemExit("no %s atoms in %s" % (comp, pdb_path))
    n = float(len(pts))
    return (sum(p[0] for p in pts) / n, sum(p[1] for p in pts) / n,
            sum(p[2] for p in pts) / n), pts


def sphere_for(pdb_path):
    """Centroid of every heavy atom, and the radius that encloses them all + pad."""
    pts = read_heavy_atoms(pdb_path)
    n = float(len(pts))
    c = (sum(p[0] for p in pts) / n, sum(p[1] for p in pts) / n,
         sum(p[2] for p in pts) / n)
    r = max(math.dist(c, (p[0], p[1], p[2])) for p in pts)
    return c, r + SPHERE_PAD, len(pts)


def make_mol2(prefix, receptors_dir, out_dir, pid):
    """Protonated receptor -> MOL2 for rDock. Open Babel's naming does not matter
    here: rDock reads Sybyl atom types, not residue names."""
    mol2 = os.path.join(out_dir, pid + ".mol2")
    if os.path.exists(mol2) and os.path.getsize(mol2) > 0:
        return mol2
    src = os.path.join(receptors_dir, pid + ".pdb")
    subprocess.run([os.path.join(prefix, "env", "bin", "obabel"), src, "-O", mol2], check=True,
                   capture_output=True, env=env_for(prefix))
    return mol2


def write_prm(path, mol2, mapper):
    doc = {
        "media-type": "application/vnd.rxdock.parameters",
        "title": os.path.basename(path)[:-5],
        "version": "0.1.0",
        "sections": ["receptor", "mapper", "cavity"],
        "receptor": {"file": os.path.basename(mol2), "flexibility-distance": 3.0,
                     "dihedral-step": 30.0, "keep-all-hydrogens": False},
        "mapper": mapper,
        "cavity": {"scoring-function": "CavityGridSF", "weight": 1.0},
    }
    with open(path, "w") as fh:
        json.dump(doc, fh, indent=1)


def build_cavity(prefix, phase3_dir, pid, mode, ref_comp):
    """Returns (prm_path, cavity_summary_dict). Cached per (pid, mode)."""
    rdir = os.path.join(phase3_dir, "rdock", "receptors")
    os.makedirs(rdir, exist_ok=True)
    mol2 = make_mol2(prefix, os.path.join(phase3_dir, "receptors"), rdir, pid)
    tag = "%s_%s" % (pid, mode)
    prm = os.path.join(rdir, tag + ".json")
    site = os.path.join(rdir, tag + "-docking-site.json")
    heavy = os.path.join(phase3_dir, "receptors", pid + "_heavy.pdb")

    if mode == "blind":
        c, r, n = sphere_for(heavy)
        mapper = {"site-mapper": "SphereSiteMapper",
                  "center": [round(x, 3) for x in c], "radius": round(r, 3),
                  "small-sphere-radius": SMALL_SPHERE,
                  "large-sphere-radius": LARGE_SPHERE,
                  "maximum-cavities": MAX_CAVITIES,
                  "excluded-volume-radius-increment": 0.0, "grid-step": GRID_STEP}
    elif mode == "tetrad-face":
        # Declared site-placement cavity (Addendum C.2.1): the four guanine
        # centroids of the terminal tetrad, from the committed finder, written as
        # a four-atom reference molecule.  No pose score is involved.
        ref_sd = os.path.join(rdir, "%s_face_ref.sd" % pid)
        if not os.path.exists(ref_sd):
            sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
            import phase3_regions as pr
            ann = pr.annotate(heavy)
            terminal = [i for i, t in enumerate(ann["tetrads"])
                        if len(ann["adj"].get(i, ())) == 1]
            if not terminal:
                raise SystemExit("no terminal tetrad found in " + pid)
            keys = set(ann["tetrads"][terminal[0]]["members"])
            ref_pdb = os.path.join(rdir, "%s_face_ref.pdb" % pid)
            kept = 0
            with open(heavy) as fh, open(ref_pdb, "w") as out:
                for line in fh:
                    if line[:6] not in ("ATOM  ", "HETATM"):
                        continue
                    key = (line[21], line[22:27].strip())
                    if key in keys:
                        out.write("HETATM" + line[6:])
                        kept += 1
                out.write("END\n")
            if kept == 0:
                raise SystemExit("terminal tetrad residues not matched in " + pid)
            subprocess.run([os.path.join(prefix, "env", "bin", "obabel"),
                            ref_pdb, "-O", ref_sd], check=True,
                           capture_output=True, env=env_for(prefix))
        mapper = {"site-mapper": "LigandSiteMapper",
                  "reference-molecule": os.path.basename(ref_sd),
                  "region-radius": 5.0, "small-sphere-radius": 1.0,
                  "minimum-cavity-volume": 100.0, "maximum-cavities": 1,
                  "excluded-volume-radius-increment": 0.0, "grid-step": GRID_STEP}
    else:
        # Declared site-placement cavity on the DEPOSITED ligand: the same SD file
        # the redocking control used, so the site is the published one.
        ref_sd = os.path.join(rdir, "%s_%s_ref.sd" % (pid, ref_comp))
        if not os.path.exists(ref_sd):
            src = os.path.join(phase3_dir, "cognate", "%s_%s.sdf" % (pid, ref_comp))
            if not os.path.exists(src):
                raise SystemExit("no cognate SD file at " + src)
            with open(src) as a, open(ref_sd, "w") as b:
                b.write(a.read())
        mapper = {"site-mapper": "LigandSiteMapper",
                  "reference-molecule": os.path.basename(ref_sd),
                  "region-radius": 5.0, "small-sphere-radius": 1.0,
                  "minimum-cavity-volume": 100.0, "maximum-cavities": 1,
                  "excluded-volume-radius-increment": 0.0, "grid-step": GRID_STEP}

    if not os.path.exists(site):
        write_prm(prm, mol2, mapper)
        p = subprocess.run([rxcmd(prefix), "cavity-search", "-r",
                            os.path.basename(prm), "-W"], cwd=rdir,
                           capture_output=True, text=True, env=env_for(prefix))
        if not os.path.exists(site):
            sys.stderr.write(p.stdout[-4000:] + p.stderr[-4000:])
            raise SystemExit("cavity-search failed for " + tag)
        with open(os.path.join(rdir, tag + "-cavity.log"), "w") as fh:
            fh.write(p.stdout)

    log = open(os.path.join(rdir, tag + "-cavity.log")).read()
    vols = [float(m) for m in re.findall(r"Vol=([0-9.]+)", log)]
    total = re.search(r"Total volume ([0-9.]+)", log)
    return prm, {"receptor": pid, "mode": mode, "n_cavities": len(vols),
                 "total_volume_A3": float(total.group(1)) if total else "",
                 "largest_cavity_A3": max(vols) if vols else ""}


def shard_ligands(phase3_dir, target):
    sdir = os.path.join(phase3_dir, "rdock", "shards_" + target)
    if os.path.isdir(sdir) and os.listdir(sdir):
        return sorted(os.path.join(sdir, f) for f in os.listdir(sdir)
                      if f.endswith(".sdf"))
    os.makedirs(sdir, exist_ok=True)
    src = os.path.join(phase3_dir, "ligands", "phase3_ligands_%s.sdf" % target)
    recs, cur = [], []
    for line in open(src):
        cur.append(line)
        if line.startswith("$$$$"):
            recs.append("".join(cur))
            cur = []
    paths = []
    for i in range(0, len(recs), SHARD):
        p = os.path.join(sdir, "shard_%03d.sdf" % (i // SHARD))
        with open(p, "w") as fh:
            fh.write("".join(recs[i:i + SHARD]))
        paths.append(p)
    return paths


def parse_sd(path):
    """ligand_id -> best (most negative) rxdock.score, with its companions."""
    best = {}
    name, fields, want = None, {}, None
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith("$$$$"):
            if name is not None and "rxdock.score" in fields:
                s = fields["rxdock.score"]
                if name not in best or s < best[name]["score"]:
                    best[name] = {"score": s,
                                  "inter": fields.get("rxdock.score.inter", ""),
                                  "robin_name": fields.get("robin_name", ""),
                                  "hit_label": fields.get("hit_label", "")}
            name, fields, want = None, {}, None
            continue
        m = re.match(r"^>\s+<([^>]+)>", line)
        if m:
            want = m.group(1)
            continue
        if want is not None:
            if line.strip():
                v = line.strip()
                if want in ("rxdock.score", "rxdock.score.inter"):
                    try:
                        fields[want] = float(v)
                    except ValueError:
                        pass
                else:
                    fields[want] = v
                want = None
            continue
        if name is None and line.strip():
            name = line.strip()
    return best


# Receptors probed for a blind cavity, whether or not a cell docks into them:
# the table behind Addendum C.2.1.  G4 flag from phase3_receptors.csv's own role.
PROBE = [("2M18", "TERRA"), ("3IBK", "TERRA"), ("7X8M", "KRAS"),
         ("6T2G", "KRAS"), ("2O3M", "CKIT"), ("4WO2", "CKIT"),
         ("1CSL", "non-G4 decoy")]


def cavity_probe(phase3_dir, prefix):
    """Blind cavity detection on every candidate receptor, at the documented
    defaults, written as a table so no figure hard-codes these numbers."""
    phase3_dir = os.path.abspath(phase3_dir)
    prefix = os.path.abspath(prefix)
    out = []
    for pid, tgt in PROBE:
        heavy = os.path.join(phase3_dir, "receptors", pid + "_heavy.pdb")
        c, r, n = sphere_for(heavy)
        _, cav = build_cavity(prefix, phase3_dir, pid, "blind", None)
        cav["target"] = tgt
        cav["is_quadruplex"] = 0 if tgt.startswith("non-G4") else 1
        cav["n_heavy_atoms"] = n
        cav["sphere_radius_A"] = round(r, 2)
        out.append(cav)
        print("%-6s %-12s %2s cavities  %9s A^3" %
              (pid, tgt, cav["n_cavities"], cav["total_volume_A3"]), flush=True)
    path = os.path.join(phase3_dir, "rdock", "phase3_rdock_cavity_probe.csv")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["receptor", "target", "is_quadruplex",
                                           "mode", "n_heavy_atoms",
                                           "sphere_radius_A", "n_cavities",
                                           "total_volume_A3",
                                           "largest_cavity_A3"])
        w.writeheader()
        for r in out:
            w.writerow(r)
    print("wrote", os.path.basename(path))


def main(phase3_dir, prefix, job_filter=None):
    phase3_dir = os.path.abspath(phase3_dir)
    prefix = os.path.abspath(prefix)
    root = os.path.join(phase3_dir, "rdock")
    os.makedirs(root, exist_ok=True)
    cav_rows = []
    jobs = [j for j in JOBS if not job_filter or job_filter in j[0]]
    for job_id, target, pid, mode, ref, note in jobs:
        t0 = time.time()
        print("=== %s  (%s)" % (job_id, note), flush=True)
        prm, cav = build_cavity(prefix, phase3_dir, pid, mode, ref)
        cav_rows.append(cav)
        print("    cavity: %s cavities, %s A^3 total" %
              (cav["n_cavities"], cav["total_volume_A3"]), flush=True)
        shards = shard_ligands(phase3_dir, target)
        odir = os.path.join(root, job_id)
        os.makedirs(odir, exist_ok=True)
        todo = [s for s in shards
                if not os.path.exists(os.path.join(
                    odir, os.path.basename(s)[:-4] + ".done"))]
        running = []
        while todo or running:
            while todo and len(running) < N_PROC:
                s = todo.pop(0)
                stem = os.path.basename(s)[:-4]
                out = os.path.join(odir, stem + ".sd")
                nruns = (N_RUNS_CONVERGENCE if "_n50_" in job_id else N_RUNS)
                seed = int(job_id.rsplit("_s", 1)[1]) if job_id.rsplit("_s", 1)[-1].isdigit() else SEED
                cmd = [rxcmd(prefix), "dock", "-i", s, "-o", out,
                       "-r", prm, "-p", "dock.json", "-n", str(nruns),
                       "-s", str(seed)]
                running.append((subprocess.Popen(
                    cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                    env=env_for(prefix), cwd=os.path.dirname(prm)), stem, odir))
            time.sleep(2)
            still = []
            for p, stem, od in running:
                if p.poll() is None:
                    still.append((p, stem, od))
                else:
                    if p.returncode == 0 and os.path.exists(
                            os.path.join(od, stem + ".sd")):
                        open(os.path.join(od, stem + ".done"), "w").close()
                    else:
                        print("    SHARD FAILED rc=%s %s" % (p.returncode, stem),
                              flush=True)
            running = still
        rows = {}
        for s in shards:
            f = os.path.join(odir, os.path.basename(s)[:-4] + ".sd")
            if os.path.exists(f):
                rows.update(parse_sd(f))
        csv_path = os.path.join(root, "phase3_rdock_%s.csv" % job_id)
        with open(csv_path, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["job_id", "target", "receptor", "cavity_mode", "ligand_id",
                        "robin_name", "label", "rxdock_score", "rxdock_score_inter"])
            for lid in sorted(rows):
                r = rows[lid]
                w.writerow([job_id, target, pid, mode, lid, r["robin_name"],
                            r["hit_label"], r["score"], r["inter"]])
        print("    %d ligands scored -> %s  (%.1f min)" %
              (len(rows), os.path.basename(csv_path), (time.time() - t0) / 60.0),
              flush=True)
    # Merge with whatever earlier invocations recorded, keyed by receptor and
    # cavity mode: a resumed run rebuilds no cavity it already has, so writing
    # only this invocation's rows would leave a file that looks like the whole
    # cavity table and is not.  (The authority for cavity volumes is the
    # committed phase3_rdock_cavity_probe.csv, written by the cavity-probe
    # subcommand on every receptor in one pass.)
    cav_path = os.path.join(root, "phase3_rdock_cavities.csv")
    fields = ["receptor", "mode", "n_cavities", "total_volume_A3",
              "largest_cavity_A3"]
    merged = {}
    if os.path.exists(cav_path):
        with open(cav_path, newline="") as fh:
            for r in csv.DictReader(fh):
                merged[(r["receptor"], r["mode"])] = r
    for r in cav_rows:
        merged[(str(r["receptor"]), str(r["mode"]))] = r
    with open(cav_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for key in sorted(merged):
            w.writerow(merged[key])


if __name__ == "__main__":
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    if len(sys.argv) > 3 and sys.argv[3] == "cavity-probe":
        cavity_probe(sys.argv[1], sys.argv[2])
    else:
        main(sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
