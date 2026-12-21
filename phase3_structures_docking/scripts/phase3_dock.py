#!/usr/bin/env python3
"""Phase 3 -- docking driver, with checkpointing.

Usage:
    python3 -I phase3_dock.py <phase3_dir> <smina_binary> [job_filter]

Checkpointing is not optional on this project: the container has restarted
mid-run three times, and an uncheckpointed 45-minute run was lost once already.
Work is sharded into blocks of 16 ligands; a finished shard writes a result file
and is never recomputed, so a restart resumes at the shard boundary.

Parallelism: several single-CPU smina processes beat one multi-CPU process on
this box (smina's internal threading gave 2.9x on 4 cores; 4 processes give 4x).

Every job is (target, receptor, scoring function, seed). Per prereg.md section 2
the box is the whole nucleic acid plus 8 A, so the search is blind to the
binding site: a box drawn round the tetrad face would decide the pose-region
question before measuring it.
"""
import csv
import os
import subprocess
import sys
import time

SHARD = 16
N_PROC = 4
EXHAUSTIVENESS = 8
NUM_MODES = 9
BOX_PAD = 8

# Ordered by priority: the pre-registered gate number comes first, so a restart
# or a timeout still leaves the decisive result computed.
JOBS = [
    # (job_id, target, receptor_pdb_id, scoring, seed, role)
    # Order is priority, not convenience. Measured cost on this box is ~58 min
    # per job over 248 ligands, so the list is arranged to leave the most
    # interpretable result standing if it is cut short: the gate number, then
    # the two controls that decide whether a pass means anything, then the
    # extra seeds, then the second target.
    ("terra_2m18_vinardo_s1", "TERRA", "2M18", "vinardo", 1, "gate (pre-registered primary)"),
    ("terra_1csl_vinardo_s1", "TERRA", "1CSL", "vinardo", 1, "DECOY receptor control"),
    ("ckit_2o3m_vinardo_s1", "CKIT", "2O3M", "vinardo", 1, "E3 target, exact construct NMR"),
    # Reordered once, after the redocking validation finished and BEFORE any
    # vina ranking number existed, on what that validation showed: `vina`
    # reproduces deposited poses far better than `vinardo` (10 of 24 runs under
    # 2.0 A against 2 of 24; median 4.70 A against 8.05 A).  The gate had been
    # set to run on vinardo, so leaving vina until last would have rested the
    # phase's verdict on the weaker of the two functions.  Each scored cell is
    # paired with a decoy cell in the SAME scoring function.
    ("terra_2m18_vina_s1", "TERRA", "2M18", "vina", 1, "gate, second scoring function"),
    ("terra_1csl_vina_s1", "TERRA", "1CSL", "vina", 1, "DECOY receptor control"),
    # KRAS is here because of scope Amendment 2 (the gene is the unit of scope,
    # KRAS and MYC named in the primary table or figure of every phase). The
    # structure table and the redocking table already name KRAS, but a gene that
    # appears only as a receptor and never as a scored target would be in this
    # phase in name only, so KRAS gets a score-validation cell of its own.
    # 7X8M before 6T2G because redocking succeeded on 7X8M: it is the one system
    # here where the program reproduces the deposited pose, so a ranking failure
    # on the SAME receptor separates pose accuracy from ranking cleanly.
    # MYC_Pu22's only structure (6YY4) is a close variant that is NOT a MYC
    # construct, so MYC enters this phase through the structure and A2 tables
    # with that stated, and is not docked -- recorded, not quietly dropped.
    ("kras_7x8m_vina_s1", "KRAS", "7X8M", "vina", 1, "scope Amendment 2: KRAS scored, redocking-validated receptor"),
    ("kras_1csl_vina_s1", "KRAS", "1CSL", "vina", 1, "DECOY receptor control"),
    ("ckit_1csl_vinardo_s1", "CKIT", "1CSL", "vinardo", 1, "DECOY receptor control"),
    # 3MIJ was the first choice for the stability check and was DROPPED: its
    # deposited coordinates hold one chain of a bimolecular quadruplex, so the
    # tetrad finder reports zero tetrads and docking into it would be docking
    # into half a quadruplex. 3IBK is the complete assembly in one file.
    ("terra_3ibk_vinardo_s1", "TERRA", "3IBK", "vinardo", 1, "multi-structure stability"),
    ("kras_6t2g_vinardo_s1", "KRAS", "6T2G", "vinardo", 1, "KRAS, second structure, K+ modelled"),
    ("terra_2m18_vinardo_s2", "TERRA", "2M18", "vinardo", 2, "gate, seed 2"),
    ("ckit_4wo2_vinardo_s1", "CKIT", "4WO2", "vinardo", 1, "E3 target, native X-ray"),
    ("terra_2m18_vinardo_s3", "TERRA", "2M18", "vinardo", 3, "gate, seed 3"),
]


def shard_ligands(sdf_path, shard_dir):
    """Split a multi-molecule SDF into blocks of SHARD molecules."""
    os.makedirs(shard_dir, exist_ok=True)
    existing = sorted(f for f in os.listdir(shard_dir) if f.endswith(".sdf"))
    if existing:
        return [os.path.join(shard_dir, f) for f in existing]
    blocks, cur = [], []
    with open(sdf_path) as fh:
        mol = []
        for line in fh:
            mol.append(line)
            if line.startswith("$$$$"):
                cur.append("".join(mol))
                mol = []
                if len(cur) == SHARD:
                    blocks.append(cur)
                    cur = []
    if cur:
        blocks.append(cur)
    paths = []
    for i, b in enumerate(blocks):
        p = os.path.join(shard_dir, f"shard{i:03d}.sdf")
        with open(p, "w") as fh:
            fh.write("".join(b))
        paths.append(p)
    return paths


def run_shard(smina, receptor, shard, out_sdf, log, scoring, seed):
    cmd = [smina, "-r", receptor, "-l", shard,
           "--autobox_ligand", receptor, "--autobox_add", str(BOX_PAD),
           "--scoring", scoring, "--seed", str(seed),
           "--exhaustiveness", str(EXHAUSTIVENESS), "--num_modes", str(NUM_MODES),
           "--cpu", "1", "-o", out_sdf, "--quiet"]
    with open(log, "w") as lf:
        return subprocess.Popen(cmd, stdout=lf, stderr=subprocess.STDOUT)


def parse_poses(sdf_path):
    """Read smina's per-pose affinities out of its output SDF."""
    out = {}
    if not os.path.exists(sdf_path):
        return out
    name, score, want = None, None, False
    with open(sdf_path, errors="replace") as fh:
        lines = fh.readlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        if i == 0 or (i > 0 and lines[i - 1].startswith("$$$$")):
            name = line.strip()
        if line.startswith("> <minimizedAffinity>"):
            want = True
        elif want:
            try:
                score = float(line.strip())
            except ValueError:
                score = None
            want = False
            if name is not None and score is not None:
                out.setdefault(name, []).append(score)
        i += 1
    return out


def main(phase3_dir, smina, job_filter=None):
    rec_dir = os.path.join(phase3_dir, "receptors")
    lig_dir = os.path.join(phase3_dir, "ligands")
    work = os.path.join(phase3_dir, "docking")
    tab = os.path.join(phase3_dir, "tables")
    os.makedirs(work, exist_ok=True)
    os.makedirs(tab, exist_ok=True)
    results_csv = os.path.join(tab, "phase3_docking_scores.csv")

    done = set()
    if os.path.exists(results_csv):
        for r in csv.DictReader(open(results_csv, newline="")):
            done.add((r["job_id"], r["ligand_id"]))
        print(f"resuming: {len(done)} (job, ligand) rows already present")
    fh_out = open(results_csv, "a", newline="")
    fields = ["job_id", "target", "receptor_pdb", "scoring", "seed", "role",
              "ligand_id", "hit_label", "best_score", "mean_score", "n_poses",
              "all_scores"]
    writer = csv.DictWriter(fh_out, fieldnames=fields)
    if not done:
        writer.writeheader()
        fh_out.flush()

    jobs = [j for j in JOBS if not job_filter or job_filter in j[0]]
    for job_id, target, pid, scoring, seed, role in jobs:
        receptor = os.path.join(rec_dir, f"{pid}.pdb")
        sdf = os.path.join(lig_dir, f"phase3_ligands_{target}.sdf")
        if not (os.path.exists(receptor) and os.path.exists(sdf)):
            print(f"[{job_id}] missing receptor or ligand file, skipped")
            continue
        labels = {}
        meta = os.path.join(lig_dir, f"phase3_ligands_{target}.csv")
        for r in csv.DictReader(open(meta, newline="")):
            labels[r["ligand_id"]] = r["label"]

        shard_dir = os.path.join(work, f"shards_{target}")
        shards = shard_ligands(sdf, shard_dir)
        job_dir = os.path.join(work, job_id)
        os.makedirs(job_dir, exist_ok=True)
        todo = []
        for s in shards:
            base = os.path.basename(s).replace(".sdf", "")
            out_sdf = os.path.join(job_dir, f"{base}_out.sdf")
            marker = out_sdf + ".done"
            if os.path.exists(marker):
                continue
            todo.append((s, out_sdf, marker,
                         os.path.join(job_dir, f"{base}.log")))
        print(f"[{job_id}] {role}: {len(shards)} shards, {len(todo)} to run",
              flush=True)
        t0 = time.time()
        running = []
        while todo or running:
            while todo and len(running) < N_PROC:
                s, out_sdf, marker, log = todo.pop(0)
                p = run_shard(smina, receptor, s, out_sdf, log, scoring, seed)
                running.append((p, s, out_sdf, marker))
            time.sleep(2)
            still = []
            for p, s, out_sdf, marker in running:
                if p.poll() is None:
                    still.append((p, s, out_sdf, marker))
                    continue
                if p.returncode == 0 and os.path.exists(out_sdf):
                    open(marker, "w").write("ok\n")
                else:
                    print(f"[{job_id}] shard {os.path.basename(s)} failed "
                          f"rc={p.returncode}", flush=True)
            running = still
        # collect
        n_new = 0
        for s in shards:
            base = os.path.basename(s).replace(".sdf", "")
            out_sdf = os.path.join(job_dir, f"{base}_out.sdf")
            for lid, scores in parse_poses(out_sdf).items():
                if (job_id, lid) in done:
                    continue
                writer.writerow({
                    "job_id": job_id, "target": target, "receptor_pdb": pid,
                    "scoring": scoring, "seed": seed, "role": role,
                    "ligand_id": lid, "hit_label": labels.get(lid, ""),
                    "best_score": min(scores), "n_poses": len(scores),
                    "mean_score": round(sum(scores) / len(scores), 4),
                    "all_scores": "|".join(f"{x:.3f}" for x in scores),
                })
                done.add((job_id, lid))
                n_new += 1
        fh_out.flush()
        print(f"[{job_id}] done in {time.time() - t0:.0f}s, {n_new} new rows",
              flush=True)
    fh_out.close()
    print("all requested jobs complete")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
