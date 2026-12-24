#!/usr/bin/env python3
"""Item F step 2 — a topology-labelled quadruplex reference set from the PDB.

sourcing_and_validation.md §3: every experimental quadruplex this project holds is parallel, so
a generator that emitted parallel folds unconditionally would score perfectly on the project's own
structures and still be untrustworthy. The topology gate has no power to fail unless non-parallel
references are in the set.

Entries come from the RCSB search API (nucleic-acid-only, no protein entity, full-text
"G-quadruplex"); topology comes from ElTetrado, which this project already validated against 11
published tetrad counts and matched on 10. No predictor is involved at any step.

    python3 -I f2_reference_set.py <ids_file> <work_dir> <out_csv> [limit]
"""
import sys, os, re, subprocess, csv, time
import urllib.request

IDS, WORK, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
LIMIT = int(sys.argv[4]) if len(sys.argv) > 4 else 120
ELT = "/home/yangmoshi/robin/.venv/bin/eltetrado"
os.makedirs(WORK, exist_ok=True)

ids = [l.strip() for l in open(IDS) if l.strip()][:LIMIT]
FIELDS = ["pdb_id", "n_tetrads", "directions", "topology_class", "onz", "loop_types",
          "n_loops", "status"]

done = set()
if os.path.exists(OUT):
    with open(OUT) as fh:
        for r in csv.DictReader(fh):
            done.add(r["pdb_id"])
else:
    with open(OUT, "w", newline="") as fh:
        csv.DictWriter(fh, FIELDS).writeheader()

fh = open(OUT, "a", newline="")
W = csv.DictWriter(fh, FIELDS)
t0 = time.time()
for n, pid in enumerate(ids, 1):
    if pid in done:
        continue
    path = os.path.join(WORK, pid + ".pdb")
    row = dict(pdb_id=pid, n_tetrads="", directions="", topology_class="", onz="",
               loop_types="", n_loops="", status="")
    try:
        if not os.path.exists(path) or os.path.getsize(path) == 0:
            urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pid}.pdb", path)
    except Exception as e:
        row["status"] = f"download failed: {type(e).__name__}"
        W.writerow(row); fh.flush(); continue
    try:
        r = subprocess.run([ELT, "-i", path, "-m", "1"], timeout=300,
                           stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        txt = r.stdout.decode("utf-8", "replace")
    except Exception as e:
        row["status"] = f"eltetrado failed: {type(e).__name__}"
        W.writerow(row); fh.flush(); continue
    m = re.search(r"n4-helix with (\d+) tetrads", txt)
    nt = re.findall(r"quadruplex with (\d+) tetrads", txt)
    row["n_tetrads"] = m.group(1) if m else (nt[0] if nt else "0")
    dirs = re.findall(r"direction=(\w+)", txt)
    row["directions"] = "|".join(dirs)
    # ElTetrado prints the ONZ/topology tag on the quadruplex line, e.g. "Mp+ VIII"
    onz = re.findall(r"^\s{2,}(\S+)\s+(?:[IVX]+)\s+\S*\s*quadruplex", txt, re.M)
    row["onz"] = onz[0] if onz else ""
    loops = re.findall(r"^\s+(propeller|lateral|diagonal)([+-]?)\s", txt, re.M)
    row["loop_types"] = "|".join(a + b for a, b in loops)
    row["n_loops"] = str(len(loops))
    if not dirs:
        row["topology_class"] = "no quadruplex found"
    elif all(d == "parallel" for d in dirs):
        row["topology_class"] = "parallel"
    elif all(d == "antiparallel" for d in dirs):
        row["topology_class"] = "antiparallel"
    else:
        row["topology_class"] = "hybrid"
    row["status"] = "ok"
    W.writerow(row); fh.flush()
    if n % 20 == 0:
        print(f"  {n}/{len(ids)}  {time.time()-t0:.0f}s", flush=True)
fh.close()
print(f"done in {time.time()-t0:.0f}s -> {OUT}")
