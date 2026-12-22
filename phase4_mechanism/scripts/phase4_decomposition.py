#!/usr/bin/env python3
"""Post-hoc diagnostic: why the region partition carries nothing.

Added 2026-12-22, AFTER the Phase 4 result was in view. It is not
pre-registered and it does not re-decide anything; it only measures three
quantities that the ablation's failure invites a reader to ask about:

  1. the share of a ligand's contacts that each region takes, per receptor,
     which shows that the region mix is a property of the receptor;
  2. the rank correlation between the TOTAL number of region-partitioned
     contacts and the ligand's heavy-atom count, which shows how much of the
     only varying quantity is ligand size;
  3. the same correlation for each region column on its own.

Usage:
    python3 -I phase4_decomposition.py <tables_dir> <out_csv>
"""
import csv
import math
import statistics as st
import sys

PRIMITIVE = ["terminal_tetrad", "internal_tetrad", "loop", "flank",
             "groove_backbone", "non_quadruplex", "cation"]


def spearman(x, y):
    def rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        out = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2.0
            for k in range(i, j + 1):
                out[order[k]] = avg
            i = j + 1
        return out

    a, b = rank(x), rank(y)
    ma, mb = st.mean(a), st.mean(b)
    num = sum((p - ma) * (q - mb) for p, q in zip(a, b))
    den = math.sqrt(sum((p - ma) ** 2 for p in a) * sum((q - mb) ** 2 for q in b))
    return num / den if den else float("nan")


def main(tables_dir, out_csv):
    import glob
    import os

    rows_out = []
    paths = sorted(p for p in glob.glob(os.path.join(tables_dir, "phase4_terms_*.csv"))
                   if "_perm" not in os.path.basename(p))
    for path in paths:
        rows = list(csv.DictReader(open(path)))
        if not rows:
            continue
        job = rows[0]["job_id"]
        pdb = rows[0]["receptor_pdb"]
        heavy = [float(r["n_ligand_heavy_mean"]) for r in rows]
        cols = {p: [float(r.get(f"lig_contacts_{p}_mean") or 0) for r in rows]
                for p in PRIMITIVE if f"lig_contacts_{p}_mean" in rows[0]}
        total = [sum(cols[p][i] for p in cols) for i in range(len(rows))]
        rows_out.append({
            "job_id": job, "receptor_pdb": pdb, "region": "ALL REGIONS POOLED",
            "n": len(rows), "mean_contacts": round(st.mean(total), 2),
            "share_of_contacts": 1.0,
            "spearman_with_heavy_atoms": round(spearman(total, heavy), 4),
        })
        for p in cols:
            if st.mean(total) == 0:
                continue
            rows_out.append({
                "job_id": job, "receptor_pdb": pdb, "region": p, "n": len(rows),
                "mean_contacts": round(st.mean(cols[p]), 2),
                "share_of_contacts": round(st.mean(cols[p]) / st.mean(total), 4),
                "spearman_with_heavy_atoms": round(spearman(cols[p], heavy), 4),
            })
    fields = ["job_id", "receptor_pdb", "region", "n", "mean_contacts",
              "share_of_contacts", "spearman_with_heavy_atoms"]
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows_out)
    print(f"wrote {out_csv} ({len(rows_out)} rows)")
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(__doc__)
        raise SystemExit(2)
    raise SystemExit(main(sys.argv[1], sys.argv[2]))
