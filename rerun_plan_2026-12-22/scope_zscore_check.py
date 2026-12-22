#!/usr/bin/env python3
"""Scoping measurement for the re-run plan: what the continuous ROBIN Z-scores hold.

NOT a phase result.  It exists to answer one question that changed the plan's scope --
whether the project's binary hit label is discarding usable information, and in
particular whether the three published G-quadruplex ligands that Phase 5b found
called non-hits are threshold casualties or genuinely unremarkable on the
continuous measurement.

Usage:  python3 -I scope_zscore_check.py <robin_repo_dir> <out_dir>

Reads <robin_repo_dir>/SMM_full_results/SMM_Zscore_CV.csv, which ships one
<target>_Z_final column per screened target for every library compound.
"""
import bisect
import csv
import json
import os
import statistics
import sys

# The 15 declared quadruplex targets, as confirmed against the raw sequence table
# in Phase 1 (see phase1_discrimination_gate/results.md).
G4_TARGETS = ["KRAS", "MYC_Pu22", "MYCN", "BCL2", "VEGF", "CKIT", "NRAS", "TERRA",
              "AKTIP", "MTOR", "EWSR1", "RB1", "MYB", "Zika_NS5", "Zika3PrimeUTR"]

# The three published G4 ligands Phase 5b found present in the library and called
# non-hits on every quadruplex they were screened against.
ANCHORS = {"berberine": "NCGC00016526-11",
           "mitoxantrone": "NCGC00015693-08",
           "CX-5461": "NCGC00346627-01"}

MISSING = ("", "NA", "NaN", "nan")


def _f(v):
    """Parse a Z cell, returning None for a blank or unparseable value."""
    v = v.strip()
    if v in MISSING:
        return None
    try:
        return float(v)
    except ValueError:
        return None


def main(robin_dir, out_dir):
    path = os.path.join(robin_dir, "SMM_full_results", "SMM_Zscore_CV.csv")
    if not os.path.exists(path):
        sys.exit(f"not found: {path}\nClone github.com/ky66/ROBIN first; see data/README.md")
    with open(path, newline="") as fh:
        rd = csv.reader(fh)
        hdr = next(rd)
        rows = list(rd)
    idx = {h: i for i, h in enumerate(hdr)}

    missing_cols = [t for t in G4_TARGETS if f"{t}_Z_final" not in idx]
    if missing_cols:
        sys.exit(f"these targets have no Z_final column: {missing_cols}")

    # Per-target coverage, so that a claim about "the continuous measurement" names
    # how many compounds actually carry one.
    per_target = []
    pooled = []
    for t in G4_TARGETS:
        col = idx[f"{t}_Z_final"]
        vals = [z for z in (_f(r[col]) for r in rows) if z is not None]
        pooled.extend(vals)
        s = sorted(vals)
        per_target.append({
            "target": t, "n_with_z": len(vals), "n_distinct": len(set(vals)),
            "median": round(statistics.median(s), 4),
            "p95": round(s[int(0.95 * len(s))], 4),
            "p99": round(s[int(0.99 * len(s))], 4),
            "max": round(s[-1], 4),
        })
    pooled.sort()

    def percentile_of(z):
        return round(100.0 * bisect.bisect_left(pooled, z) / len(pooled), 2)

    summary = {
        "n_library_rows": len(rows),
        "n_z_final_columns": len([h for h in hdr if h.endswith("_Z_final")]),
        "n_g4_targets_with_z": len(G4_TARGETS),
        "pooled_g4_measurements": len(pooled),
        "pooled_median": round(statistics.median(pooled), 4),
        "pooled_p95": round(pooled[int(0.95 * len(pooled))], 4),
        "pooled_p99": round(pooled[int(0.99 * len(pooled))], 4),
        "pooled_p999": round(pooled[int(0.999 * len(pooled))], 4),
        "pooled_max": round(pooled[-1], 4),
    }

    # Where the published ligands sit on that distribution.
    by_name = {r[idx["Name"]].strip(): r for r in rows}
    anchor_rows = []
    for label, ncgc in ANCHORS.items():
        r = by_name.get(ncgc)
        if r is None:
            anchor_rows.append({"ligand": label, "ncgc_id": ncgc, "target": None,
                                "z_final": None, "percentile_among_g4": None,
                                "note": "not found in the Name column"})
            continue
        for t in G4_TARGETS:
            z = _f(r[idx[f"{t}_Z_final"]])
            if z is None:
                continue
            anchor_rows.append({"ligand": label, "ncgc_id": ncgc, "target": t,
                                "z_final": round(z, 4),
                                "percentile_among_g4": percentile_of(z), "note": ""})
    anchor_rows.sort(key=lambda d: (d["ligand"], -(d["z_final"] if d["z_final"] is not None else -99)))

    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "scope_zscore_targets.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(per_target[0]))
        w.writeheader()
        w.writerows(per_target)
    with open(os.path.join(out_dir, "scope_zscore_anchors.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(anchor_rows[0]))
        w.writeheader()
        w.writerows(anchor_rows)
    with open(os.path.join(out_dir, "scope_zscore_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)

    print(json.dumps(summary, indent=2))
    for d in anchor_rows:
        if d["target"] is None:
            print(f"{d['ligand']}: {d['note']}")
        else:
            print(f"{d['ligand']:14s} {d['target']:16s} Z={d['z_final']:8.2f} "
                  f"pct={d['percentile_among_g4']:6.2f}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
