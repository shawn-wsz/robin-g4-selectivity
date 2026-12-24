#!/usr/bin/env python3
"""Decoy benchmark — extension to the remaining targets with a deposited structure.

Plan v5 §2 specifies "N decoy receptors against all 15 real targets". prereg_decoy_benchmark.md
narrowed that to the three targets with the strongest structures for time; this restores part of
the width now that site-placed cells turn out to cost about a minute each.

Declared in prereg_decoy_benchmark.md Amendment 3 BEFORE any cell here was run. Five more ROBIN
quadruplex targets, one deposited receptor each, graded E2 by the Phase 4x audit:

    NRAS 7SXP, VEGF 2M27, BCL2 6ZX6, MYC_Pu22 6YY4, MYB 1MYQ

6YY4 and 1MYQ are close variants rather than the ROBIN construct, which the Phase 3 receptor
table already records and which travels with every number they produce.

    python3 -I benchmark_rdock_ext.py <phase3_dir> <rxdock_prefix> [n_proc] [filter|cavity-probe]
"""
import os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
P3 = os.path.abspath(os.path.join(HERE, "..", "..", "phase3_structures_docking", "scripts"))
sys.path.insert(0, P3)
sys.path.insert(0, HERE)
import phase3_rdock as R
from benchmark_rdock import DECOYS, _with_timeout, SHARD_TIMEOUT      # noqa: E402

# (target, pdb, cognate ligand for reference mode if blind finds nothing)
# third element: what to do when blind cavity detection returns nothing. "tetrad-face" is the
# declared site-placement Phase 3 used for TERRA 3IBK, built from the committed tetrad finder.
EXT_REAL = [("NRAS", "7SXP", None), ("VEGF", "2M27", None), ("BCL2", "6ZX6", None),
            ("MYC_Pu22", "6YY4", None)]
# MYB/1MYQ DROPPED, 2026-12-23: blind cavity detection returns nothing and the committed tetrad
# finder reports "no terminal tetrad found in 1MYQ", so there is no site to place a cavity on by
# either of the project's two existing rules. 1MYQ is a (GGA)4 repeat and the Phase 3 receptor
# table already records that it is NOT a MYB construct. Recorded as a coverage gap, not worked
# around with an invented site.
EXT_TARGETS = [(t.lower(), t) for t, _, _ in EXT_REAL]

NEW_PROBE = [(pdb, tgt) for tgt, pdb, _ in EXT_REAL]


def build_jobs(real_modes):
    """real_modes: pdb -> (mode, ref). Decoy cells reuse the pre-registered decoy modes."""
    jobs = []
    for tgt, pdb, _ in EXT_REAL:
        mode, ref = real_modes[pdb]
        suffix = {"blind": "blind", "tetrad-face": "face"}.get(mode, "ref")
        jobs.append((f"{tgt.lower()}_{pdb.lower()}_rdock_{suffix}_s1", tgt, pdb, mode, ref,
                     f"EXTENSION real receptor: {tgt} into its own {pdb} ({mode})"))
    # 1CSL is in Phase 3's own job list for the three pre-registered targets only, so the five
    # extension targets need their own 1CSL cells to complete the 5-decoy set.
    all_decoys = list(DECOYS) + [("1csl", "1CSL", "blind", None)]
    for tlow, TGT in EXT_TARGETS:
        for dlow, DPDB, MODE, REF in all_decoys:
            suffix = "blind" if MODE == "blind" else "ref"
            jobs.append((f"{tlow}_{dlow}_rdock_{suffix}_s1", TGT, DPDB, MODE, REF,
                         f"EXTENSION decoy: {TGT} ligand set into {DPDB} ({MODE})"))
    return jobs


if __name__ == "__main__":
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    import subprocess as _sp
    _sp.Popen = _with_timeout(_sp.Popen)
    R.subprocess.Popen = _sp.Popen
    phase3_dir, prefix = sys.argv[1], sys.argv[2]
    n_proc = int(sys.argv[3]) if len(sys.argv) > 3 else 12
    rest = sys.argv[4] if len(sys.argv) > 4 else None
    R.N_PROC = n_proc

    if rest == "cavity-probe":
        have = {p for p, _ in R.PROBE}
        R.PROBE = [p for p in NEW_PROBE if p[0] not in have]
        R.cavity_probe(phase3_dir, prefix)
        raise SystemExit(0)

    # read the committed probe table to pick each real receptor's mode
    import csv
    modes = {}
    probe = os.path.join(phase3_dir, "rdock", "phase3_rdock_cavity_probe.csv")
    seen = {}
    with open(probe) as fh:
        for r in csv.DictReader(fh):
            seen[r["receptor"]] = int(r["n_cavities"])
    for tgt, pdb, ref in EXT_REAL:
        n = seen.get(pdb)
        if n is None:
            raise SystemExit(f"{pdb} not in the cavity probe table; run cavity-probe first")
        if n > 0:
            modes[pdb] = ("blind", None)
        elif ref == "tetrad-face":
            modes[pdb] = ("tetrad-face", None)
        elif ref:
            modes[pdb] = ("reference", ref)
        else:
            raise SystemExit(f"{pdb} has no blind cavity and no declared fallback")
    jobs = build_jobs(modes)
    # REPLACE, never append: a substring filter such as "_rdock_" would otherwise match the
    # committed Phase 3 cells and re-dock them, overwriting tables that are the record.
    committed = {j[0] for j in R.JOBS}
    clash = [j[0] for j in jobs if j[0] in committed]
    if clash:
        raise SystemExit(f"extension job ids clash with committed cells: {clash}")
    R.JOBS = jobs
    print(f"N_PROC={R.N_PROC} timeout={SHARD_TIMEOUT}s; {len(jobs)} extension jobs; "
          f"real modes: " + ", ".join(f"{k}={v[0]}" for k, v in modes.items()), flush=True)
    R.main(phase3_dir, prefix, rest)
