#!/usr/bin/env python3
"""Decoy-receptor benchmark — receptor preparation.

Reuses phase3_prep_receptors.py with its logic untouched and only its receptor LIST extended
with the four new decoys pre-registered in ../prereg_decoy_benchmark.md §2. Preparation rules
(nucleic acid + channel cation kept, waters and additives dropped, model 1 of an NMR ensemble,
protonated at pH 7.4) are the committed script's and are not re-implemented here.

    python3 -I benchmark_prep_receptors.py <struct_cache_dir> <phase3_dir>
"""
import os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
P3 = os.path.abspath(os.path.join(HERE, "..", "..", "phase3_structures_docking", "scripts"))
sys.path.insert(0, P3)
import phase3_prep_receptors as P

NEW_DECOYS = [
    ("TPP_decoy", "decoy", "2GDI", "TPP riboswitch, a NON-quadruplex ROBIN RNA target "
     "with a genuine metabolite pocket; benchmark decoy 2"),
    ("SAM_ll_decoy", "decoy", "2QWY", "SAM-II riboswitch, NON-quadruplex ROBIN RNA target; "
     "benchmark decoy 3"),
    ("PreQ1_decoy", "decoy", "3Q50", "PreQ1 class I riboswitch, NON-quadruplex ROBIN RNA "
     "target; benchmark decoy 4"),
    ("MALAT1_decoy", "decoy", "4PLX", "MALAT1 ENE triple helix, NON-quadruplex ROBIN RNA "
     "target and NON-pocket: the pre-registered within-decoy control for the enclosure "
     "confound, prereg_decoy_benchmark.md §3"),
]

if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    have = {r[2] for r in P.RECEPTORS}
    P.RECEPTORS = list(P.RECEPTORS) + [r for r in NEW_DECOYS if r[2] not in have]
    print(f"{len(P.RECEPTORS)} receptors, {len(NEW_DECOYS)} new decoys appended")
    P.main(sys.argv[1], sys.argv[2])
