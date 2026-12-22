#!/usr/bin/env python3
"""Decoy-receptor benchmark — docking driver.

Reuses phase3_rdock.py unchanged and only extends two of its lists: PROBE with the four new
decoys, and JOBS with the twelve new (target, decoy) cells pre-registered in
../prereg_decoy_benchmark.md §2. Protocol, scoring function, cavity defaults, shard size,
checkpointing and the ranking variable are the committed script's.

N_PROC is raised from 3 (the cloud container's four cores, one left for the Vina arm) to the
value given here, because this machine has 16 threads and nothing else is competing.

    python3 -I benchmark_rdock.py <phase3_dir> <rxdock_prefix> [n_proc] [job_filter|cavity-probe]
"""
import os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
P3 = os.path.abspath(os.path.join(HERE, "..", "..", "phase3_structures_docking", "scripts"))
sys.path.insert(0, P3)
import phase3_rdock as R

# (pdb, target) — the four new decoys, all non-quadruplex ROBIN RNA targets.
NEW_PROBE = [("2GDI", "non-G4 decoy"), ("2QWY", "non-G4 decoy"),
             ("3Q50", "non-G4 decoy"), ("4PLX", "non-G4 decoy")]

# (id fragment, pdb, cavity mode, reference ligand) — mode set by the committed cavity probe,
# per prereg_decoy_benchmark.md Amendment 1: blind where blind detection returns a cavity,
# declared site placement on the deposited cognate ligand where it returns none. That is the
# same rule Phase 3 applied to KRAS 7X8M, whose cavity was placed on deposited berberine.
DECOYS = [("2gdi", "2GDI", "reference", "TPP"),      # 7 cavities, 2990.88 A^3 -- see Amendment 2
          ("2qwy", "2QWY", "reference", "SAM"),     # 0 cavities -> deposited SAM
          ("3q50", "3Q50", "reference", "PRF"),     # 0 cavities -> deposited preQ1
          ("4plx", "4PLX", "reference", "A23")]     # 0 cavities -> deposited A23
TARGETS = [("ckit", "CKIT"), ("kras", "KRAS"), ("terra", "TERRA")]

NEW_JOBS = []
for tlow, TGT in TARGETS:
    for dlow, DPDB, MODE, REF in DECOYS:
        suffix = "blind" if MODE == "blind" else "ref"
        NEW_JOBS.append((
            f"{tlow}_{dlow}_rdock_{suffix}_s1", TGT, DPDB, MODE, REF,
            f"DECOY receptor, benchmark: {TGT} ligand set into {DPDB} ({MODE}), "
            f"prereg_decoy_benchmark.md section 2"))

SHARD_TIMEOUT = int(os.environ.get("SHARD_TIMEOUT", "1500"))


def _with_timeout(orig):
    """Prefix every rxcmd command with coreutils timeout.

    rxcmd 0.1.0 can hang indefinitely on a single ligand in a large multi-cavity blind search
    (CKIT L00068 into 2GDI ran 35 min against ~30 s for its shard-mates). The committed driver
    waits on its children, so one hang stalls the queue. A shard killed by timeout writes no
    .done and is retried by the next pass; a shard that hangs every pass loses its ligands, and
    they are reported as unscored rather than silently dropped.
    """
    def wrapped(cmd, *a, **kw):
        if isinstance(cmd, list) and cmd and cmd[0].endswith("rxcmd"):
            cmd = ["timeout", "-s", "KILL", str(SHARD_TIMEOUT)] + cmd
        return orig(cmd, *a, **kw)
    return wrapped


if __name__ == "__main__":
    import subprocess as _sp
    _sp.Popen = _with_timeout(_sp.Popen)
    R.subprocess.Popen = _sp.Popen
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    phase3_dir, prefix = sys.argv[1], sys.argv[2]
    n_proc = int(sys.argv[3]) if len(sys.argv) > 3 else 12
    rest = sys.argv[4] if len(sys.argv) > 4 else None
    R.N_PROC = n_proc
    have = {p for p, _ in R.PROBE}
    R.PROBE = list(R.PROBE) + [p for p in NEW_PROBE if p[0] not in have]
    ids = {j[0] for j in R.JOBS}
    R.JOBS = list(R.JOBS) + [j for j in NEW_JOBS if j[0] not in ids]
    print(f"N_PROC={R.N_PROC}; {len(R.JOBS)} jobs ({len(NEW_JOBS)} new); "
          f"{len(R.PROBE)} probe receptors", flush=True)
    if rest == "cavity-probe":
        R.cavity_probe(phase3_dir, prefix)
    else:
        R.main(phase3_dir, prefix, rest)
