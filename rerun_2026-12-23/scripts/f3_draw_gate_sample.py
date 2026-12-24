"""Draw the pre-registered reference sample for Gates 1 and 2, and pull its sequences.

Gate 1 needs a generated model per reference.  Both usable builders are web
services with no API, so a human pastes each sequence by hand; 138 references is
not a hand-sized number.  This draws a stratified random sample with a fixed seed
BEFORE any model exists, so the sample cannot be chosen to flatter a generator.

    python3 -I f3_draw_gate_sample.py <reference_csv> <pdb_dir> <out_csv> [per_class] [seed]

Default: 10 per topology class, seed 0.  Sequences come from SEQRES records of the
deposited entry, which is the string a builder is given; coordinates are never read
here, so the sample and its sequences carry no coordinate information.
"""
import csv
import os
import random
import sys

THREE_TO_ONE = {"A": "A", "C": "C", "G": "G", "U": "U",
                "DA": "A", "DC": "C", "DG": "G", "DT": "T", "DU": "U",
                "ADE": "A", "CYT": "C", "GUA": "G", "URA": "U", "THY": "T"}


def seqres(path):
    """-> [(chain, sequence, kind)] from SEQRES, longest chain first."""
    chains = {}
    for line in open(path, errors="replace"):
        if not line.startswith("SEQRES"):
            continue
        ch = line[11]
        for tok in line[19:].split():
            chains.setdefault(ch, []).append(tok)
    out = []
    for ch, toks in chains.items():
        letters = [THREE_TO_ONE.get(t, "X") for t in toks]
        if letters.count("X") > 0.5 * len(letters):
            continue                      # protein or modified-heavy chain
        kind = "RNA" if "U" in letters else "DNA"
        out.append((ch, "".join(letters), kind))
    out.sort(key=lambda t: -len(t[1]))
    return out


def describe(pdb_dir, r):
    path = os.path.join(pdb_dir, r["pdb_id"] + ".pdb")
    chains = seqres(path) if os.path.exists(path) else []
    seq = chains[0][1] if chains else ""
    return {"pdb_id": r["pdb_id"], "topology_class": r["topology_class"],
            "n_tetrads": r["n_tetrads"],
            "n_polymer_chains": len(chains),
            "assembly": "monomeric" if len(chains) <= 1 else "multi-chain",
            "kind": chains[0][2] if chains else "",
            "length": len(seq), "n_modified": seq.count("X"),
            "buildable_from_sequence":
                "no, modified residues" if "X" in seq else
                ("no, no sequence read" if not seq else "yes"),
            "sequence": seq,
            "all_chain_sequences": ";".join("%s:%s" % (c, s) for c, s, _ in chains)}


def main(reference_csv, pdb_dir, out_csv, per_class=10, seed=0):
    per_class, seed = int(per_class), int(seed)
    refs = [r for r in csv.DictReader(open(reference_csv))
            if r["topology_class"] in ("parallel", "hybrid", "antiparallel")]

    # De-duplicate by sequence BEFORE drawing.  The raw RCSB pull is redundant --
    # five of the antiparallel entries are the same GGGGTTTTGGGG bimolecular
    # molecule -- and a sample drawn from it would score one molecule five times.
    # Granzhan & Mouawad reduced 353 structures to 218 non-redundant sequences
    # for the same reason.  Keep the alphabetically first entry per sequence.
    described = [describe(pdb_dir, r) for r in refs]
    seen, uniq, dropped = {}, [], []
    for d in sorted(described, key=lambda d: d["pdb_id"]):
        key = (d["topology_class"], d["all_chain_sequences"])
        if key in seen:
            dropped.append((d["pdb_id"], seen[key]))
            continue
        seen[key] = d["pdb_id"]
        uniq.append(d)
    print("references %d -> %d non-redundant by sequence (%d duplicates dropped)"
          % (len(described), len(uniq), len(dropped)))

    # The gate is scored on the population a single-sequence web builder can
    # actually be asked to build: one polymer chain, no modified residues.
    # Modified guanines are excluded on the published reason -- they force syn
    # configurations and are the counterexample class in Granzhan & Mouawad --
    # so a builder given the unmodified string cannot be fairly scored on them.
    pop = [d for d in uniq
           if d["assembly"] == "monomeric" and d["buildable_from_sequence"] == "yes"]
    print("buildable population %d of %d non-redundant "
          "(one chain, no modified residues)" % (len(pop), len(uniq)))
    for cls in ("parallel", "hybrid", "antiparallel"):
        print("  %-13s non-redundant %3d  buildable %3d"
              % (cls, sum(1 for d in uniq if d["topology_class"] == cls),
                 sum(1 for d in pop if d["topology_class"] == cls)))

    by_cls = {}
    for d in pop:
        by_cls.setdefault(d["topology_class"], []).append(d)
    rng = random.Random(seed)
    rows = []
    for cls in sorted(by_cls):
        pool = sorted(by_cls[cls], key=lambda d: d["pdb_id"])
        pick = rng.sample(pool, min(per_class, len(pool)))
        rows.extend(sorted(pick, key=lambda d: d["pdb_id"]))
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    n_mono = sum(1 for r in rows if r["assembly"] == "monomeric")
    n_build = sum(1 for r in rows if r["buildable_from_sequence"] == "yes")
    print("sample %d  (per class %d, seed %d)  -> %s" % (len(rows), per_class, seed, out_csv))
    for cls in sorted(by_cls):
        sub = [r for r in rows if r["topology_class"] == cls]
        print("  %-13s %2d drawn of %3d buildable  monomeric %2d  "
              "buildable-from-sequence %2d  median length %d"
              % (cls, len(sub), len(by_cls[cls]),
                 sum(1 for r in sub if r["assembly"] == "monomeric"),
                 sum(1 for r in sub if r["buildable_from_sequence"] == "yes"),
                 sorted(r["length"] for r in sub)[len(sub) // 2]))
    print("  monomeric %d of %d; buildable from unmodified sequence %d of %d"
          % (n_mono, len(rows), n_build, len(rows)))
    if dropped:
        print("  duplicates dropped: " + ", ".join("%s=%s" % d for d in dropped[:20]))


if __name__ == "__main__":
    main(*sys.argv[1:])
