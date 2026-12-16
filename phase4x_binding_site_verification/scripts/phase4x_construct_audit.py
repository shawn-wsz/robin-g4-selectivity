#!/usr/bin/env python3
"""Phase 4x audit A1 + A3 + A5: is the G-quadruplex label structurally defensible?

Reads only the public ROBIN release. Writes three tables and one JSON summary.

    python3 -I phase4x_construct_audit.py <robin_repo_dir> <out_dir>

A1  Construct folding plausibility. Per target: length, %G, G-tract census,
    G4Hunter score, and whether four G-tracts with loops of 1-7 nt exist, which
    is the minimum a canonical intramolecular quadruplex needs. A construct that
    fails this cannot fold an intramolecular G4 as written; it can still form a
    dimer, a two-tetrad fold, or nothing.
A3  Label-confound test. Does per-target hit rate track G-richness, length or
    G4Hunter score rather than the declared structure class? If it tracks
    composition, "binds a G-quadruplex" is partly "binds a G-rich oligo".
A5  Label overlap. Pairwise 6-mer Jaccard between the 15 quadruplex constructs,
    to show the targets are distinct sequences and not near-duplicates.

G4Hunter follows Bedrat, Lacroix and Mergny, Nucleic Acids Research 2016,
44:1746 (doi:10.1093/nar/gkw006): each base in a G-run of length n scores
+min(n,4), each base in a C-run scores -min(n,4), others 0, and the score is the
mean over the sequence. Their reported working threshold is |score| >= 1.2.
"""
import csv
import json
import os
import re
import sys

G4HUNTER_THRESHOLD = 1.2   # Bedrat 2016
MAX_LOOP = 7               # loops longer than this are rare in solved structures
KMER = 6


def clean(seq):
    """ROBIN sequence field -> bare nucleotides. ENE_A9 is two strands joined by
    the word 'and'; RRE2B_MeA carries (m6A) for a methylated adenosine."""
    s = seq.replace("(m6A)", "A").replace(" and ", "")
    return re.sub(r"[^ACGUTacgut]", "", s).upper()


def g4hunter(seq):
    s = seq.replace("U", "T")
    sc = []
    for m in re.finditer(r"G+|C+|[^GC]+", s):
        t, n = m.group(), len(m.group())
        sc += [min(n, 4)] * n if t[0] == "G" else ([-min(n, 4)] * n if t[0] == "C" else [0] * n)
    return sum(sc) / len(sc)


def tracts(seq, minlen):
    s = seq.replace("U", "T")
    return [(m.start(), len(m.group())) for m in re.finditer(r"G{%d,}" % minlen, s)]


def intramolecular(seq, minlen, max_loop=MAX_LOOP):
    """Four consecutive G-tracts of >= minlen with every intervening loop 1..max_loop."""
    ts = tracts(seq, minlen)
    for i in range(len(ts) - 3):
        w = ts[i:i + 4]
        loops = [w[j + 1][0] - (w[j][0] + w[j][1]) for j in range(3)]
        if all(1 <= L <= max_loop for L in loops):
            return True, min(t[1] for t in w), loops
    return False, None, None


def kmers(seq, k=KMER):
    s = seq.replace("U", "T")
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def spearman(x, y):
    """Spearman rho and a normal-approximation two-sided p, no SciPy needed."""
    import math

    def rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1.0
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r

    rx, ry = rank(x), rank(y)
    n = len(x)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = (sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry)) ** 0.5
    rho = num / den if den else float("nan")
    if n > 3 and abs(rho) < 1:
        t = rho * ((n - 2) / (1 - rho ** 2)) ** 0.5
        z = abs(t) / (1 + t * t / (4 * (n - 2))) ** 0.5      # crude t -> z
        p = math.erfc(z / 2 ** 0.5)
    else:
        p = float("nan")
    return rho, p


def median(v):
    v = sorted(v)
    n = len(v)
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2.0


def main(robin_dir, out_dir):
    smm = os.path.join(robin_dir, "SMM_full_results")
    seqrows = list(csv.DictReader(open(os.path.join(smm, "SMM_Sequence_Table_hit_rates.csv"))))
    hitrows = list(csv.DictReader(open(os.path.join(smm, "SMM_Target_Hits.csv"))))
    os.makedirs(out_dir, exist_ok=True)

    hit_cols = [c for c in hitrows[0] if c.endswith("_hit")]
    screened = {}
    for c in hit_cols:
        vals = [r[c] for r in hitrows if r[c] not in ("", None)]
        screened[c[:-4]] = (len(vals), sum(1 for v in vals if float(v) == 1))

    rec = []
    for r in seqrows:
        t = r["Nucleic Acid Target"]
        assert t in screened, "no %s_hit column for target %s" % (t, t)
        s = clean(r["Sequence (5' to 3')"])
        n_scr, n_hit = screened[t]
        ok3, tet3, loops3 = intramolecular(s, 3)
        ok2, tet2, loops2 = intramolecular(s, 2)
        rec.append({
            "target": t,
            "biomolecule_type": r["Biomolecule Type"],
            "structure_class": r["Structure Type"],
            "is_g4_label": int(r["Structure Type"] == "G-quadruplex"),
            "length": len(s),
            "pct_G": round(100.0 * s.count("G") / len(s), 1),
            "pct_GC": round(100.0 * (s.count("G") + s.count("C")) / len(s), 1),
            "g4hunter": round(g4hunter(s), 3),
            "g4hunter_over_threshold": int(g4hunter(s) >= G4HUNTER_THRESHOLD),
            "n_tracts_G2": len(tracts(s, 2)),
            "n_tracts_G3": len(tracts(s, 3)),
            "tract_lengths_G3": "|".join(str(l) for _, l in tracts(s, 3)),
            "intramolecular_4x_G3": int(ok3),
            "tetrads_if_G3": tet3,
            "loops_if_G3": "|".join(str(l) for l in loops3) if loops3 else "",
            "intramolecular_4x_G2": int(ok2),
            "n_screened": n_scr,
            "n_hits": n_hit,
            "hit_rate_pct": round(100.0 * n_hit / n_scr, 3),
        })

    with open(os.path.join(out_dir, "phase4x_construct_audit.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rec[0]))
        w.writeheader()
        w.writerows(rec)

    # --- A3: hit rate against composition, all 36 targets and the 15 G4s alone
    y = [d["hit_rate_pct"] for d in rec]
    corr = []
    for name in ("length", "pct_G", "pct_GC", "g4hunter", "n_tracts_G3", "is_g4_label"):
        rho, p = spearman([float(d[name]) for d in rec], y)
        corr.append({"set": "all_36", "variable": name, "n": len(rec),
                     "spearman_rho": round(rho, 3), "p_two_sided": round(p, 4)})
    g4 = [d for d in rec if d["is_g4_label"]]
    yg = [d["hit_rate_pct"] for d in g4]
    for name in ("length", "pct_G", "pct_GC", "g4hunter", "n_tracts_G3", "n_screened"):
        rho, p = spearman([float(d[name]) for d in g4], yg)
        corr.append({"set": "g4_15", "variable": name, "n": len(g4),
                     "spearman_rho": round(rho, 3), "p_two_sided": round(p, 4)})
    with open(os.path.join(out_dir, "phase4x_hitrate_confound.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(corr[0]))
        w.writeheader()
        w.writerows(corr)

    # --- A5: are any two quadruplex constructs near-duplicates?
    seqs = {d["target"]: clean([r for r in seqrows
                                if r["Nucleic Acid Target"] == d["target"]][0]["Sequence (5' to 3')"])
            for d in g4}
    names = sorted(seqs)
    pairs = []
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = kmers(seqs[names[i]]), kmers(seqs[names[j]])
            pairs.append({"target_a": names[i], "target_b": names[j],
                          "kmer_jaccard_k%d" % KMER: round(len(a & b) / len(a | b), 4)})
    pairs.sort(key=lambda d: -d["kmer_jaccard_k%d" % KMER])
    with open(os.path.join(out_dir, "phase4x_label_overlap.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pairs[0]))
        w.writeheader()
        w.writerows(pairs)

    nong4 = [d for d in rec if not d["is_g4_label"]]
    summary = {
        "n_targets": len(rec),
        "g4hunter_threshold": G4HUNTER_THRESHOLD,
        "max_loop_allowed": MAX_LOOP,
        "g4_label": {
            "n": len(g4),
            "intramolecular_4x_G3": sorted(d["target"] for d in g4 if d["intramolecular_4x_G3"]),
            "not_intramolecular_4x_G3": sorted(d["target"] for d in g4 if not d["intramolecular_4x_G3"]),
            "below_g4hunter_threshold": sorted(d["target"] for d in g4 if not d["g4hunter_over_threshold"]),
            "hit_rate_pct_median": round(median(yg), 3),
        },
        "non_g4_label": {
            "n": len(nong4),
            "above_g4hunter_threshold": sorted(d["target"] for d in nong4 if d["g4hunter_over_threshold"]),
            "intramolecular_4x_G3": sorted(d["target"] for d in nong4 if d["intramolecular_4x_G3"]),
            "intramolecular_4x_G2": sorted(d["target"] for d in nong4 if d["intramolecular_4x_G2"]),
            "max_g4hunter": max(d["g4hunter"] for d in nong4),
            "hit_rate_pct_median": round(median([d["hit_rate_pct"] for d in nong4]), 3),
        },
        "label_overlap": {
            "k": KMER,
            "max_jaccard": pairs[0]["kmer_jaccard_k%d" % KMER],
            "max_pair": [pairs[0]["target_a"], pairs[0]["target_b"]],
            "median_jaccard": round(median([p["kmer_jaccard_k%d" % KMER] for p in pairs]), 4),
        },
        "hitrate_confound": corr,
    }
    with open(os.path.join(out_dir, "phase4x_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
