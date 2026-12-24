"""The decoy-receptor benchmark's deliverable: the win rate, not any individual gap.

Pre-registered in ../prereg_decoy_benchmark.md section 5, with Amendment 2 (cavity
mode is a column, and the win rate is additionally split by mode-matched
comparisons) and Amendment 3 (eight targets; the three pre-registered ones carry
the claim and the extension is a declared secondary).

Imports Phase 3's own `auroc` and `boot_ci` so the new numbers are commensurable
with the committed five rows of phase3_rdock_decoy.csv.

    python3 -I benchmark_winrate.py <phase3_dir> <out_dir>

Writes to <out_dir>/:
    benchmark_comparisons.csv   one row per real-receptor x decoy comparison
    benchmark_winrate.csv       the win rate in every pre-registered stratum
    benchmark_winrate.md        the same, as the write-up's tables
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
P3 = os.path.join(os.path.dirname(os.path.dirname(HERE)), "phase3_structures_docking",
                  "scripts")
sys.path.insert(0, P3)
from phase3_analyse import auroc, boot_ci, spearman          # noqa: E402
from phase3_rerun_analyse import read_rdock                  # noqa: E402

# The five decoys, from prereg section 2 (1CSL is Phase 3's own) and Amendment 1.
DECOYS = {"1CSL": "HIV-1 RRE IIB (ROBIN non-quadruplex)",
          "2GDI": "TPP riboswitch",
          "2QWY": "SAM-II riboswitch",
          "3Q50": "PreQ1 riboswitch",
          "4PLX": "MALAT1 ENE triple helix"}
# The three pre-registered targets carry the primary claim (Amendment 3).
PRIMARY_TARGETS = {"CKIT", "KRAS", "TERRA"}
# Receptors that are the right fold class but NOT the screened construct
# (Amendment 3).  Excluded from any win rate quoted as construct-exact.
NOT_CONSTRUCT_EXACT = {"6YY4", "1MYQ"}
# Repeat cells: the same receptor with one thing changed.  They are not extra
# comparisons; the s1 cell is the one the benchmark uses.
REPEAT_CELLS = {"kras_6t2g_rdock_blind_s2", "ckit_2o3m_rdock_blind_n50_s1"}
Z = 1.959963985


def wilson(k, n, z=Z):
    """Wilson score interval for k successes in n, the prereg's interval."""
    if n == 0:
        return (float("nan"), float("nan"), float("nan"))
    p = k / float(n)
    d = 1.0 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z / d * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (p, max(0.0, c - h), min(1.0, c + h))


def median(xs):
    s = sorted(xs)
    n = len(s)
    if not n:
        return float("nan")
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def comparisons(rdock):
    """Every (real receptor, decoy) pair on one target's own ligand set."""
    cells = {k: v for k, v in rdock.items() if k not in REPEAT_CELLS}
    by_target = {}
    for jid, c in cells.items():
        by_target.setdefault(c["target"], {"real": [], "decoy": []})
        side = "decoy" if c["receptor"] in DECOYS else "real"
        by_target[c["target"]][side].append(jid)
    out = []
    for tgt in sorted(by_target):
        for rj in sorted(by_target[tgt]["real"]):
            for dj in sorted(by_target[tgt]["decoy"]):
                qr, dr = cells[rj]["rows"], cells[dj]["rows"]
                shared = sorted(set(qr) & set(dr))
                if len(shared) < 10:
                    continue
                # rxdock score is an energy: lower is better, so negate.
                a = [-qr[i][0] for i in shared]
                b = [-dr[i][0] for i in shared]
                y = [qr[i][1] for i in shared]
                if not (0 < sum(y) < len(y)):
                    continue
                aq, ad = auroc(y, a), auroc(y, b)
                cq, cd = boot_ci(y, a), boot_ci(y, b)
                mq, md = cells[rj]["mode"], cells[dj]["mode"]
                out.append({
                    "target": tgt,
                    "stratum": "primary" if tgt in PRIMARY_TARGETS else "extension",
                    "real_cell": rj, "real_receptor": cells[rj]["receptor"],
                    "real_mode": mq,
                    "decoy_cell": dj, "decoy_receptor": cells[dj]["receptor"],
                    "decoy_mode": md,
                    "mode_matched": "yes" if mq == md else "no",
                    "construct_exact":
                        "no" if cells[rj]["receptor"] in NOT_CONSTRUCT_EXACT else "yes",
                    "n_shared": len(shared), "n_pos": sum(y),
                    "n_real_cell": len(qr), "n_decoy_cell": len(dr),
                    "auroc_real": round(aq, 4),
                    "auroc_real_ci_lo": round(cq[0], 4),
                    "auroc_real_ci_hi": round(cq[1], 4),
                    "auroc_decoy": round(ad, 4),
                    "auroc_decoy_ci_lo": round(cd[0], 4),
                    "auroc_decoy_ci_hi": round(cd[1], 4),
                    "gap_real_minus_decoy": round(aq - ad, 4),
                    "decoy_wins": "yes" if ad > aq else "no",
                    "gap_exceeds_both_ci_widths":
                        "yes" if abs(aq - ad) > max(cq[1] - cq[0], cd[1] - cd[0]) else "no",
                    "rho_real_vs_decoy": round(spearman(a, b), 4)})
    return out


def stratum(rows, name, note=""):
    k = sum(1 for r in rows if r["decoy_wins"] == "yes")
    n = len(rows)
    p, lo, hi = wilson(k, n)
    gaps = [r["gap_real_minus_decoy"] for r in rows]
    decisive = sum(1 for r in rows if r["gap_exceeds_both_ci_widths"] == "yes")
    return {"stratum": name, "n_comparisons": n, "decoy_wins": k,
            "win_rate": round(p, 4) if n else "",
            "wilson_lo": round(lo, 4) if n else "",
            "wilson_hi": round(hi, 4) if n else "",
            "excludes_0.5": ("yes" if (lo > 0.5 or hi < 0.5) else "no") if n else "",
            "median_gap_real_minus_decoy": round(median(gaps), 4) if n else "",
            "min_gap": round(min(gaps), 4) if n else "",
            "max_gap": round(max(gaps), 4) if n else "",
            "n_gaps_exceeding_both_ci_widths": decisive,
            "note": note}


def main(phase3_dir, out_dir):
    rdock = read_rdock(phase3_dir)
    comps = comparisons(rdock)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "benchmark_comparisons.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(comps[0].keys()))
        w.writeheader()
        w.writerows(comps)

    prim = [r for r in comps if r["stratum"] == "primary"]
    ext = [r for r in comps if r["stratum"] == "extension"]
    strata = [
        stratum(prim, "PRIMARY: 3 pre-registered targets",
                "prereg section 2; this figure carries the claim"),
        stratum(ext, "SECONDARY: extension targets", "Amendment 3"),
        stratum(comps, "pooled, all comparisons", "less controlled than the above"),
        stratum([r for r in comps if r["mode_matched"] == "yes"],
                "MODE-MATCHED, all targets",
                "Amendment 2: reported if it disagrees with pooled"),
        stratum([r for r in prim if r["mode_matched"] == "yes"],
                "mode-matched, primary targets", "Amendment 2"),
        stratum([r for r in comps if r["construct_exact"] == "yes"],
                "construct-exact only", "Amendment 3 excludes 6YY4 and 1MYQ"),
    ]
    for d in sorted(DECOYS):
        strata.append(stratum([r for r in comps if r["decoy_receptor"] == d],
                              "per decoy: %s" % d, DECOYS[d]))
    for t in sorted({r["target"] for r in comps}):
        rs = [r for r in comps if r["target"] == t]
        strata.append(stratum(rs, "per target: %s" % t, rs[0]["stratum"]))
    for m in ("blind cavity", "site-placed (deposited ligand)",
              "site-placed (terminal tetrad)"):
        rs = [r for r in comps if r["real_mode"] == m]
        if rs:
            strata.append(stratum(rs, "real receptor mode: %s" % m, ""))

    with open(os.path.join(out_dir, "benchmark_winrate.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(strata[0].keys()))
        w.writeheader()
        w.writerows(strata)

    lines = ["# Decoy-receptor benchmark — win rate", "",
             "Pre-registered in `prereg_decoy_benchmark.md` §5 + Amendments 2 and 3.",
             "The reported quantity is the win rate with its Wilson interval. "
             "No individual gap is a result.", "",
             "## Win rate by stratum", "",
             "| stratum | comparisons | decoy wins | win rate | 95% Wilson | excludes 0.5 | median gap (real − decoy) | gaps beyond both CI widths |",
             "|---|---|---|---|---|---|---|---|"]
    for s in strata:
        if not s["n_comparisons"]:
            continue
        lines.append("| %s | %d | %d | %.3f | %.3f – %.3f | **%s** | %+.4f | %d |" % (
            s["stratum"], s["n_comparisons"], s["decoy_wins"], s["win_rate"],
            s["wilson_lo"], s["wilson_hi"], s["excludes_0.5"],
            s["median_gap_real_minus_decoy"], s["n_gaps_exceeding_both_ci_widths"]))
    lines += ["", "## Every comparison", "",
              "| target | real receptor | mode | decoy | mode | n | AUROC real | AUROC decoy | gap | decoy wins |",
              "|---|---|---|---|---|---|---|---|---|---|"]
    for r in comps:
        lines.append("| %s | %s | %s | %s | %s | %d | %.4f | %.4f | %+.4f | %s |" % (
            r["target"], r["real_receptor"], r["real_mode"].split(" (")[0],
            r["decoy_receptor"], r["decoy_mode"].split(" (")[0], r["n_shared"],
            r["auroc_real"], r["auroc_decoy"], r["gap_real_minus_decoy"],
            r["decoy_wins"]))
    open(os.path.join(out_dir, "benchmark_winrate.md"), "w").write("\n".join(lines) + "\n")

    print("comparisons %d  (primary %d, extension %d)" % (len(comps), len(prim), len(ext)))
    for s in strata[:6]:
        if s["n_comparisons"]:
            print("  %-42s n=%-3d wins=%-3d rate=%.3f  [%.3f, %.3f]  excl0.5=%s"
                  % (s["stratum"], s["n_comparisons"], s["decoy_wins"], s["win_rate"],
                     s["wilson_lo"], s["wilson_hi"], s["excludes_0.5"]))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
