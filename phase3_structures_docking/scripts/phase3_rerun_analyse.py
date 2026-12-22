"""Phase 3 re-run: the rDock gate, pose stability across structures, Phase 4b tags.

Pre-registered in ../prereg.md Addendum C (C.3 expectations E-C1 to E-C6).
Imports the metric functions from phase3_analyse.py so that nothing is computed
twice from two definitions.

    python3 -I phase3_rerun_analyse.py <phase3_dir> <phase2_cells_csv>

Writes to <phase3_dir>/tables/:
    phase3_rdock_gate.csv          one row per rDock cell, same gate as section 4
    phase3_rdock_agreement.csv     rDock vs Vina family vs heavy-atom count
    phase3_pose_stability.csv      top-pose region agreement between structures
    phase3_region_occupancy.csv    region mix per cell, and hits vs non-hits
    phase3_rdock_replicates.csv    same cell, second seed and 50 runs per ligand
    phase3_rdock_decoy.csv         quadruplex against the non-quadruplex decoy
"""
import csv
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from phase3_analyse import (auroc, auprc, ef_at, auprc_from_auroc, perm_null,
                            boot_ci, spearman, load, phase2_wtarget, residualise)

TOP_FRACTIONS = (0.01, 0.05, 0.10)

# Which Vina-arm cell each rDock cell is matched against: same receptor where one
# exists, so the two scoring functions are compared on the same structure.
VINA_MATCH = {
    "terra_3ibk_rdock_face_s1": "terra_3ibk_vinardo_s1",
    "ckit_2o3m_rdock_blind_s1": "ckit_2o3m_vinardo_s1",
    "kras_7x8m_rdock_ref_s1": "kras_7x8m_vina_s1",
    "kras_6t2g_rdock_blind_s1": "kras_6t2g_vinardo_s1",
    "terra_1csl_rdock_blind_s1": "terra_1csl_vina_s1",
    "ckit_4wo2_rdock_blind_s1": None,
    "ckit_1csl_rdock_blind_s1": "ckit_1csl_vinardo_s1",
    "kras_1csl_rdock_blind_s1": "kras_1csl_vinardo_s1",
}
# Repeats of one cell with a single thing changed: a second seed on the cell
# that passed, on the precedent section 3 set for the Vina gate cell (added
# after the pass was seen; C.2.4 records that), and the 50-runs-per-ligand
# convergence check that C.2.3 promised when the search was cut to 5.
# Each entry is (reference cell, repeat cell, what differs).
REPLICATE_PAIRS = [
    ("kras_6t2g_rdock_blind_s1", "kras_6t2g_rdock_blind_s2", "random seed"),
    ("ckit_2o3m_rdock_blind_s1", "ckit_2o3m_rdock_blind_n50_s1",
     "runs per ligand, 5 -> 50"),
]
# Decoy pairs for the rDock arm, in the form section 4 used for the Vina arm:
# the same ligands, the same program and settings, docked into 1CSL, one of
# ROBIN's own non-quadruplex RNA targets.  (quadruplex cell, decoy cell)
DECOY_PAIRS = [
    ("kras_6t2g_rdock_blind_s1", "kras_1csl_rdock_blind_s1"),
    ("kras_7x8m_rdock_ref_s1", "kras_1csl_rdock_blind_s1"),
    ("terra_3ibk_rdock_face_s1", "terra_1csl_rdock_blind_s1"),
    ("ckit_2o3m_rdock_blind_s1", "ckit_1csl_rdock_blind_s1"),
    ("ckit_4wo2_rdock_blind_s1", "ckit_1csl_rdock_blind_s1"),
]
# Phase 2's W-target unit name for each docked target.
P2_UNIT = {"TERRA": "TERRA", "CKIT": "CKIT", "KRAS": "KRAS"}
# Cavity mode per cell, from the prereg; carried into every table so that a
# blind cell is never silently compared with a site-placed one.
MODE = {"blind": "blind cavity", "reference": "site-placed (deposited ligand)",
        "tetrad-face": "site-placed (terminal tetrad)"}


def read_rdock(phase3_dir):
    """job_id -> {target, receptor, mode, rows: ligand_id -> (score, label)}"""
    out = {}
    rdir = os.path.join(phase3_dir, "rdock")
    if not os.path.isdir(rdir):
        return out
    for fn in sorted(os.listdir(rdir)):
        if not (fn.startswith("phase3_rdock_") and fn.endswith(".csv")):
            continue
        if fn == "phase3_rdock_cavities.csv":
            continue
        rows = {}
        meta = None
        for r in csv.DictReader(open(os.path.join(rdir, fn), newline="")):
            try:
                s = float(r["rxdock_score"])
            except (TypeError, ValueError, KeyError):
                continue
            rows[r["ligand_id"]] = (s, int(r["label"]))
            meta = (r["job_id"], r["target"], r["receptor"], r["cavity_mode"])
        if meta and rows:
            out[meta[0]] = {"target": meta[1], "receptor": meta[2],
                            "mode": meta[3], "rows": rows}
    return out


def metrics(y, s):
    """s is already oriented so that larger = predicted better binder."""
    n, npos = len(y), sum(y)
    base = npos / float(n)
    a = auroc(y, s)
    ap = auprc(y, s)
    lo, hi = boot_ci(y, s)
    null = perm_null(y, s)
    row = {"n": n, "n_pos": npos, "base_rate": round(base, 4),
           "auroc": round(a, 4), "auroc_ci_lo": round(lo, 4),
           "auroc_ci_hi": round(hi, 4),
           "auprc": round(ap, 4), "auprc_lift": round(ap / base, 4),
           "perm_null_lo": round(null["perm_p05"], 4),
           "perm_null_hi": round(null["perm_p95"], 4),
           "perm_null_median": round(null["perm_median"], 4),
           "perm_p_two_sided": round(null["perm_p_two_sided"], 4),
           "perm_direction": null["direction"]}
    for f in TOP_FRACTIONS:
        row["ef%d" % int(f * 100)] = round(ef_at(y, s, f), 4)
    row["top_decile_precision"] = round(row["ef10"] * base, 4)
    return row


def part_a_gate(phase3_dir, cells_csv, rdock, props=None):
    p2 = phase2_wtarget(cells_csv)
    out = []
    for job_id, j in sorted(rdock.items()):
        ids = sorted(j["rows"])
        # rxdock.score: more negative is better, so the ranking variable is its
        # negation, exactly as the Vina arm negates affinity.
        s = [-j["rows"][i][0] for i in ids]
        y = [j["rows"][i][1] for i in ids]
        if sum(y) in (0, len(y)):
            continue
        row = {"job_id": job_id, "program": "RxDock 0.1.0", "scoring": "rxdock.score",
               "target": j["target"], "receptor": j["receptor"],
               "cavity_mode": MODE.get(j["mode"], j["mode"]),
               "role": "DECOY receptor control" if j["receptor"] == "1CSL" else "gate"}
        row.update(metrics(y, s))
        ref = p2.get(P2_UNIT.get(j["target"], j["target"]))
        if ref:
            # Section 4's threshold, unchanged: Phase 2's per-target W-target
            # ECFP4 AUROC SEED MAXIMUM, and its lift converted to this base rate.
            conv = auprc_from_auroc(ref["auroc"], row["base_rate"]) / row["base_rate"]
            row["phase2_auroc_seed_max"] = round(ref["auroc_max"], 4)
            row["phase2_lift_at_this_base_rate"] = round(conv, 4)
            row["gate"] = ("PASS" if (row["auroc"] > ref["auroc_max"]
                                      and row["auprc_lift"] > conv) else "FAIL")
            # POST HOC, and labelled so everywhere (C.2.4): the same two thresholds
            # re-applied to the score with its linear dependence on heavy-atom
            # count removed.  This is context for how much a pass means.  It does
            # NOT re-decide the gate -- a pre-registered threshold is not raised
            # after a cell has cleared it.  The pre-registered verdict is `gate`.
            if props is not None:
                keep = [i for i in ids if i in props[j["target"]]]
                yy = [j["rows"][i][1] for i in keep]
                sr = residualise([-j["rows"][i][0] for i in keep],
                                 [props[j["target"]][i]["n_heavy"] for i in keep])
                if 0 < sum(yy) < len(yy):
                    ar = auroc(yy, sr)
                    br = sum(yy) / float(len(yy))
                    lr = auprc(yy, sr) / br
                    row["post_hoc_auroc_size_removed"] = round(ar, 4)
                    row["post_hoc_lift_size_removed"] = round(lr, 4)
                    row["post_hoc_clears_same_thresholds"] = (
                        "yes" if (ar > ref["auroc_max"] and lr > conv) else "no")
        else:
            row["phase2_auroc_seed_max"] = ""
            row["phase2_lift_at_this_base_rate"] = ""
            row["gate"] = "n/a"
            row["post_hoc_auroc_size_removed"] = ""
            row["post_hoc_lift_size_removed"] = ""
            row["post_hoc_clears_same_thresholds"] = "n/a"
        out.append(row)
    return out


def part_b_agreement(phase3_dir, rdock, vina, props):
    """E-C3: do the two programs agree with each other, or with ligand size?"""
    out = []
    for job_id, j in sorted(rdock.items()):
        match = VINA_MATCH.get(job_id)
        ids = sorted(j["rows"])
        rs = [-j["rows"][i][0] for i in ids]
        heavy = [props[j["target"]][i]["n_heavy"] for i in ids
                 if i in props[j["target"]]]
        row = {"rdock_job": job_id, "target": j["target"],
               "receptor": j["receptor"], "n": len(ids),
               "rho_rdock_vs_heavy_atoms": round(spearman(rs, heavy), 4)
               if len(heavy) == len(ids) else ""}
        if match and match in vina:
            v = vina[match]["rows"]
            shared = [i for i in ids if i in v]
            if len(shared) > 10:
                a = [-j["rows"][i][0] for i in shared]
                b = [-v[i][0] for i in shared]
                hv = [props[j["target"]][i]["n_heavy"] for i in shared]
                row["vina_job"] = match
                row["vina_scoring"] = vina[match]["scoring"]
                row["n_shared"] = len(shared)
                row["rho_rdock_vs_vina"] = round(spearman(a, b), 4)
                row["rho_vina_vs_heavy_atoms"] = round(spearman(b, hv), 4)
        out.append(row)
    return out


def part_e_controls(rdock, props):
    """Section 4's controls, applied to every rDock cell: can a trivial ligand
    property reproduce the cell, and does the cell survive removing size?"""
    out = []
    for job_id, j in sorted(rdock.items()):
        ids = [i for i in sorted(j["rows"]) if i in props[j["target"]]]
        y = [j["rows"][i][1] for i in ids]
        if sum(y) in (0, len(y)):
            continue
        s_ = [-j["rows"][i][0] for i in ids]
        heavy = [props[j["target"]][i]["n_heavy"] for i in ids]
        mw = [props[j["target"]][i]["mw"] for i in ids]
        rot = [props[j["target"]][i]["n_rot"] for i in ids]
        # ligand efficiency: rxdock.score per heavy atom, same orientation
        le = [a / h if h else 0.0 for a, h in zip(s_, heavy)]
        base = sum(y) / float(len(y))
        rows = [("rxdock.score", s_, 0), ("heavy_atoms", heavy, 0),
                ("heavy_atoms_negated", [-h for h in heavy], 0),
                ("mol_weight_negated", [-m for m in mw], 1),
                ("rotatable_bonds_negated", [-r for r in rot], 1),
                ("ligand_efficiency", le, 1),
                ("rxdock.score_minus_size", residualise(s_, heavy), 0)]
        for name, sc, post in rows:
            a = auroc(y, sc)
            ap = auprc(y, sc)
            out.append({"job_id": job_id, "target": j["target"],
                        "receptor": j["receptor"], "score": name,
                        "post_hoc": post, "n": len(y), "n_pos": sum(y),
                        "base_rate": round(base, 4), "auroc": round(a, 4),
                        "auprc_lift": round(ap / base, 4),
                        "ef10": round(ef_at(y, sc, 0.10), 4)})
    return out


def part_f_replicates(rdock):
    """One cell run twice with a single thing changed (C.2.3; section 3).  Reports
    the rank correlation between the two score vectors on the shared ligands, in
    the same form section 3 used for the Vina gate cell's seed check."""
    out = []
    for ref, rep, what in REPLICATE_PAIRS:
        row = {"reference_cell": ref, "repeat_cell": rep, "changed": what}
        if ref in rdock and rep in rdock:
            a_rows, b_rows = rdock[ref]["rows"], rdock[rep]["rows"]
            shared = sorted(set(a_rows) & set(b_rows))
            if len(shared) > 10:
                a = [-a_rows[i][0] for i in shared]
                b = [-b_rows[i][0] for i in shared]
                y = [a_rows[i][1] for i in shared]
                row.update({"n_shared": len(shared),
                            "rho": round(spearman(a, b), 4),
                            "auroc_reference": round(auroc(y, a), 4),
                            "auroc_repeat": round(auroc(y, b), 4),
                            "top_decile_precision_reference":
                                round(ef_at(y, a, 0.10) * sum(y) / len(y), 4),
                            "top_decile_precision_repeat":
                                round(ef_at(y, b, 0.10) * sum(y) / len(y), 4)})
        else:
            row["n_shared"] = ""
            row["note"] = "not scored yet" if rep not in rdock else "reference missing"
        out.append(row)
    return out


def part_g_decoy(rdock):
    """Section 4's Control 2, applied to the rDock arm: the same ligands docked
    into a non-quadruplex ROBIN RNA target.  Reports the AUROC gap and the rank
    correlation between the two score sets, and -- because section 4 judged its
    gaps against the width of the bootstrap CI -- that width, so the two arms
    are read by one convention."""
    out = []
    for q, d in DECOY_PAIRS:
        if q not in rdock or d not in rdock:
            continue
        qr, dr = rdock[q]["rows"], rdock[d]["rows"]
        shared = sorted(set(qr) & set(dr))
        if len(shared) < 10:
            continue
        a = [-qr[i][0] for i in shared]
        b = [-dr[i][0] for i in shared]
        y = [qr[i][1] for i in shared]
        aq, ad = auroc(y, a), auroc(y, b)
        cq, cd = boot_ci(y, a), boot_ci(y, b)
        out.append({"target": rdock[q]["target"],
                    "quadruplex_cell": q, "quadruplex_receptor": rdock[q]["receptor"],
                    "decoy_cell": d, "decoy_receptor": rdock[d]["receptor"],
                    "n_shared": len(shared),
                    "auroc_quadruplex": round(aq, 4), "auroc_decoy": round(ad, 4),
                    "gap": round(aq - ad, 4),
                    "ci_width_quadruplex": round(cq[1] - cq[0], 4),
                    "ci_width_decoy": round(cd[1] - cd[0], 4),
                    "gap_exceeds_both_ci_widths":
                        "yes" if (aq - ad) > max(cq[1] - cq[0], cd[1] - cd[0]) else "no",
                    "rho_quadruplex_vs_decoy": round(spearman(a, b), 4)})
    return out


def read_regions(phase3_dir):
    """job_id -> ligand_id -> top_region, for every tagged cell."""
    tab = os.path.join(phase3_dir, "tables")
    out = {}
    for fn in sorted(os.listdir(tab)):
        if not fn.startswith("phase3_pose_regions_"):
            continue
        job = fn[len("phase3_pose_regions_"):-4]
        d = {}
        rec = ""
        for r in csv.DictReader(open(os.path.join(tab, fn), newline="")):
            d[r["ligand_id"]] = r["top_region"]
            rec = r["receptor_pdb"]
        if d:
            out[job] = {"receptor": rec, "regions": d}
    return out


def agreement(a, b, seed=23):
    """Match rate on shared ligands, and the rate expected from each cell's own
    region mix alone (labels shuffled, 2000 draws)."""
    shared = sorted(set(a) & set(b))
    if len(shared) < 10:
        return None
    obs = sum(1 for i in shared if a[i] == b[i]) / float(len(shared))
    xa = [a[i] for i in shared]
    xb = [b[i] for i in shared]
    rng = random.Random(seed)
    null = []
    for _ in range(2000):
        rng.shuffle(xb)
        null.append(sum(1 for p, q in zip(xa, xb) if p == q) / float(len(shared)))
    null.sort()
    at_or_above = sum(1 for v in null if v >= obs)
    return {"n_shared": len(shared), "agreement": round(obs, 4),
            "null_median": round(null[len(null) // 2], 4),
            "null_p95": round(null[int(0.95 * len(null))], 4),
            "p_one_sided": round((at_or_above + 1) / float(len(null) + 1), 4)}


def part_c_stability(regions):
    """E-C4: top-pose region agreement between two structures of one target."""
    pairs = [
        ("CKIT", "ckit_2o3m_vinardo_s1", "ckit_4wo2_vinardo_s1",
         "same target, same scoring function, two structures"),
        ("CKIT", "ckit_2o3m_vinardo_s1", "ckit_1csl_vinardo_s1",
         "same ligands, decoy receptor (1CSL has no tetrad, so its region "
         "vocabulary is restricted by construction)"),
        ("TERRA", "terra_3ibk_vinardo_s1", "terra_1csl_vina_s1",
         "same ligands, decoy receptor; TERRA has no second validated "
         "structure because 2M18's tetrad count disagrees with its publication"),
        ("KRAS", "kras_7x8m_vina_s1", "kras_1csl_vina_s1",
         "same ligands, decoy receptor; 6T2G's tetrad count disagrees with "
         "its publication, so KRAS has no second validated structure"),
    ]
    out = []
    for target, ja, jb, note in pairs:
        if ja not in regions or jb not in regions:
            out.append({"target": target, "cell_a": ja, "cell_b": jb,
                        "note": note + " [NOT RUN]"})
            continue
        res = agreement(regions[ja]["regions"], regions[jb]["regions"])
        row = {"target": target, "cell_a": ja, "receptor_a": regions[ja]["receptor"],
               "cell_b": jb, "receptor_b": regions[jb]["receptor"], "note": note}
        if res:
            row.update(res)
        out.append(row)
    return out


def part_d_occupancy(phase3_dir, regions, vina):
    """Region mix per cell, split by ROBIN label. Phase 4b hypothesis generator
    only: the pose being tagged was chosen by the score the gate failed on."""
    labels = {}
    for job, j in vina.items():
        labels[job] = {i: v[1] for i, v in j["rows"].items()}
    cats = ["terminal_tetrad", "internal_tetrad", "loop", "flank",
            "groove_backbone", "non_quadruplex"]
    out = []
    for job in sorted(regions):
        regs = regions[job]["regions"]
        lab = labels.get(job, {})
        for cls, want in (("all", None), ("hit", 1), ("non-hit", 0)):
            ids = [i for i in regs if want is None or lab.get(i) == want]
            if not ids:
                continue
            row = {"job_id": job, "receptor": regions[job]["receptor"],
                   "class": cls, "n": len(ids)}
            for c in cats:
                row[c] = round(sum(1 for i in ids if regs[i] == c)
                               / float(len(ids)), 4)
            out.append(row)
    return out


def write(path, rows, order=None):
    if not rows:
        return
    keys = order or []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print("wrote %s (%d rows)" % (os.path.basename(path), len(rows)))


def main(phase3_dir, cells_csv):
    phase3_dir = os.path.abspath(phase3_dir)
    tab = os.path.join(phase3_dir, "tables")
    vina, props = load(phase3_dir)
    rdock = read_rdock(phase3_dir)
    regions = read_regions(phase3_dir)
    print("rDock cells with scores: %s" % (sorted(rdock) or "none yet"))

    gate = part_a_gate(phase3_dir, cells_csv, rdock, props)
    write(os.path.join(tab, "phase3_rdock_gate.csv"), gate,
          ["job_id", "program", "scoring", "target", "receptor", "cavity_mode",
           "role", "n", "n_pos", "base_rate", "auroc", "auroc_ci_lo",
           "auroc_ci_hi", "auprc", "auprc_lift", "top_decile_precision",
           "phase2_auroc_seed_max", "phase2_lift_at_this_base_rate", "gate",
           "post_hoc_auroc_size_removed", "post_hoc_lift_size_removed",
           "post_hoc_clears_same_thresholds"])
    for g in gate:
        print("  %-28s %-30s n=%3d base=%.3f AUROC=%.4f lift=%.3fx  gate=%s  "
              "post hoc, size removed, clears=%s"
              % (g["job_id"], g["cavity_mode"], g["n"], g["base_rate"],
                 g["auroc"], g["auprc_lift"], g["gate"],
                 g.get("post_hoc_clears_same_thresholds", "")))

    write(os.path.join(tab, "phase3_rdock_agreement.csv"),
          part_b_agreement(phase3_dir, rdock, vina, props))
    ctl = part_e_controls(rdock, props)
    write(os.path.join(tab, "phase3_rdock_controls.csv"), ctl)
    for r in ctl:
        if r["score"] in ("rxdock.score", "heavy_atoms_negated",
                          "rxdock.score_minus_size"):
            print("    %-30s %-24s AUROC=%.4f lift=%.3fx"
                  % (r["job_id"], r["score"], r["auroc"], r["auprc_lift"]))
    rep = part_f_replicates(rdock)
    write(os.path.join(tab, "phase3_rdock_replicates.csv"), rep,
          ["reference_cell", "repeat_cell", "changed", "n_shared", "rho",
           "auroc_reference", "auroc_repeat",
           "top_decile_precision_reference", "top_decile_precision_repeat",
           "note"])
    for r in rep:
        print("    repeat: %-30s changed %-22s rho=%s  AUROC %s -> %s"
              % (r["repeat_cell"], r["changed"], r.get("rho", "n/a"),
                 r.get("auroc_reference", "n/a"), r.get("auroc_repeat", "n/a")))
    dec = part_g_decoy(rdock)
    write(os.path.join(tab, "phase3_rdock_decoy.csv"), dec)
    for r in dec:
        print("    decoy: %-26s vs %-26s AUROC %.4f vs %.4f  gap %.4f  rho %.4f"
              % (r["quadruplex_cell"], r["decoy_cell"], r["auroc_quadruplex"],
                 r["auroc_decoy"], r["gap"], r["rho_quadruplex_vs_decoy"]))
    write(os.path.join(tab, "phase3_pose_stability.csv"), part_c_stability(regions))
    write(os.path.join(tab, "phase3_region_occupancy.csv"),
          part_d_occupancy(phase3_dir, regions, vina))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2])
