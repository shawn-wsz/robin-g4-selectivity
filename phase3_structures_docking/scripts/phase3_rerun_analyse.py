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
"""
import csv
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from phase3_analyse import (auroc, auprc, ef_at, auprc_from_auroc, perm_null,
                            boot_ci, spearman, load, phase2_wtarget)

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


def part_a_gate(phase3_dir, cells_csv, rdock):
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
        else:
            row["phase2_auroc_seed_max"] = ""
            row["phase2_lift_at_this_base_rate"] = ""
            row["gate"] = "n/a"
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

    gate = part_a_gate(phase3_dir, cells_csv, rdock)
    write(os.path.join(tab, "phase3_rdock_gate.csv"), gate,
          ["job_id", "program", "scoring", "target", "receptor", "cavity_mode",
           "role", "n", "n_pos", "base_rate", "auroc", "auroc_ci_lo",
           "auroc_ci_hi", "auprc", "auprc_lift", "top_decile_precision",
           "phase2_auroc_seed_max", "phase2_lift_at_this_base_rate", "gate"])
    for g in gate:
        print("  %-28s %-22s n=%3d base=%.3f AUROC=%.4f lift=%.3fx  %s"
              % (g["job_id"], g["cavity_mode"], g["n"], g["base_rate"],
                 g["auroc"], g["auprc_lift"], g["gate"]))

    write(os.path.join(tab, "phase3_rdock_agreement.csv"),
          part_b_agreement(phase3_dir, rdock, vina, props))
    write(os.path.join(tab, "phase3_pose_stability.csv"), part_c_stability(regions))
    write(os.path.join(tab, "phase3_region_occupancy.csv"),
          part_d_occupancy(phase3_dir, regions, vina))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2])
