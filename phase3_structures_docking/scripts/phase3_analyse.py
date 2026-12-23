#!/usr/bin/env python3
"""Phase 3 -- score validation, controls and the gate decision.

Usage:
    python3 -I phase3_analyse.py <phase3_dir> <phase2_cells_csv>

Reads tables/phase3_docking_scores.csv and writes

    tables/phase3_score_validation.csv   one row per docking job
    tables/phase3_controls.csv           the pre-registered controls
    tables/phase3_gate.csv               the gate decision per target

Metric rule (repo README, Phase 4x): AUPRC with its base rate, or a lift over
it, with AUROC beside it.  Never AUROC alone, never AUPRC without its base rate.
Every rate here is the base rate OF THE DOCKED SET, which is far above the
screen's own base rate by construction -- every hit was docked and only a sample
of non-hits -- and both are printed side by side so neither can be quoted for
the other.

The comparator is fixed in prereg.md section 4: Phase 2's per-target `W-target`
ECFP4 cell, AUROC seed MAXIMUM, not mean.  Two things about that comparison have
to be said in the same breath as the number, and are written into the output:

  1. AUROC is prevalence-invariant, so comparing AUROCs across two sets with
     different base rates is legitimate.  AUPRC is not, so the Phase 2 lift is
     converted to this set's base rate before it is compared, under a binormal
     assumption that is stated in the output rather than buried.
  2. The two tasks DO NOT SHARE A NEGATIVE CLASS.  Phase 2's `W-target`
     negatives are the other G4 binders -- a hard negative set.  This phase's
     negatives are a random sample of library compounds that are not hits on
     this target, which are overwhelmingly compounds that bind nothing.  Ranking
     hits against random library compounds is the EASIER task, so the
     pre-registered bar is, if anything, lenient.  A failure against a lenient
     bar is still a failure; a pass would have needed this caveat weighed.
"""
import csv
import math
import os
import sys

TOP_FRACTIONS = (0.01, 0.05, 0.10)
N_PERM = 2000
N_BOOT = 2000


# --------------------------------------------------------------------------
# metrics
# --------------------------------------------------------------------------
def auroc(y, s):
    """Rank-based AUROC with ties averaged; s larger = more likely positive."""
    pairs = sorted(zip(s, y))
    ranks, i, n = [0.0] * len(pairs), 0, len(pairs)
    while i < n:
        j = i
        while j + 1 < n and pairs[j + 1][0] == pairs[i][0]:
            j += 1
        r = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[k] = r
        i = j + 1
    npos = sum(y)
    nneg = n - npos
    if npos == 0 or nneg == 0:
        return float("nan")
    rsum = sum(r for r, (_, lab) in zip(ranks, pairs) if lab == 1)
    return (rsum - npos * (npos + 1) / 2.0) / (npos * nneg)


def auprc(y, s):
    """Average precision; s larger = more likely positive.  Ties are broken by
    taking the whole tied block at once, so a constant score gives the base
    rate rather than a flattering number."""
    order = sorted(range(len(s)), key=lambda i: -s[i])
    npos = sum(y)
    if npos == 0:
        return float("nan")
    tp = fp = 0
    ap = 0.0
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and s[order[j + 1]] == s[order[i]]:
            j += 1
        block_pos = sum(y[order[k]] for k in range(i, j + 1))
        tp += block_pos
        fp += (j - i + 1) - block_pos
        if block_pos:
            ap += (tp / (tp + fp)) * block_pos
        i = j + 1
    return ap / npos


def ef_at(y, s, frac):
    """Enrichment factor: precision in the top `frac` over the base rate."""
    n = len(y)
    k = max(1, int(round(frac * n)))
    order = sorted(range(n), key=lambda i: -s[i])
    top = sum(y[i] for i in order[:k])
    base = sum(y) / n
    return (top / k) / base if base else float("nan")


def _phi(x):
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def _phi_inv(p):
    """Acklam's rational approximation; good to ~1e-9 over (0,1)."""
    if not 0.0 < p < 1.0:
        return float("nan")
    a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
         1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00]
    b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
         6.680131188771972e+01, -1.328068155288572e+01]
    c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
         -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00]
    d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
         3.754408661907416e+00]
    pl, ph = 0.02425, 1 - 0.02425
    if p < pl:
        q = math.sqrt(-2 * math.log(p))
        return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / \
               ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1)
    if p > ph:
        q = math.sqrt(-2 * math.log(1 - p))
        return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / \
               ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1)
    q = p - 0.5
    r = q * q
    return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / \
           (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1)


def auprc_from_auroc(a, base, steps=20000):
    """What AUPRC a ranking of this AUROC would give at this base rate.

    Binormal: positives ~ N(d,1), negatives ~ N(0,1), d = sqrt(2) * Phi^-1(AUROC).
    STATED, not hidden: this is a distributional assumption, used only to put
    Phase 2's lift and this phase's lift on one base rate.  The AUROC comparison
    beside it needs no such assumption.
    """
    if not (a == a) or not 0.0 < a < 1.0:
        return float("nan")
    d = math.sqrt(2.0) * _phi_inv(a)
    ap, prev_r = 0.0, 1.0
    for i in range(steps + 1):
        t = -8.0 + 16.0 * i / steps
        tpr = 1.0 - _phi(t - d)
        fpr = 1.0 - _phi(t)
        denom = base * tpr + (1 - base) * fpr
        prec = (base * tpr / denom) if denom > 0 else 1.0
        ap += prec * (prev_r - tpr) if i else 0.0
        prev_r = tpr
    return ap


def perm_null(y, s, n_perm=N_PERM, seed=7):
    import random
    rng = random.Random(seed)
    yy = list(y)
    obs = auroc(y, s)
    vals = []
    for _ in range(n_perm):
        rng.shuffle(yy)
        vals.append(auroc(yy, s))
    vals.sort()
    ge = sum(1 for v in vals if v >= obs)
    le = sum(1 for v in vals if v <= obs)
    hi_p = (ge + 1) / (n_perm + 1)
    lo_p = (le + 1) / (n_perm + 1)
    return {
        "perm_median": vals[len(vals) // 2],
        "perm_p05": vals[int(0.05 * len(vals))],
        "perm_p95": vals[int(0.95 * len(vals))],
        # one-sided upper: the pre-registered direction (docking ranks hits high)
        "perm_p": hi_p,
        # two-sided, because an AUROC BELOW the null is a real result here and a
        # one-sided test in the pre-registered direction would report it as p=1.
        "perm_p_two_sided": min(1.0, 2 * min(hi_p, lo_p)),
        "direction": "above_null" if obs > vals[len(vals) // 2] else "below_null",
    }


def boot_ci(y, s, n_boot=N_BOOT, seed=11):
    import random
    rng = random.Random(seed)
    n = len(y)
    vals = []
    for _ in range(n_boot):
        idx = [rng.randrange(n) for _ in range(n)]
        yy = [y[i] for i in idx]
        if 0 < sum(yy) < n:
            vals.append(auroc(yy, [s[i] for i in idx]))
    vals.sort()
    if not vals:
        return (float("nan"), float("nan"))
    return (vals[int(0.025 * len(vals))], vals[int(0.975 * len(vals))])


def spearman(a, b):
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
    ra, rb = rank(a), rank(b)
    n = len(ra)
    ma, mb = sum(ra) / n, sum(rb) / n
    num = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    da = math.sqrt(sum((x - ma) ** 2 for x in ra))
    db = math.sqrt(sum((y - mb) ** 2 for y in rb))
    return num / (da * db) if da and db else float("nan")


def residualise(score, covar):
    """score with its linear dependence on covar removed."""
    n = len(score)
    mx = sum(covar) / n
    my = sum(score) / n
    sxx = sum((x - mx) ** 2 for x in covar)
    if sxx == 0:
        return list(score)
    b = sum((x - mx) * (y - my) for x, y in zip(covar, score)) / sxx
    return [y - (my + b * (x - mx)) for x, y in zip(covar, score)]


# --------------------------------------------------------------------------
def load(phase3_dir):
    scores = {}
    path = os.path.join(phase3_dir, "tables", "phase3_docking_scores.csv")
    for r in csv.DictReader(open(path, newline="")):
        try:
            best = float(r["best_score"])
        except (TypeError, ValueError):
            continue
        scores.setdefault(r["job_id"], {"target": r["target"],
                                        "receptor": r["receptor_pdb"],
                                        "scoring": r["scoring"],
                                        "seed": r["seed"], "role": r["role"],
                                        "rows": {}})
        scores[r["job_id"]]["rows"][r["ligand_id"]] = (best, int(r["hit_label"]))
    props = {}
    lig_dir = os.path.join(phase3_dir, "ligands")
    for fn in sorted(os.listdir(lig_dir)):
        if not fn.endswith(".csv"):
            continue
        tgt = fn[len("phase3_ligands_"):-4]
        props[tgt] = {}
        for r in csv.DictReader(open(os.path.join(lig_dir, fn), newline="")):
            if r["status"] != "ok":
                continue
            props[tgt][r["ligand_id"]] = {
                "n_heavy": float(r["n_heavy"]), "mw": float(r["mw"]),
                "n_rot": float(r["n_rotatable"] or 0),
            }
    return scores, props


def phase2_wtarget(cells_csv):
    out = {}
    for r in csv.DictReader(open(cells_csv, newline="")):
        if r["task"] == "W-target" and r["representation"] == "ecfp" \
                and r["labels"] == "real" and r["auroc"]:
            out[r["unit"]] = {
                "auroc": float(r["auroc"]), "auroc_max": float(r["auroc_max"]),
                "auroc_min": float(r["auroc_min"]),
                "base_rate": float(r["base_rate"]),
                "auprc": float(r["auprc"]), "lift": float(r["auprc_lift"]),
                "n": float(r["n"]), "n_pos": float(r["n_pos"]),
                "ef10": float(r["ef10"]),
            }
    return out


SCREEN_BASE = {}        # filled from the ligand tables: hits / 19190


def main(phase3_dir, cells_csv):
    scores, props = load(phase3_dir)
    p2 = phase2_wtarget(cells_csv)
    tab = os.path.join(phase3_dir, "tables")

    rows, by_job = [], {}
    for job_id, j in sorted(scores.items()):
        ids = sorted(j["rows"])
        # smina reports affinity in kcal/mol: more negative is better, so the
        # score handed to every metric is the NEGATED affinity.
        s = [-j["rows"][i][0] for i in ids]
        y = [j["rows"][i][1] for i in ids]
        n, npos = len(y), sum(y)
        if npos == 0 or npos == n:
            continue
        base = npos / n
        a = auroc(y, s)
        ap = auprc(y, s)
        null = perm_null(y, s)
        lo, hi = boot_ci(y, s)
        row = {
            "job_id": job_id, "target": j["target"], "receptor_pdb": j["receptor"],
            "scoring": j["scoring"], "seed": j["seed"], "role": j["role"],
            "n": n, "n_pos": npos, "base_rate": round(base, 4),
            "auroc": round(a, 4), "auroc_ci_lo": round(lo, 4),
            "auroc_ci_hi": round(hi, 4),
            "auroc_perm_median": round(null["perm_median"], 4),
            "auroc_perm_p05": round(null["perm_p05"], 4),
            "auroc_perm_p95": round(null["perm_p95"], 4),
            "auroc_perm_p_onesided_up": round(null["perm_p"], 4),
            "auroc_perm_p_two_sided": round(null["perm_p_two_sided"], 4),
            "auroc_vs_null": null["direction"],
            "auprc": round(ap, 4),
            "auprc_lift": round(ap / base, 4),
            "auprc_norm": round((ap - base) / (1 - base), 4),
        }
        for f in TOP_FRACTIONS:
            row[f"ef{int(f * 100)}"] = round(ef_at(y, s, f), 4)
            row[f"prec{int(f * 100)}"] = round(ef_at(y, s, f) * base, 4)
        rows.append(row)
        by_job[job_id] = {"ids": ids, "s": s, "y": y, "target": j["target"],
                          "receptor": j["receptor"], "scoring": j["scoring"],
                          "seed": j["seed"], "role": j["role"]}

    if not rows:
        raise SystemExit("no complete job in phase3_docking_scores.csv yet")
    with open(os.path.join(tab, "phase3_score_validation.csv"), "w",
              newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # ---------------- controls -------------------------------------------
    ctrl = []
    for job_id, j in sorted(by_job.items()):
        pr = props.get(j["target"], {})
        if not all(i in pr for i in j["ids"]):
            continue
        heavy = [pr[i]["n_heavy"] for i in j["ids"]]
        y = j["y"]
        base = sum(y) / len(y)
        # control 1: ligand size alone
        a_heavy = auroc(y, heavy)
        ap_heavy = auprc(y, heavy)
        # and the docking score with its size dependence removed
        resid = residualise(j["s"], heavy)
        a_resid = auroc(y, resid)
        ap_resid = auprc(y, resid)
        ctrl.append({
            "job_id": job_id, "target": j["target"], "control": "ligand_size",
            "n": len(y), "base_rate": round(base, 4),
            "docking_auroc": round(auroc(y, j["s"]), 4),
            "docking_auprc_lift": round(auprc(y, j["s"]) / base, 4),
            "heavy_atom_auroc": round(a_heavy, 4),
            "heavy_atom_auprc_lift": round(ap_heavy / base, 4),
            "size_residual_auroc": round(a_resid, 4),
            "size_residual_auprc_lift": round(ap_resid / base, 4),
            "spearman_score_vs_heavy": round(spearman(j["s"], heavy), 4),
            "note": "score = -affinity; heavy-atom count used as the score "
                    "directly (larger = predicted binder)",
        })

    # Declared POST HOC, written here so it is labelled wherever it is read:
    # pre-registered control 1 names heavy-atom count only.  Molecular weight,
    # rotatable-bond count and ligand efficiency (-affinity per heavy atom) are
    # added because the size control came back below 0.5 -- i.e. the hits are
    # SMALLER than the sampled non-hits -- and the next question a reader asks is
    # whether any trivial property ranks these hits, not just that one.  They are
    # not part of the gate and do not change it.
    prop_rows = []
    for job_id, j in sorted(by_job.items()):
        pr = props.get(j["target"], {})
        if not all(i in pr for i in j["ids"]):
            continue
        y = j["y"]
        base = sum(y) / len(y)
        series = {
            "docking_score": j["s"],
            "heavy_atoms": [pr[i]["n_heavy"] for i in j["ids"]],
            "mol_weight": [pr[i]["mw"] for i in j["ids"]],
            "rotatable_bonds": [pr[i]["n_rot"] for i in j["ids"]],
            "ligand_efficiency": [sj / pr[i]["n_heavy"]
                                  for i, sj in zip(j["ids"], j["s"])],
        }
        for nm, s in series.items():
            prop_rows.append({
                "job_id": job_id, "target": j["target"], "score": nm,
                "post_hoc": int(nm not in ("docking_score", "heavy_atoms")),
                "n": len(y), "n_pos": sum(y), "base_rate": round(base, 4),
                "auroc": round(auroc(y, s), 4),
                "auprc": round(auprc(y, s), 4),
                "auprc_lift": round(auprc(y, s) / base, 4),
                "ef10": round(ef_at(y, s, 0.10), 4),
            })
    if prop_rows:
        with open(os.path.join(tab, "phase3_property_baselines.csv"), "w",
                  newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(prop_rows[0].keys()))
            w.writeheader()
            w.writerows(prop_rows)

    # control 2: decoy receptor, paired on the identical ligand set
    for job_id, j in sorted(by_job.items()):
        if "1csl" in job_id:
            continue
        decoy_id = None
        for k in by_job:
            if by_job[k]["target"] == j["target"] and "1CSL" in by_job[k]["receptor"] \
                    and by_job[k]["scoring"] == j["scoring"]:
                decoy_id = k
                break
        if decoy_id is None:
            continue
        d = by_job[decoy_id]
        shared = [i for i in j["ids"] if i in set(d["ids"])]
        if len(shared) < 20:
            continue
        si = {i: v for i, v in zip(j["ids"], j["s"])}
        di = {i: v for i, v in zip(d["ids"], d["s"])}
        yi = {i: v for i, v in zip(j["ids"], j["y"])}
        y = [yi[i] for i in shared]
        base = sum(y) / len(y)
        a_t = auroc(y, [si[i] for i in shared])
        a_d = auroc(y, [di[i] for i in shared])
        ctrl.append({
            "job_id": job_id, "target": j["target"], "control": "decoy_receptor",
            "n": len(shared), "base_rate": round(base, 4),
            "docking_auroc": round(a_t, 4),
            "docking_auprc_lift": round(auprc(y, [si[i] for i in shared]) / base, 4),
            "heavy_atom_auroc": round(a_d, 4),
            "heavy_atom_auprc_lift": round(auprc(y, [di[i] for i in shared]) / base, 4),
            "size_residual_auroc": "",
            "size_residual_auprc_lift": "",
            "spearman_score_vs_heavy": round(
                spearman([si[i] for i in shared], [di[i] for i in shared]), 4),
            "note": f"columns headed heavy_atom_* hold the DECOY ({decoy_id}) "
                    f"numbers here; spearman column is target vs decoy score",
        })

    # multi-structure stability and run-to-run agreement
    for a_id, b_id, kind in [
        ("terra_2m18_vinardo_s1", "terra_3ibk_vinardo_s1", "multi_structure"),
        ("terra_2m18_vinardo_s1", "terra_2m18_vinardo_s2", "seed_agreement"),
        ("terra_2m18_vinardo_s1", "terra_2m18_vinardo_s3", "seed_agreement"),
        ("terra_2m18_vinardo_s1", "terra_2m18_vina_s1", "scoring_function"),
        ("ckit_2o3m_vinardo_s1", "ckit_4wo2_vinardo_s1", "multi_structure"),
    ]:
        if a_id not in by_job or b_id not in by_job:
            continue
        A, B = by_job[a_id], by_job[b_id]
        sa = {i: v for i, v in zip(A["ids"], A["s"])}
        sb = {i: v for i, v in zip(B["ids"], B["s"])}
        shared = [i for i in A["ids"] if i in sb]
        if len(shared) < 20:
            continue
        ctrl.append({
            "job_id": f"{a_id} vs {b_id}", "target": A["target"],
            "control": kind, "n": len(shared), "base_rate": "",
            "docking_auroc": "", "docking_auprc_lift": "",
            "heavy_atom_auroc": "", "heavy_atom_auprc_lift": "",
            "size_residual_auroc": "", "size_residual_auprc_lift": "",
            "spearman_score_vs_heavy": round(
                spearman([sa[i] for i in shared], [sb[i] for i in shared]), 4),
            "note": "spearman column is the two jobs' scores against each other",
        })

    if ctrl:
        with open(os.path.join(tab, "phase3_controls.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(ctrl[0].keys()))
            w.writeheader()
            w.writerows(ctrl)

    # ---------------- redocking: translation or rotation? -----------------
    # A large RMSD with the same region label can mean two different failures:
    # the pose sits on the right face but turned (rotation in place), or it sits
    # somewhere else entirely (translation to another site).  Centroid distance
    # separates them, and it is read off the saved SDFs rather than re-docked.
    diag = []
    rd = os.path.join(phase3_dir, "docking", "redock")
    if os.path.isdir(rd):
        def centroid(sdf):
            lines = open(sdf, errors="replace").read().splitlines()
            if len(lines) < 4:
                return None
            try:
                natoms = int(lines[3][0:3])
            except ValueError:
                return None
            pts = []
            for k in range(natoms):
                ln = lines[4 + k]
                try:
                    x, y, z = float(ln[0:10]), float(ln[10:20]), float(ln[20:30])
                except ValueError:
                    continue
                if ln[31:34].strip() != "H":
                    pts.append((x, y, z))
            if not pts:
                return None
            return tuple(sum(p[i] for p in pts) / len(pts) for i in range(3))

        refs = {}
        for fn in sorted(os.listdir(rd)):
            if fn.endswith("_ref.sdf"):
                refs.setdefault(fn[:-len("_ref.sdf")].rsplit("_c", 1)[0],
                                []).append(centroid(os.path.join(rd, fn)))
        for fn in sorted(os.listdir(rd)):
            if not fn.endswith(".sdf") or fn.endswith("_ref.sdf") \
                    or fn.startswith("_tmp"):
                continue
            stem = fn[:-4]
            base = stem.rsplit("_c", 1)[0]
            c = centroid(os.path.join(rd, fn))
            cands = [x for x in refs.get(base, []) if x]
            if c is None or not cands:
                continue
            d = min(math.dist(c, x) for x in cands)
            diag.append({"pose_file": fn, "centroid_shift_A": round(d, 3)})
    if diag:
        with open(os.path.join(tab, "phase3_redock_pose_shift.csv"), "w",
                  newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(diag[0].keys()))
            w.writeheader()
            w.writerows(diag)

    # ---------------- the gate -------------------------------------------
    gate = []
    for job_id, j in sorted(by_job.items()):
        if "1csl" in job_id:
            continue
        tgt = j["target"]
        if tgt not in p2:
            continue
        c = p2[tgt]
        y, s = j["y"], j["s"]
        base = sum(y) / len(y)
        a = auroc(y, s)
        lift = auprc(y, s) / base
        # Phase 2's lift, converted to THIS set's base rate (binormal; stated).
        conv = auprc_from_auroc(c["auroc_max"], base) / base
        beats_auroc = a > c["auroc_max"]
        beats_lift = lift > conv
        gate.append({
            "job_id": job_id, "target": tgt, "receptor_pdb": j["receptor"],
            "role": j["role"],
            "docked_n": len(y), "docked_base_rate": round(base, 4),
            "docking_auroc": round(a, 4),
            "docking_auprc_lift": round(lift, 4),
            "phase2_wtarget_auroc": c["auroc"],
            "phase2_wtarget_auroc_max": c["auroc_max"],
            "phase2_wtarget_base_rate": round(c["base_rate"], 4),
            "phase2_wtarget_lift_as_published": c["lift"],
            "phase2_lift_converted_to_this_base_rate": round(conv, 4),
            "beats_auroc_seed_max": int(beats_auroc),
            "beats_converted_lift": int(beats_lift),
            "gate": "PASS" if (beats_auroc and beats_lift) else "FAIL",
        })
    if gate:
        with open(os.path.join(tab, "phase3_gate.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(gate[0].keys()))
            w.writeheader()
            w.writerows(gate)

    # ---------------- printed summary ------------------------------------
    print("\nSCORE VALIDATION  (score = -affinity; base rate is of the DOCKED set)")
    for r in rows:
        print(f"  {r['job_id']:26s} n={r['n']:4d} base={r['base_rate']:.4f}  "
              f"AUROC {r['auroc']:.4f} [{r['auroc_ci_lo']:.3f},{r['auroc_ci_hi']:.3f}] "
              f"{r['auroc_vs_null']} p2={r['auroc_perm_p_two_sided']:.4f} "
              f"(null {r['auroc_perm_p05']:.3f}-{r['auroc_perm_p95']:.3f})  "
              f"AUPRC {r['auprc']:.4f} = {r['auprc_lift']:.3f}x base  "
              f"top10% {r['prec10']:.3f}")
    print("\nCONTROLS")
    for c in ctrl:
        print(f"  {c['control']:16s} {c['job_id']:50s} n={c['n']:4d}  "
              + (f"dock AUROC {c['docking_auroc']}  other {c['heavy_atom_auroc']}  "
                 f"resid {c['size_residual_auroc']}  "
                 if c["docking_auroc"] != "" else "")
              + f"rho={c['spearman_score_vs_heavy']}")
    print("\nPROPERTY BASELINES  (* = declared post hoc)")
    for p in prop_rows:
        print(f"  {p['job_id']:26s} {p['score']:18s}{'*' if p['post_hoc'] else ' '} "
              f"AUROC {p['auroc']:.4f}  AUPRC {p['auprc']:.4f} = "
              f"{p['auprc_lift']:.3f}x base {p['base_rate']:.4f}")
    print("\nGATE  (prereg.md section 4)")
    for g in gate:
        print(f"  {g['target']:9s} {g['job_id']:26s}  AUROC {g['docking_auroc']:.4f} "
              f"vs Phase 2 seed max {g['phase2_wtarget_auroc_max']:.4f}  |  "
              f"lift {g['docking_auprc_lift']:.3f}x vs converted "
              f"{g['phase2_lift_converted_to_this_base_rate']:.3f}x  ->  {g['gate']}")
    print("\nwrote phase3_score_validation.csv, phase3_controls.csv, phase3_gate.csv")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2])
