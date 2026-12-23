#!/usr/bin/env python3
"""Phase 4 / 4b -- the named interaction terms, per ligand per receptor.

Usage:
    python3 -I phase4_features.py <phase3_dir> <phase4_dir> <job_id> <TARGET> <PDB> \
        [--permute SEED] [--label <ROBIN_TARGET> --robin <robin_repo_dir>]

Implements `../phase4x_binding_site_verification/prereg.md` section 4 over the
poses Phase 3 produced, under the region partition `phase4_regions.py` derives.
Every descriptor is computed over **all retained poses** and written as mean,
min and max (prereg section 2.3, `phase4x` section 4 rule 1); the top-pose value
is kept beside it so that the Phase 3 region tables can be reproduced exactly.

`--permute SEED` recomputes everything under a permuted residue-to-region map:
the pre-registered region-permutation null of `phase4x` section 4 rule 3 and
Phase 4 prereg E4-2.  The permutation is of the LABELS on the structure, not of
the finished features, so a feature that survives it is a contact-count effect
and not a region effect.

TWO DECLARED SUBSTITUTIONS, stated before use and reported as substitutions:

  1. `phase4x` section 4 names **ProLIF**.  ProLIF needs an explicit-hydrogen
     receptor typed as a nucleic acid; the only protonated receptor this
     pipeline has is Open Babel's output, whose PDB writer renames residues
     (7SXP's whole chain became UNL) -- the exact fault that silently broke
     Phase 3's tetrad finder.  Rather than type a renamed file, the geometric
     criteria `phase4x` section 4 states are implemented here directly, on
     `_heavy.pdb`, which keeps the deposited residue and atom names and so is
     the only file in which O2' can be told from OP1.
  2. Because the receptor carries no hydrogens, the two directions of a hydrogen
     bond are not the same measurement and are never pooled silently:
       * `hb_ligdon_*`  ligand donor-H...receptor acceptor, the full criterion
         of `phase4x` section 4: D...A <= 3.5 A and D-H...A >= 130 degrees.
       * `hb_recdon_*`  receptor donor...ligand acceptor, heavy-atom distance
         <= 3.5 A only.  **A donor-acceptor contact, not an angle-checked
         hydrogen bond**, and results.md says so wherever it appears.
     The 2'-OH term is written in both forms for that reason.

No docking score is read anywhere in this file.
"""
import csv
import math
import os
import random
import sys

import numpy as np

CONTACT_CUTOFF = 4.0
HB_CUTOFF = 3.5
HB_ANGLE = 130.0
PROBE = 1.4
SASA_POINTS = 92
CORE = ("terminal_tetrad", "internal_tetrad")

VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "F": 1.47,
       "CL": 1.75, "BR": 1.85, "I": 1.98, "K": 2.75, "NA": 2.27, "H": 1.09}
METALS = {"K", "NA", "MG", "CA", "SR", "BA", "TL"}
PHOSPHATE_ATOMS = {"P", "OP1", "OP2", "O1P", "O2P", "O5'", "O3'"}
RIBOSE_2OH = {"O2'"}
SUGAR_OTHER = {"O4'", "C1'", "C2'", "C3'", "C4'", "C5'"}
BACKBONE = PHOSPHATE_ATOMS | SUGAR_OTHER | RIBOSE_2OH
# Nucleobase nitrogens carrying a hydrogen in the canonical tautomer, so able to
# donate; every other base N/O can accept.
BASE_DONORS = {"N1", "N2", "N3", "N4", "N6"}
HB_KEYS = ("core", "loop", "flank", "groove_backbone", "non_quadruplex",
           "base", "2OH", "phosphate", "sugar")


def unit_sphere(n):
    """Deterministic Fibonacci sphere; no RNG in the descriptor path."""
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = math.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.cos(theta) * np.sin(phi),
                     np.sin(theta) * np.sin(phi), np.cos(phi)], axis=1)


SPHERE = unit_sphere(SASA_POINTS)


def read_receptor(path):
    """Every deposited atom, hydrogens included, with a heavy-atom mask.

    `<PDB>_heavy.pdb` is the receptor BEFORE Open Babel re-protonation, not a
    hydrogen-stripped file: an NMR entry deposits its own hydrogens and they are
    in there (7X8M: 778 atoms, 508 of them heavy).  Phase 3's `cmd_classify`
    read this file without filtering, so its published region counts include
    those hydrogens.  Both conventions are therefore computed and both are
    named: `rec_contacts_*` reproduces Phase 3 atom for atom, `lig_contacts_*`
    is the prereg's own definition over heavy atoms.  Atom names are normalised
    the way Phase 3 normalised them (" and * to ') so the two agree.
    """
    ch, resi, resn, name, el, xyz, heavy = [], [], [], [], [], [], []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        e = (line[76:78].strip() or line[12:16].strip()[:1]).upper()
        heavy.append(e != "H")
        ch.append(line[21])
        resi.append(line[22:27].strip())
        resn.append(line[17:20].strip())
        name.append(line[12:16].strip().replace('"', "'").replace("*", "'"))
        el.append(e)
        xyz.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return {"chain": ch, "resi": resi, "resn": resn, "name": name,
            "element": el, "xyz": np.array(xyz, dtype=float),
            "heavy": np.array(heavy, dtype=bool)}


def pooled(reg):
    if reg in CORE:
        return reg
    if reg.startswith("loop") or reg == "bulge":
        return "loop"
    return reg


def atom_labels(rec, residue_region):
    """Atom-level region. A backbone atom of a tetrad residue is groove_backbone
    -- Phase 3's rule, kept so the two partitions compare atom for atom."""
    raw, pool, missing = [], [], 0
    for i in range(len(rec["name"])):
        key = (rec["chain"][i], rec["resi"][i])
        r = residue_region.get(key) or None     # an EMPTY label is missing too
        if r is None:
            missing += 1
            raw.append("unassigned")
            pool.append("unassigned")
            continue
        p = pooled(r)
        if rec["name"][i] in BACKBONE and p in CORE:
            r = p = "groove_backbone"
        raw.append(r)
        pool.append(p)
    return raw, pool, missing


def tetrad_frames(rec, reg_atom, reg_pooled):
    """Centroid and normal of each terminal-tetrad face, plus the cations.

    Fitted by SVD to the base atoms of the residues ElTetrado calls terminal,
    recomputed here so the two annotators share no code.
    """
    term_base = [rec["xyz"][i] for i in range(len(rec["name"]))
                 if rec["heavy"][i] and reg_atom[i] == "terminal_tetrad"
                 and rec["name"][i] not in BACKBONE]
    core_pts = [rec["xyz"][i] for i in range(len(rec["name"]))
                if rec["heavy"][i] and (reg_pooled[i] in CORE
                                        or reg_pooled[i] == "groove_backbone")]
    frames = []
    if len(term_base) >= 4:
        pts = np.array(term_base)
        cpts = np.array(core_pts) if len(core_pts) >= 4 else pts
        axis = np.linalg.svd(cpts - cpts.mean(0))[2][0]
        proj = (pts - pts.mean(0)) @ axis
        groups = [pts[proj >= 0], pts[proj < 0]] if (proj.max() - proj.min()) > 3.0 \
            else [pts]
        for g in groups:
            if len(g) < 4:
                continue
            c = g.mean(0)
            n = np.linalg.svd(g - c)[2][2]
            frames.append((c, n / np.linalg.norm(n)))
    cations = [rec["xyz"][i] for i in range(len(rec["element"]))
               if rec["element"][i] in METALS and rec["name"][i] not in BACKBONE
               and rec["resn"][i] not in ("DA", "DC", "DG", "DT", "A", "C", "G",
                                          "U", "T")]
    return frames, (np.array(cations) if cations else np.zeros((0, 3)))


def cross2(a, b):
    """2-D scalar cross product. numpy 2.x removed the 2-D case of np.cross,
    which raised here rather than returning a wrong number -- a loud failure,
    kept loud by writing the arithmetic out."""
    return float(a[0] * b[1] - a[1] * b[0])


def polygon_area(poly):
    if len(poly) < 3:
        return 0.0
    x, y = poly[:, 0], poly[:, 1]
    return 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def convex_hull_2d(pts):
    if len(pts) < 3:
        return np.asarray(pts, dtype=float)
    p = np.asarray(pts, dtype=float)
    p = p[np.lexsort((p[:, 1], p[:, 0]))]

    def half(ps):
        h = []
        for q in ps:
            while len(h) >= 2 and cross2(h[-1] - h[-2], q - h[-2]) <= 0:
                h.pop()
            h.append(q)
        return h[:-1]
    hull = half(p) + half(p[::-1])
    return np.array(hull) if len(hull) >= 3 else p


def clip_convex(subject, clip):
    """Sutherland-Hodgman intersection of two convex polygons."""
    if len(subject) < 3 or len(clip) < 3:
        return np.zeros((0, 2))
    out = np.asarray(subject, dtype=float)
    for i in range(len(clip)):
        a, b = clip[i], clip[(i + 1) % len(clip)]
        edge = b - a
        new = []
        for j in range(len(out)):
            p, q = out[j], out[(j + 1) % len(out)]
            sp = cross2(edge, p - a)
            sq = cross2(edge, q - a)
            if sp >= 0:
                new.append(p)
            if (sp > 0) != (sq > 0):
                dv = q - p
                den = cross2(edge, dv)
                if abs(den) > 1e-12:
                    new.append(p + dv * (cross2(edge, a - p) / den))
        if len(new) < 3:
            return np.zeros((0, 2))
        out = np.array(new)
    return out


def pose_descriptors(mol_xyz, mol_el, arom, rec, reg_atom, reg_pooled, chem,
                     frames, cations, rec_don_h):
    heavy = np.array([e != "H" for e in mol_el])
    lh = mol_xyz[heavy]
    lh_el = [e for e, h in zip(mol_el, heavy) if h]
    d = np.linalg.norm(lh[:, None, :] - rec["xyz"][None, :, :], axis=2)
    close = d <= CONTACT_CUTOFF
    rp = np.array(reg_pooled)
    f = {"n_ligand_heavy": int(heavy.sum())}

    rh = rec["heavy"]
    for r in sorted(set(reg_pooled)):
        m = rp == r
        # Phase 3's convention: deposited receptor atoms of this region, hydrogens
        # included, near any ligand heavy atom.  Reproduction check only.
        f[f"rec_contacts_{r}"] = int(close[:, m].any(axis=0).sum())
        # the prereg's convention: ligand heavy atoms near a HEAVY atom of this region
        f[f"lig_contacts_{r}"] = int(close[:, m & rh].any(axis=1).sum())
    core_m = np.isin(rp, list(CORE))
    loop_m = rp == "loop"
    f["lig_contacts_core"] = int(close[:, core_m & rh].any(axis=1).sum())
    f["lig_contacts_loop"] = int(close[:, loop_m & rh].any(axis=1).sum())
    f["rec_contacts_core"] = int(close[:, core_m].any(axis=0).sum())
    f["rec_contacts_loop"] = int(close[:, loop_m].any(axis=0).sum())
    tot = f["lig_contacts_core"] + f["lig_contacts_loop"]
    f["core_fraction"] = round(f["lig_contacts_core"] / tot, 4) if tot else 0.0
    nh = max(1, f["n_ligand_heavy"])
    f["lig_contacts_core_per_heavy"] = round(f["lig_contacts_core"] / nh, 4)
    f["lig_contacts_loop_per_heavy"] = round(f["lig_contacts_loop"] / nh, 4)
    f["n_contact_atoms"] = int(close.any(axis=0).sum())

    # --- hydrogen bonds -------------------------------------------------------
    rec_polar = np.isin(rec["element"], ["N", "O"])
    hb_l = {k: 0 for k in HB_KEYS}
    heavy_pos = np.where(heavy)[0]
    for hi in np.where(~heavy)[0]:
        dd = np.linalg.norm(mol_xyz[heavy_pos] - mol_xyz[hi], axis=1)
        pi = heavy_pos[int(np.argmin(dd))]
        if mol_el[pi] not in ("N", "O"):
            continue
        da = np.linalg.norm(rec["xyz"] - mol_xyz[pi], axis=1)
        for ai in np.where((da <= HB_CUTOFF) & rec_polar)[0]:
            v1 = mol_xyz[pi] - mol_xyz[hi]
            v2 = rec["xyz"][ai] - mol_xyz[hi]
            c = float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12))
            if math.degrees(math.acos(max(-1.0, min(1.0, c)))) >= HB_ANGLE:
                k = "core" if reg_pooled[ai] in CORE else reg_pooled[ai]
                if k in hb_l:
                    hb_l[k] += 1
                if chem[ai] in hb_l:
                    hb_l[chem[ai]] += 1
    for k, v in hb_l.items():
        f[f"hb_ligdon_{k}"] = v

    lig_pol = np.array([e in ("N", "O") for e in lh_el])
    hb_r = {k: 0 for k in HB_KEYS}
    if lig_pol.any():
        if rec_don_h:
            # The receptor deposits its own hydrogens (every NMR entry here does),
            # so this direction gets the SAME full criterion as the other one.
            for di, hi in rec_don_h:
                da = np.linalg.norm(lh[lig_pol] - rec["xyz"][di], axis=1)
                for aj in np.where(da <= HB_CUTOFF)[0]:
                    apos = lh[lig_pol][aj]
                    v1 = rec["xyz"][di] - rec["xyz"][hi]
                    v2 = apos - rec["xyz"][hi]
                    c = float(np.dot(v1, v2) / (np.linalg.norm(v1)
                                                * np.linalg.norm(v2) + 1e-12))
                    if math.degrees(math.acos(max(-1.0, min(1.0, c)))) >= HB_ANGLE:
                        k = "core" if reg_pooled[di] in CORE else reg_pooled[di]
                        if k in hb_r:
                            hb_r[k] += 1
                        if chem[di] in hb_r:
                            hb_r[chem[di]] += 1
        else:
            # No deposited hydrogens (the X-ray entries): heavy-atom distance only.
            # This is a donor-acceptor CONTACT, not an angle-checked hydrogen bond,
            # and `rec_hbond_mode` in the output table records which it is.
            rec_don = rec_polar & np.isin(rec["name"],
                                          sorted(BASE_DONORS | RIBOSE_2OH))
            near = (d[lig_pol] <= HB_CUTOFF).any(axis=0)
            for ai in np.where(rec_don & near)[0]:
                k = "core" if reg_pooled[ai] in CORE else reg_pooled[ai]
                if k in hb_r:
                    hb_r[k] += 1
                if chem[ai] in hb_r:
                    hb_r[chem[ai]] += 1
    for k, v in hb_r.items():
        f[f"hb_recdon_{k}"] = v
    f["hb_2OH_strict"] = hb_l["2OH"]
    f["hb_2OH_contact"] = hb_l["2OH"] + hb_r["2OH"]

    # --- stacking on a terminal-tetrad face -----------------------------------
    best_area, best_dist = 0.0, 99.0
    cen = lh.mean(0)
    ar = mol_xyz[arom] if len(arom) else lh
    for c, n in frames:
        dist = abs(float(np.dot(cen - c, n)))
        best_dist = min(best_dist, dist)
        tet = np.array([rec["xyz"][i] for i in range(len(rec["name"]))
                        if rec["heavy"][i] and reg_atom[i] == "terminal_tetrad"
                        and rec["name"][i] not in BACKBONE
                        and abs(float(np.dot(rec["xyz"][i] - c, n))) < 1.5])
        if len(tet) < 3 or len(ar) < 3:
            continue
        tmp = np.array([1.0, 0.0, 0.0])
        if abs(float(np.dot(tmp, n))) > 0.9:
            tmp = np.array([0.0, 1.0, 0.0])
        e1 = np.cross(n, tmp)
        e1 = e1 / np.linalg.norm(e1)
        e2 = np.cross(n, e1)
        P = np.stack([(tet - c) @ e1, (tet - c) @ e2], axis=1)
        Q = np.stack([(ar - c) @ e1, (ar - c) @ e2], axis=1)
        best_area = max(best_area, polygon_area(clip_convex(convex_hull_2d(Q),
                                                            convex_hull_2d(P))))
    f["stack_overlap_A2"] = round(float(best_area), 3)
    f["plane_dist_A"] = round(float(best_dist), 3) if frames else ""
    f["tetrad_face_stacked"] = int(f.get("rec_contacts_terminal_tetrad", 0) >= 3
                                   and best_dist <= 5.5) if frames else 0

    # --- cation terms ----------------------------------------------------------
    if len(cations) and len(arom):
        ac = mol_xyz[arom].mean(0)
        dk = float(np.min(np.linalg.norm(cations - ac, axis=1)))
        f["cation_pi_dist_A"] = round(dk, 3)
        f["cation_pi"] = int(dk <= 6.0)
        if len(cations) >= 2:
            a0, a1 = cations[0], cations[-1]
            ax = a1 - a0
            nax = float(np.linalg.norm(ax))
            f["k_axis_dist_A"] = round(float(np.linalg.norm(np.cross(ac - a0, ax))
                                             / nax), 3) if nax > 1e-6 else ""
        else:
            f["k_axis_dist_A"] = ""
    else:
        f["cation_pi_dist_A"] = ""
        f["cation_pi"] = ""
        f["k_axis_dist_A"] = ""

    # --- buried SASA by region -------------------------------------------------
    radii_l = np.array([VDW.get(e, 1.7) for e in lh_el]) + PROBE
    rec_hxyz = rec["xyz"][rec["heavy"]]
    rec_hreg = [reg_pooled[i] for i in np.where(rec["heavy"])[0]]
    radii_r = np.array([VDW.get(e, 1.7) for e, h in zip(rec["element"], rec["heavy"])
                        if h]) + PROBE
    free = 0.0
    bur = {"core": 0.0, "loop": 0.0, "other": 0.0}
    for i in range(len(lh)):
        pts = lh[i] + SPHERE * radii_l[i]
        oth = np.arange(len(lh)) != i
        occ = (np.linalg.norm(pts[:, None, :] - lh[None, oth, :], axis=2)
               <= radii_l[oth][None, :]).any(axis=1)
        acc = ~occ
        area_per = 4 * math.pi * radii_l[i] ** 2 / SASA_POINTS
        free += int(acc.sum()) * area_per
        if not acc.any():
            continue
        dr = np.linalg.norm(pts[acc][:, None, :] - rec_hxyz[None, :, :], axis=2)
        occ_r = dr <= radii_r[None, :]
        any_occ = occ_r.any(axis=1)
        if not any_occ.any():
            continue
        nearest = np.argmin(np.where(occ_r, dr, np.inf), axis=1)
        for p in np.where(any_occ)[0]:
            r = rec_hreg[nearest[p]]
            k = "core" if r in CORE else ("loop" if r == "loop" else "other")
            bur[k] += area_per
    f["sasa_free_A2"] = round(free, 2)
    for k, v in bur.items():
        f[f"buried_sasa_{k}_A2"] = round(v, 2)
    f["buried_sasa_total_A2"] = round(sum(bur.values()), 2)
    f["buried_fraction"] = round(sum(bur.values()) / free, 4) if free else 0.0
    return f


def aggregate(poses):
    """Mean, min and max over the retained poses, plus the top-pose value.

    smina writes a ligand's poses best-first, so pose 0 is the top pose; the
    top-pose columns exist only to reproduce the Phase 3 tables and no model
    in this phase is fitted on them.
    """
    keys = [k for k in poses[0] if isinstance(poses[0][k], (int, float))]
    out = {"n_poses": len(poses)}
    for k in keys:
        vals = [p[k] for p in poses if isinstance(p.get(k), (int, float))]
        if not vals:
            continue
        out[f"{k}_mean"] = round(float(np.mean(vals)), 4)
        out[f"{k}_min"] = round(float(np.min(vals)), 4)
        out[f"{k}_max"] = round(float(np.max(vals)), 4)
        out[f"{k}_top"] = poses[0][k]
    for k in poses[0]:
        if k not in keys:
            out[f"{k}_top"] = poses[0][k]
    return out


def robin_labels(robin_dir, label_target):
    """Hit status on ANOTHER ROBIN target, by compound name.

    The 1CSL cell docks TERRA's ligand set into the RRE high-affinity site,
    which is itself one of ROBIN's 21 non-quadruplex RNA targets.  Phase 3 used
    it as a decoy receptor and kept TERRA's labels, which is right for testing a
    score.  For Phase 4b every row must mean "is this compound a hit on the
    target it was docked into", so the 1CSL rows are relabelled with RRE2B's own
    hit column and the table records which target the label came from.
    """
    path = os.path.join(robin_dir, "SMM_full_results", "SMM_Target_Hits.csv")
    col = label_target + "_hit"
    out = {}
    for r in csv.DictReader(open(path, newline="")):
        v = (r.get(col) or "").strip()
        if v in ("1", "1.0", "0", "0.0"):
            out[(r.get("Name") or "").strip()] = "1" if v.startswith("1") else "0"
    if not out:
        raise SystemExit(f"no usable {col} column in SMM_Target_Hits.csv")
    return out


def main(phase3_dir, phase4_dir, job_id, target, pid, permute_seed=None,
         label_target=None, robin_dir=None):
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")

    part = [r for r in csv.DictReader(open(os.path.join(
        phase4_dir, "tables", "phase4_region_partition.csv"))) if r["receptor"] == pid]
    if not part:
        raise SystemExit(f"no region partition rows for {pid}")
    res_region = {(r["chain"], r["resnum"]): r["eltetrado_region"] for r in part}
    tag = f"perm{permute_seed}" if permute_seed is not None else "obs"
    if permute_seed is not None:
        keys = sorted(res_region)
        vals = [res_region[k] for k in keys]
        random.Random(int(permute_seed)).shuffle(vals)
        res_region = dict(zip(keys, vals))

    rec = read_receptor(os.path.join(phase3_dir, "receptors", f"{pid}_heavy.pdb"))
    reg_atom, reg_pooled, missing = atom_labels(rec, res_region)
    if missing:
        # Loud on purpose: an unlabelled receptor atom silently drops its
        # contacts from every region column, which is how 3IBK's channel K+
        # ions went missing before they were labelled from the receptor file.
        raise SystemExit(f"{pid}: {missing} receptor atoms have no region label; "
                         f"fix the partition rather than running on it")
    frames, cations = tetrad_frames(rec, reg_atom, reg_pooled)
    chem = []
    for i in range(len(rec["name"])):
        n = rec["name"][i]
        if n in RIBOSE_2OH:
            chem.append("2OH")
        elif n in PHOSPHATE_ATOMS:
            chem.append("phosphate")
        elif n in SUGAR_OTHER:
            chem.append("sugar")
        elif rec["element"][i] in ("N", "O"):
            chem.append("base")
        else:
            chem.append("other")
    chem = np.array(chem)
    # Receptor donor-hydrogen pairs: a polar heavy atom with a hydrogen bonded to
    # it, taken from the deposited coordinates.  Where an entry deposits none
    # (the X-ray structures), this list is empty and the receptor-donor count
    # falls back to a heavy-atom distance criterion, recorded as `contact_only`.
    rec_don_h = []
    hyd_idx = np.where(~rec["heavy"])[0]
    if len(hyd_idx):
        for hi in hyd_idx:
            dd = np.linalg.norm(rec["xyz"][rec["heavy"]] - rec["xyz"][hi], axis=1)
            hpos = np.where(rec["heavy"])[0]
            di = int(hpos[int(np.argmin(dd))])
            if float(np.min(dd)) <= 1.3 and rec["element"][di] in ("N", "O"):
                rec_don_h.append((di, int(hi)))
    hb_mode = "angle_checked" if rec_don_h else "contact_only"
    n2oh = int((chem == "2OH").sum())
    print(f"  {pid} [{tag}]: {len(frames)} terminal face(s), {len(cations)} cation(s), "
          f"{n2oh} ribose 2'-OH oxygens, {int(rec['heavy'].sum())}/"
          f"{len(rec['heavy'])} heavy atoms, receptor-donor H-bonds {hb_mode} "
          f"({len(rec_don_h)} donor-H pairs)")

    meta = {r["ligand_id"]: r for r in csv.DictReader(
        open(os.path.join(phase3_dir, "ligands", f"phase3_ligands_{target}.csv"),
             newline=""))}
    label_src = label_target or target
    if label_target:
        if not robin_dir:
            raise SystemExit("--label needs --robin <robin_repo_dir>")
        byname = robin_labels(robin_dir, label_target)
        n_relabel, n_missing = 0, 0
        for lid, m in meta.items():
            v = byname.get((m.get("name") or "").strip())
            if v is None:
                n_missing += 1
                m["label"] = ""
            else:
                n_relabel += 1
                m["label"] = v
        print(f"  labels taken from {label_target}: {n_relabel} compounds, "
              f"{n_missing} with no call on that target")

    job_dir = os.path.join(phase3_dir, "docking", job_id)
    # Only shards the docking step marked finished.  A shard still being
    # written is a partial SDF, and reading one would quietly drop its ligands.
    shards = sorted(f for f in os.listdir(job_dir) if f.endswith("_out.sdf")
                    and os.path.exists(os.path.join(job_dir, f + ".done")))
    per_lig = {}
    for sh in shards:
        supp = Chem.SDMolSupplier(os.path.join(job_dir, sh), removeHs=False,
                                  sanitize=True)
        for mol in supp:
            if mol is None:
                continue
            name = mol.GetProp("_Name").strip()
            conf = mol.GetConformer()
            xyz = np.array(conf.GetPositions(), dtype=float)
            els = [a.GetSymbol().upper() for a in mol.GetAtoms()]
            arom = [a.GetIdx() for a in mol.GetAtoms() if a.GetIsAromatic()]
            per_lig.setdefault(name, []).append((xyz, els, arom))

    rows = []
    for lid, poses in sorted(per_lig.items()):
        descs = [pose_descriptors(x, e, a, rec, reg_atom, reg_pooled, chem,
                                 frames, cations, rec_don_h) for x, e, a in poses]
        agg = aggregate(descs)
        m = meta.get(lid, {})
        rows.append({"job_id": job_id, "target": target, "receptor_pdb": pid,
                     "partition": tag, "ligand_id": lid,
                     "hit_label": m.get("label", ""), "label_target": label_src,
                     "rec_hbond_mode": hb_mode,
                     "smiles": m.get("smiles", ""),
                     **agg})
    os.makedirs(os.path.join(phase4_dir, "tables"), exist_ok=True)
    out = os.path.join(phase4_dir, "tables",
                       f"phase4_terms_{job_id}{'_perm' + str(permute_seed) if permute_seed is not None else ''}.csv")
    allk = sorted({k for r in rows for k in r})
    head = ["job_id", "target", "receptor_pdb", "partition", "ligand_id",
            "hit_label", "label_target", "rec_hbond_mode", "n_poses"]
    head += [k for k in allk if k not in head and k != "smiles"] + ["smiles"]
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=head)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in head})
    print(f"  wrote {out}: {len(rows)} ligands, "
          f"{sum(r['n_poses'] for r in rows)} poses")
    return 0


if __name__ == "__main__":
    argv = sys.argv[1:]
    if len(argv) < 5:
        raise SystemExit(__doc__)
    opts = {}
    for flag, key, cast in (("--permute", "permute_seed", int),
                            ("--label", "label_target", str),
                            ("--robin", "robin_dir", str)):
        if flag in argv:
            i = argv.index(flag)
            opts[key] = cast(argv[i + 1])
            del argv[i:i + 2]
    sys.exit(main(*argv[:5], **opts))
