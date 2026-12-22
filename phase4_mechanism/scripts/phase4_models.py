#!/usr/bin/env python3
"""Phase 4 -- the core-versus-loop ablation and its controls.

Usage:
    python3 -I phase4_models.py <phase4_dir> <phase2_scripts_dir> <phase3_tables_dir> <robin_repo_dir>

Runs E4-1 to E4-4 of `../prereg.md` on whatever `phase4_terms_*.csv` files exist,
so a run cut short still reports the cells it has.

Protocol is Phase 2's, imported rather than copied: `metrics()` and the split
come from `phase2_baselines.py`, so AUPRC always carries its base rate, nothing
acts on a yes/no label, and the numbers are comparable to Phase 2's cells
without a conversion step.

No docked-pose score is read.  The only quantities in a feature matrix here are
geometric descriptors of a pose and properties of a ligand.
"""
import csv
import importlib.util
import json
import os
import sys

import numpy as np
from scipy.stats import spearmanr
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

NSPLIT = 5
SEEDS = list(range(1, 11))
CORE_KEYS = ("terminal_tetrad", "internal_tetrad", "core")
LOOP_KEYS = ("loop",)


def borrow_function(path, fname):
    """Take ONE function out of a sibling phase's script, by parsing it.

    Phase 2's `metrics()` is the definition of a reportable number in this
    project -- AUPRC with its base rate, AUROC beside it, nothing acting on a
    yes/no label -- and Phase 4's numbers have to be comparable to Phase 2's
    cells without a conversion step.  Copying the function would let the two
    drift, and `phase2_baselines.py` cannot simply be imported because it loads
    its feature cache at module level.  So its source is parsed and only the
    named function is compiled.  If Phase 2's definition changes, this picks the
    change up; if the function is renamed or removed, this fails loudly.
    """
    import ast
    tree = ast.parse(open(path).read(), filename=path)
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name == fname:
            ns = {"np": np, "roc_auc_score": roc_auc_score,
                  "average_precision_score": average_precision_score}
            exec(compile(ast.Module(body=[node], type_ignores=[]),
                         path, "exec"), ns)
            return ns[fname]
    raise SystemExit(f"{fname}() not found in {path}")


def scaffold(smiles, cache={}):
    from rdkit import Chem, RDLogger
    from rdkit.Chem.Scaffolds import MurckoScaffold
    RDLogger.DisableLog("rdApp.*")
    if smiles in cache:
        return cache[smiles]
    m = Chem.MolFromSmiles(smiles)
    s = ""
    if m is not None:
        try:
            s = Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m))
        except Exception:
            s = ""
    cache[smiles] = s or smiles
    return cache[smiles]


def ligand_descriptors(smiles):
    """The named ligand-only block: every one of these is countable by hand.

    This block exists because Phase 3 found that on every docked target some
    napkin-countable property out-ranks the docking score.  It is the bar.
    """
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors, rdMolDescriptors
    RDLogger.DisableLog("rdApp.*")
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None
    ri = m.GetRingInfo()
    arom_sys = 0
    for ring in ri.AtomRings():
        if all(m.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            arom_sys = max(arom_sys, len(ring))
    return {
        "lig_heavy_atoms": m.GetNumHeavyAtoms(),
        "lig_mw": round(Descriptors.MolWt(m), 3),
        "lig_clogp": round(Descriptors.MolLogP(m), 3),
        "lig_tpsa": round(Descriptors.TPSA(m), 3),
        "lig_hbd": rdMolDescriptors.CalcNumHBD(m),
        "lig_hba": rdMolDescriptors.CalcNumHBA(m),
        "lig_rotatable": rdMolDescriptors.CalcNumRotatableBonds(m),
        "lig_aromatic_rings": rdMolDescriptors.CalcNumAromaticRings(m),
        "lig_fsp3": round(rdMolDescriptors.CalcFractionCSP3(m), 4),
        "lig_formal_charge": Chem.GetFormalCharge(m),
        "lig_largest_arom_ring": arom_sys,
    }


def term_columns(header):
    """Split the term table into the blocks the prereg names.

    Only pose-MEAN columns enter a model: `phase4x` section 4 rule 1 asks for the
    descriptor over the retained poses, not the top pose, and the `_top` columns
    exist only to reproduce the Phase 3 tables.
    """
    mean = [c for c in header if c.endswith("_mean")]
    core, loop, other = [], [], []
    for c in mean:
        base = c[:-5]
        if base.startswith("rec_contacts_"):
            continue            # Phase 3's convention; reproduction check only
        if any(k in base for k in ("_core", "terminal_tetrad", "internal_tetrad")):
            core.append(c)
        elif "loop" in base:
            loop.append(c)
        else:
            other.append(c)
    return {"core": core, "loop": loop, "other": other, "all": core + loop + other}


def matrix(rows, cols):
    X = np.zeros((len(rows), len(cols)), dtype=float)
    for i, r in enumerate(rows):
        for j, c in enumerate(cols):
            v = r.get(c, "")
            try:
                X[i, j] = float(v)
            except (TypeError, ValueError):
                X[i, j] = 0.0
    # a column that is constant carries nothing and is dropped loudly
    keep = [j for j in range(X.shape[1]) if np.ptp(X[:, j]) > 0]
    return X[:, keep], [cols[j] for j in keep]


def fit_block(X, y, groups, metrics_fn, model="gbm"):
    y = np.asarray(y, dtype=int)
    if X.shape[1] == 0 or len(set(groups)) < NSPLIT:
        return None
    if y.sum() == 0 or y.sum() == len(y):
        # one class only: a ranking metric is undefined, so nothing is reported
        # rather than a NaN being written into a table
        return None
    folds = list(GroupKFold(n_splits=NSPLIT).split(X, y, groups))
    if min(int(y[te].sum()) for _, te in folds) < 1:
        return None
    per_seed = []
    seeds = SEEDS if model == "gbm" else [0]
    for seed in seeds:
        s = np.empty(len(y), dtype=float)
        for tr, te in folds:
            if y[tr].sum() < 1 or y[tr].sum() == len(tr):
                return None
            if model == "gbm":
                clf = HistGradientBoostingClassifier(early_stopping=True,
                                                     random_state=seed)
            else:
                clf = make_pipeline(StandardScaler(),
                                    LogisticRegression(max_iter=5000, C=1.0))
            clf.fit(X[tr], y[tr])
            s[te] = clf.predict_proba(X[te])[:, 1]
        per_seed.append(metrics_fn(y, s))
    if not per_seed:
        return None
    out = {"n": per_seed[0]["n"], "n_pos": per_seed[0]["n_pos"],
           "base_rate": per_seed[0]["base_rate"], "n_seeds": len(per_seed),
           "n_features": X.shape[1]}
    for k in ("auroc", "auprc", "auprc_lift", "ef10"):
        vals = [p[k] for p in per_seed if p.get(k) is not None]
        if vals:
            out[k] = round(float(np.mean(vals)), 4)
            out[k + "_min"] = round(float(np.min(vals)), 4)
            out[k + "_max"] = round(float(np.max(vals)), 4)
    return out


def read_terms(path):
    with open(path, newline="") as fh:
        rd = csv.DictReader(fh)
        return list(rd), rd.fieldnames


def main(phase4_dir, phase2_scripts, phase3_tables, robin_dir):
    metrics = borrow_function(os.path.join(phase2_scripts, "phase2_baselines.py"),
                              "metrics")
    tdir = os.path.join(phase4_dir, "tables")
    files = sorted(f for f in os.listdir(tdir)
                   if f.startswith("phase4_terms_") and f.endswith(".csv"))
    if not files:
        raise SystemExit("no phase4_terms_*.csv found")

    cells, occ, size_rows, zrows = [], [], [], []
    per_cell_cache = {}
    for fn in files:
        rows, header = read_terms(os.path.join(tdir, fn))
        if not rows:
            continue
        job = rows[0]["job_id"]
        part = rows[0]["partition"]
        tag = f"{job}:{part}" + ("" if part == "obs" else fn.split("_perm")[-1][:-4])
        y = [int(r["hit_label"]) for r in rows]
        smis = [r["smiles"] for r in rows]
        groups = [scaffold(s) for s in smis]
        ld = [ligand_descriptors(s) for s in smis]
        if any(d is None for d in ld):
            raise SystemExit(f"{fn}: a SMILES failed to parse; not silently dropped")
        for r, d in zip(rows, ld):
            r.update({k: v for k, v in d.items()})
        lig_cols = sorted(ld[0].keys())
        blocks = term_columns(header)
        sets = {
            "ligand_only": lig_cols,
            "core_only": blocks["core"],
            "loop_only": blocks["loop"],
            "core_plus_loop": blocks["core"] + blocks["loop"],
            "structure_all": blocks["all"],
            "ligand_plus_structure": lig_cols + blocks["all"],
        }
        for name, cols in sets.items():
            X, kept = matrix(rows, cols)
            for model in ("gbm", "logreg"):
                res = fit_block(X, y, groups, metrics, model)
                if res is None:
                    continue
                cells.append({"job_id": job, "target": rows[0]["target"],
                              "receptor_pdb": rows[0]["receptor_pdb"],
                              "partition": part, "feature_set": name,
                              "model": model, **res})
                print(f"  {job:26s} {part:5s} {name:22s} {model:7s} "
                      f"AUPRC {res.get('auprc')} lift {res.get('auprc_lift')} "
                      f"AUROC {res.get('auroc')} (base {res['base_rate']})")
        per_cell_cache[(job, part)] = (rows, header, lig_cols, blocks, y, groups)

        if part == "obs":
            # --- E4-4: the size confound, printed beside every feature --------
            hv = np.array([float(r["n_ligand_heavy_top"]) for r in rows], dtype=float)
            yy = np.array(y, dtype=int)
            for c in blocks["all"]:
                v = np.array([float(r.get(c) or 0.0) for r in rows], dtype=float)
                if np.ptp(v) == 0:
                    continue
                rho_size = spearmanr(v, hv).statistic
                uni = metrics(yy, v)
                size_rows.append({"job_id": job, "feature": c,
                                  "spearman_with_heavy_atoms": round(float(rho_size), 4),
                                  "univariate_auroc": uni["auroc"],
                                  "univariate_auprc": uni["auprc"],
                                  "univariate_auprc_lift": uni["auprc_lift"]})
            uni_h = metrics(yy, hv)
            size_rows.append({"job_id": job, "feature": "n_ligand_heavy (the confound itself)",
                              "spearman_with_heavy_atoms": 1.0,
                              "univariate_auroc": uni_h["auroc"],
                              "univariate_auprc": uni_h["auprc"],
                              "univariate_auprc_lift": uni_h["auprc_lift"]})

            # --- region occupancy, hit versus non-hit, ElTetrado partition -----
            regs = ["terminal_tetrad", "internal_tetrad", "loop", "flank",
                    "groove_backbone", "non_quadruplex"]
            for cls, sel in (("all", lambda r: True),
                             ("hit", lambda r: r["hit_label"] == "1"),
                             ("non-hit", lambda r: r["hit_label"] == "0")):
                sub = [r for r in rows if sel(r)]
                if not sub:
                    continue
                top = {}
                for r in sub:
                    counts = {g: float(r.get(f"rec_contacts_{g}_top") or 0) for g in regs}
                    best = max(counts, key=counts.get) if any(counts.values()) else "no_contact"
                    top[best] = top.get(best, 0) + 1
                row = {"job_id": job, "receptor": rows[0]["receptor_pdb"],
                       "class": cls, "n": len(sub)}
                for g in regs:
                    row[g] = round(top.get(g, 0) / len(sub), 4)
                occ.append(row)

    # ---- E4-3: loop-contact fraction against the measured Z-score ------------
    zs = {}
    zpath = os.path.join(robin_dir, "SMM_full_results", "SMM_Zscore_CV.csv")
    if os.path.exists(zpath):
        for r in csv.DictReader(open(zpath, newline="")):
            zs[r["Name"].strip()] = r
    lig_names = {}
    for tgt in ("KRAS", "TERRA", "CKIT"):
        p = os.path.join(phase3_tables, "..", "ligands", f"phase3_ligands_{tgt}.csv")
        if os.path.exists(p):
            lig_names[tgt] = {r["ligand_id"]: r["name"]
                              for r in csv.DictReader(open(p, newline=""))}
    for (job, part), (rows, header, _lc, _bl, y, _g) in per_cell_cache.items():
        if part != "obs":
            continue
        tgt = rows[0]["target"]
        # A receptor with no tetrad has no core/loop vocabulary, so its "loop
        # fraction" is the constant 1.0 and the correlation is undefined.  Such
        # a cell is skipped by name rather than written out as a NaN row.
        if all(float(r.get("core_fraction_mean") or 0.0) == 0.0 for r in rows):
            print(f"  E4-3 {job}: no core/loop vocabulary in this receptor, skipped")
            continue
        col = f"{tgt}_Z_final"
        names = lig_names.get(tgt, {})
        xs, ys_ = [], []
        for r in rows:
            nm = names.get(r["ligand_id"])
            z = zs.get(nm, {}).get(col) if nm else None
            lf = r.get("core_fraction_mean")
            if z in (None, "") or lf in (None, ""):
                continue
            try:
                xs.append(1.0 - float(lf))     # loop-contact fraction
                ys_.append(float(z))
            except ValueError:
                continue
        if len(xs) >= 20 and len(set(xs)) > 1 and len(set(ys_)) > 1:
            res = spearmanr(xs, ys_)
            zrows.append({"job_id": job, "target": tgt,
                          "receptor_pdb": rows[0]["receptor_pdb"],
                          "n_compounds": len(xs),
                          "spearman_loopfrac_vs_z": round(float(res.statistic), 4),
                          "p_two_sided": round(float(res.pvalue), 5)})
            print(f"  E4-3 {tgt}: loop-contact fraction vs measured Z, n={len(xs)}, "
                  f"rho={res.statistic:.4f}, p={res.pvalue:.4g}")

    def write(name, data):
        if not data:
            return
        keys = sorted({k for r in data for k in r})
        head = [k for k in ("job_id", "target", "receptor_pdb", "receptor",
                            "partition", "feature_set", "model", "class", "feature")
                if k in keys] + [k for k in keys if k not in
                                 ("job_id", "target", "receptor_pdb", "receptor",
                                  "partition", "feature_set", "model", "class",
                                  "feature")]
        with open(os.path.join(tdir, name), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=head)
            w.writeheader()
            for r in data:
                w.writerow({k: r.get(k, "") for k in head})
        print(f"wrote tables/{name} ({len(data)} rows)")

    write("phase4_cells.csv", cells)
    write("phase4_occupancy.csv", occ)
    write("phase4_size_confound.csv", size_rows)
    write("phase4_loopfrac_vs_z.csv", zrows)
    return 0


if __name__ == "__main__":
    if len(sys.argv) < 5:
        raise SystemExit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]))
