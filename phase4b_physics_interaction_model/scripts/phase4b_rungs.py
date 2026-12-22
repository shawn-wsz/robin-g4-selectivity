#!/usr/bin/env python3
"""Phase 4b -- rungs P1-P4, leave-one-target-out, thin versus thick, 2'-OH.

Usage:
    python3 -I phase4b_rungs.py <phase4_dir> <phase2_scripts_dir> <out_dir> [unimol|ecfp4]

Rows are (ligand, target) pairs pooled over the cells `phase4_features.py`
produced.  The label is whether that ligand is a hit on that target.  **The
target is represented only through region tags** -- see `../prereg.md` section 0;
the one place a target identifier appears is the pre-registered thin-versus-thick
comparison, which exists to show what a target identifier buys.

Splits are `GroupKFold(5)` on Murcko scaffold, so every row of one compound sits
in one fold even though a compound appears in more than one cell.

No docked-pose score is read.
"""
import ast
import csv
import os
import sys

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

NSPLIT = 5
SEEDS = list(range(1, 11))
CORE = ("terminal_tetrad", "internal_tetrad")
# Backbone of each docked receptor, from the Phase 4x structure table.  Written
# out rather than inferred, because the 2'-OH experiment turns on it.
BACKBONE_OF = {"7X8M": "DNA", "6T2G": "DNA", "2O3M": "DNA", "4WO2": "DNA",
               "3IBK": "RNA", "2M18": "RNA", "1CSL": "RNA_non_quadruplex"}
# `../prereg.md` section 0 defines the pooled task over the QUADRUPLEX cells.
# 1CSL is in the phase for one pre-registered purpose only (section 4): with it,
# the 2'-OH term is no longer collinear with "is this the quadruplex target".
# It is a different ROBIN target with its own, much lower base rate, so it joins
# the 2'-OH experiment and not the rung ladder, and that is stated either way.
QUADRUPLEX = {"7X8M", "6T2G", "2O3M", "4WO2", "3IBK", "2M18"}
# ONE structure per target in the pooled task.  CKIT is the only target with two
# docked structures (2O3M and 4WO2); pooling both would put every CKIT compound
# in the matrix twice and weight that target double against KRAS and TERRA.
# 4WO2 is therefore reported per cell in Phase 4 and in the partition-agreement
# table, and is not a row here.  2O3M is the one kept because it is the exact
# ROBIN construct, which 4WO2 is not.
RUNG_RECEPTORS = {"7X8M", "3IBK", "2O3M"}


def borrow_metrics(phase2_scripts):
    """Phase 2's `metrics()`, parsed out of its script -- see the same function
    in `phase4_mechanism/scripts/phase4_models.py` for why it is not copied."""
    path = os.path.join(phase2_scripts, "phase2_baselines.py")
    tree = ast.parse(open(path).read(), filename=path)
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name == "metrics":
            ns = {"np": np, "roc_auc_score": roc_auc_score,
                  "average_precision_score": average_precision_score}
            exec(compile(ast.Module(body=[node], type_ignores=[]), path, "exec"), ns)
            return ns["metrics"]
    raise SystemExit("metrics() not found in phase2_baselines.py")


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


def ecfp4(smiles, nbits=2048):
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdFingerprintGenerator
    RDLogger.DisableLog("rdApp.*")
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=nbits)
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return np.zeros(nbits, dtype=float)
    return np.array(gen.GetFingerprint(m), dtype=float)


def unimol_embeddings(smiles_list):
    """Frozen Uni-Mol embeddings, rung P3.  Returns None where the weights
    cannot be had, which `../prereg.md` section 1 already declared the fallback
    for: ECFP4, reported as a substitution, never as Uni-Mol."""
    try:
        from unimol_tools import UniMolRepr
    except Exception as exc:
        print(f"  P3: unimol_tools unavailable ({type(exc).__name__}); "
              f"falling back to ECFP4 as the prereg declares")
        return None
    try:
        clf = UniMolRepr(data_type="molecule", remove_hs=False)
        rep = clf.get_repr(smiles_list, return_atomic_reprs=False)
        return np.array(rep["cls_repr"], dtype=float)
    except Exception as exc:
        print(f"  P3: Uni-Mol weights unreachable ({type(exc).__name__}: "
              f"{str(exc)[:120]}); falling back to ECFP4 as the prereg declares")
        return None


def load_rows(phase4_dir, partition="obs"):
    """Term tables for one partition.  `partition` is "obs" or a permutation
    draw such as "perm1"; rung P2 uses ONE named draw, not all of them pooled,
    which would repeat every row."""
    tdir = os.path.join(phase4_dir, "tables")
    rows, cols = [], set()
    for fn in sorted(os.listdir(tdir)):
        if not (fn.startswith("phase4_terms_") and fn.endswith(".csv")):
            continue
        is_perm = "_perm" in fn
        if partition == "obs":
            if is_perm:
                continue
        elif not fn.endswith(f"_{partition}.csv"):
            continue
        with open(os.path.join(tdir, fn), newline="") as fh:
            rd = csv.DictReader(fh)
            these = list(rd)
            if not these:
                continue
            rows += these
            cols |= {c for c in rd.fieldnames if c.endswith("_mean")}
    return rows, sorted(cols)


def named_terms(cols):
    """Every named interaction term that may enter a model.

    `rec_contacts_*` is Phase 3's reproduction convention and is excluded; the
    `_top` columns are excluded by construction (only `_mean` is loaded).
    """
    return [c for c in cols if not c.startswith("rec_contacts_")]


def build(rows, cols, metrics):
    X = np.zeros((len(rows), len(cols)), dtype=float)
    for i, r in enumerate(rows):
        for j, c in enumerate(cols):
            v = r.get(c, "")
            try:
                X[i, j] = float(v)
            except (TypeError, ValueError):
                X[i, j] = 0.0        # structurally absent on this receptor
    y = np.array([int(r["hit_label"]) for r in rows], dtype=int)
    groups = np.array([scaffold(r["smiles"]) for r in rows])
    return X, y, groups


def fit(X, y, groups, metrics, model="gbm", loto=None, targets=None):
    """Pooled out-of-fold metrics. `loto` holds out one target's rows entirely."""
    y = np.asarray(y, dtype=int)
    if X.shape[1] == 0 or y.sum() in (0, len(y)):
        return None
    if loto is not None:
        te = np.where(targets == loto)[0]
        tr = np.where(targets != loto)[0]
        if len(te) == 0 or y[tr].sum() in (0, len(tr)) or y[te].sum() in (0, len(te)):
            return None
        folds = [(tr, te)]
        score_idx = te
    else:
        if len(set(groups)) < NSPLIT:
            return None
        folds = list(GroupKFold(n_splits=NSPLIT).split(X, y, groups))
        score_idx = np.arange(len(y))
    per_seed = []
    for seed in (SEEDS if model == "gbm" else [0]):
        s = np.full(len(y), np.nan, dtype=float)
        for tr, te in folds:
            if y[tr].sum() in (0, len(tr)):
                return None
            if model == "gbm":
                clf = HistGradientBoostingClassifier(early_stopping=True,
                                                     random_state=seed)
            else:
                clf = make_pipeline(StandardScaler(with_mean=X.shape[1] < 500),
                                    LogisticRegression(max_iter=5000, C=1.0))
            clf.fit(X[tr], y[tr])
            s[te] = clf.predict_proba(X[te])[:, 1]
        per_seed.append(metrics(y[score_idx], s[score_idx]))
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


def main(phase4_dir, phase2_scripts, out_dir, p3_kind="unimol"):
    metrics = borrow_metrics(phase2_scripts)
    all_rows, cols = load_rows(phase4_dir, "obs")
    if not all_rows:
        raise SystemExit("no observed-partition term tables found")
    cols = named_terms(cols)
    rows = [r for r in all_rows if r["receptor_pdb"] in RUNG_RECEPTORS]
    X, y, groups = build(rows, cols, metrics)
    targets = np.array([r["target"] for r in rows])
    receptors = np.array([r["receptor_pdb"] for r in rows])
    backbone = np.array([BACKBONE_OF.get(p, "unknown") for p in receptors])
    smiles = [r["smiles"] for r in rows]
    print(f"pooled rows {len(rows)}, positives {int(y.sum())}, "
          f"base rate {y.mean():.4f}, named terms {X.shape[1]}, "
          f"cells {sorted(set(rows[i]['job_id'] for i in range(len(rows))))}")

    # --- the frozen learned representation, rung P3 ---------------------------
    uni = unimol_embeddings(smiles) if p3_kind == "unimol" else None
    if uni is not None:
        Z, p3_name = uni, "unimol_frozen"
    else:
        Z = np.array([ecfp4(s) for s in smiles], dtype=float)
        p3_name = "ecfp4_frozen_SUBSTITUTED_for_unimol"

    # --- permuted-region terms, rung P2 ---------------------------------------
    prows, pcols = load_rows(phase4_dir, "perm1")
    Xp = None
    if prows:
        pcols = named_terms(pcols)
        prows = [r for r in prows if r["receptor_pdb"] in RUNG_RECEPTORS]
        shared = [c for c in cols if c in pcols]
        Xp, yp, gp = build(prows, shared, metrics)
        # rows must line up with the observed table, or the comparison is not
        # the same experiment; checked rather than assumed
        key_o = [(r["job_id"], r["ligand_id"]) for r in rows]
        key_p = [(r["job_id"], r["ligand_id"]) for r in prows]
        if key_o != key_p:
            order = {k: i for i, k in enumerate(key_p)}
            if set(key_o) != set(key_p):
                raise SystemExit("permuted and observed term tables cover "
                                 "different (job, ligand) rows")
            Xp = Xp[[order[k] for k in key_o]]
        print(f"  P2: permuted-region terms loaded, {Xp.shape[1]} shared columns")
    else:
        print("  P2: no permuted-region term table found; rung P2 not reported")

    onehot = np.zeros((len(rows), len(set(targets))), dtype=float)
    for j, t in enumerate(sorted(set(targets))):
        onehot[:, j] = (targets == t).astype(float)

    rungs = {
        "P1_named_terms": X,
        "P2_region_labels_scrambled": Xp,
        f"P3_{p3_name}": Z,
        "P4_named_plus_learned_residual": np.hstack([X, Z]),
        "thick_named_plus_target_onehot": np.hstack([X, onehot]),
    }

    # Checkpointed per (experiment, rung, model, held_out) row.  The container
    # has stopped a long run of this project three times now (Phase 2's GNN,
    # Phase 2's baselines twice), so nothing here is left to a single window.
    os.makedirs(os.path.join(out_dir, "tables"), exist_ok=True)
    path = os.path.join(out_dir, "tables", "phase4b_rungs.csv")
    out, done = [], set()
    if os.path.exists(path):
        out = list(csv.DictReader(open(path, newline="")))
        done = {(r["experiment"], r["rung"], r["model"], r["held_out"]) for r in out}
        print(f"  resuming: {len(done)} result rows already present")

    def record(experiment, rung, model, held_out, r):
        out.append({"experiment": experiment, "rung": rung, "model": model,
                    "held_out": held_out, **r})
        keys = ["experiment", "rung", "model", "held_out"]
        keys += sorted({k for q_ in out for k in q_ if k not in keys})
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            for q_ in out:
                w.writerow({k: q_.get(k, "") for k in keys})

    for name, M in rungs.items():
        if M is None:
            continue
        for model in ("gbm", "logreg"):
            if ("rungs_scaffold_cv", name, model, "") in done:
                continue
            r = fit(M, y, groups, metrics, model)
            if r:
                record("rungs_scaffold_cv", name, model, "", r)
                print(f"  {name:38s} {model:7s} AUPRC {r.get('auprc')} "
                      f"lift {r.get('auprc_lift')} AUROC {r.get('auroc')}", flush=True)
        # --- leave-one-target-out ---------------------------------------------
        for t in sorted(set(targets)):
            if ("leave_one_target_out", name, "gbm", t) in done:
                continue
            r = fit(M, y, groups, metrics, "gbm", loto=t, targets=targets)
            if r:
                record("leave_one_target_out", name, "gbm", t, r)
                print(f"  LOTO {t:8s} {name:32s} AUPRC {r.get('auprc')} "
                      f"lift {r.get('auprc_lift')} AUROC {r.get('auroc')}", flush=True)

    # --- the 2'-OH ablation ----------------------------------------------------
    # Runs on EVERY cell, the non-quadruplex RNA one included: that is what it is
    # in the phase for.
    abl_rows = [r for r in all_rows
                if r["receptor_pdb"] in RUNG_RECEPTORS or r["receptor_pdb"] == "1CSL"]
    Xa, ya, ga = build(abl_rows, cols, metrics)
    rec_a = np.array([r["receptor_pdb"] for r in abl_rows])
    bb_a = np.array([BACKBONE_OF.get(p, "unknown") for p in rec_a])
    per_cell = {p: (int((rec_a == p).sum()),
                    round(float(ya[rec_a == p].mean()), 4)) for p in sorted(set(rec_a))}
    print(f"  2'-OH experiment rows {len(abl_rows)}, per receptor (n, base rate): {per_cell}")
    # Control added after the first run of this script, labelled post hoc and
    # reported as a control, not as a rung: the backbone read-out below came out
    # at AUROC 1.000 both with and WITHOUT the 2'-OH terms, which can only mean
    # the named-term matrix identifies the receptor by itself.  If it does, then
    # part of any pooled lift is the per-receptor base rate and not chemistry, so
    # the base-rate lookup is measured instead of assumed.
    rec_onehot = np.zeros((len(abl_rows), len(set(rec_a))), dtype=float)
    for j, p in enumerate(sorted(set(rec_a))):
        rec_onehot[:, j] = (rec_a == p).astype(float)
    if ("control_receptor_onehot_only", "base_rate_lookup", "gbm", "") not in done:
        r = fit(rec_onehot, ya, ga, metrics, "gbm")
        if r:
            record("control_receptor_onehot_only", "base_rate_lookup", "gbm", "", r)
            print(f"  control: receptor one-hot ALONE on the pooled hit task -> "
                  f"lift {r.get('auprc_lift')} AUROC {r.get('auroc')} "
                  f"(base {r['base_rate']})", flush=True)
    oh = [j for j, c in enumerate(cols) if "2OH" in c]
    keep = [j for j in range(len(cols)) if j not in oh]
    print(f"  2'-OH terms in the matrix: {[cols[j] for j in oh]}")
    abl = {"with_2OH": Xa, "without_2OH": Xa[:, keep]}
    for label, M in abl.items():
        # (iii) the pooled hit task, every cell
        if ("ablation_2OH_pooled_hit_task", label, "gbm", "") not in done:
            r = fit(M, ya, ga, metrics, "gbm")
            if r:
                record("ablation_2OH_pooled_hit_task", label, "gbm", "", r)
        # (i) DNA versus RNA discrimination: can the terms tell which backbone a
        # row's receptor is?  With the 2'-OH term present this is expected to be
        # trivial, which is the point of the experiment.
        is_rna = (bb_a != "DNA").astype(int)
        if 0 < is_rna.sum() < len(is_rna) and \
                ("ablation_2OH_backbone_readout", label, "gbm", "") not in done:
            r = fit(M, is_rna, ga, metrics, "gbm")
            if r:
                record("ablation_2OH_backbone_readout", label, "gbm", "", r)
        # (ii) within-RNA discrimination.  Reported twice, because the two RNA
        # cells have base rates 10x apart (3IBK 0.395, 1CSL 0.040): pooling them
        # lets a model score by telling the cells apart, so the RNA-quadruplex
        # cell on its own is the cleaner read and both are written.
        for name, mask in (("ablation_2OH_within_RNA",
                            bb_a != "DNA"),
                           ("ablation_2OH_within_RNA_quadruplex_only",
                            bb_a == "RNA")):
            sel = np.where(mask)[0]
            if len(sel) and 0 < ya[sel].sum() < len(sel) and \
                    (name, label, "gbm", "") not in done:
                r = fit(M[sel], ya[sel], ga[sel], metrics, "gbm")
                if r:
                    record(name, label, "gbm", "", r)
    for r in out:
        if r["experiment"].startswith("ablation"):
            print(f"  {r['experiment']:36s} {r['rung']:13s} "
                  f"AUPRC {r.get('auprc')} lift {r.get('auprc_lift')} "
                  f"AUROC {r.get('auroc')} (base {r['base_rate']})")

    print(f"wrote {path} ({len(out)} rows); rung P3 representation = {p3_name}")
    return 0


if __name__ == "__main__":
    if len(sys.argv) < 4:
        raise SystemExit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2], sys.argv[3],
                  sys.argv[4] if len(sys.argv) > 4 else "unimol"))
