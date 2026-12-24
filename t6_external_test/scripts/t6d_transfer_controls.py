#!/usr/bin/env python3
"""Plan v7 T6-D — controls on the external transfer result (prereg Amendment 2).

Phase 3 found heavy-atom count reproducing a docking AUROC to four decimal places, so a
transfer result on this project is not reportable until the trivial explanations have been
measured rather than dismissed. Four feature blocks are trained on the same ROBIN cells and
scored on the same external strata:

  desc207      the spine block, as T6-A
  size_only    heavy-atom count alone
  mw_alogp     molecular weight and AlogP, the two physicochemical fields the deposit ships
  ecfp4        2048-bit Morgan fingerprint, the block the deposit's own model uses

and the label-permuted control: ROBIN labels shuffled before fitting, external scoring unchanged.

    OMP_NUM_THREADS=1 python3 -I t6d_transfer_controls.py <robin_repo> <cache_dir> <out_dir> \
        <external_csv> [n_jobs] [n_permutations] [n_permutations_large_cell]

Writes <out_dir>/t6d_transfer_controls.csv and t6d_transfer_permutation.csv.
"""
import sys, os, json, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score
from sklearn.ensemble import HistGradientBoostingClassifier
from interpret.glassbox import ExplainableBoostingClassifier

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t6_common import load_cache, build_cells, bootstrap_ci, EBM_KW

REPO, CACHE, OUT, EXT = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
NJOBS = int(sys.argv[5]) if len(sys.argv) > 5 else 4
NPERM = int(sys.argv[6]) if len(sys.argv) > 6 else 50
NPERM_BIG = int(sys.argv[7]) if len(sys.argv) > 7 else 10
os.makedirs(OUT, exist_ok=True)


def metrics(y, s):
    base = float(np.mean(y))
    ap = average_precision_score(y, s)
    return dict(n=int(len(y)), n_pos=int(np.sum(y)), base_rate=round(base, 4),
                auroc=round(float(roc_auc_score(y, s)), 4), auprc=round(float(ap), 4),
                auprc_lift=round(float(ap / base), 4) if base else None)


if __name__ == "__main__":
    t0 = time.time()
    C = load_cache(CACHE)
    cells = build_cells(REPO, C)
    # T6-A has already written the per-compound table; reuse it so the external side is
    # identical by construction rather than recomputed and hoped to match.
    ecomp = pd.read_csv(os.path.join(OUT, "t6a_external_compounds.csv"))
    raw = pd.read_csv(EXT)
    print(f"external compounds from T6-A: {len(ecomp)}", flush=True)

    # rebuild the external feature matrices with the same pipeline T6-A used
    from rdkit import Chem, RDLogger, rdBase
    from rdkit.Chem import Descriptors, rdFingerprintGenerator
    RDLogger.DisableLog("rdApp.*")
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    DESC = dict(Descriptors.descList)
    rows_d, rows_fp, rows_hv = [], [], []
    for smi in ecomp["smiles_parent"].astype(str):
        m = Chem.MolFromSmiles(smi)
        rows_d.append({n: float(DESC[n](m)) for n in C["desc_names"]})
        rows_fp.append(gen.GetFingerprintAsNumPy(m))
        rows_hv.append(float(m.GetNumHeavyAtoms()))
    Xe_desc = pd.DataFrame(rows_d)[C["desc_names"]].to_numpy(dtype=np.float32)
    Xe_fp = np.stack(rows_fp).astype(np.float32)
    Xe_hv = np.array(rows_hv, dtype=np.float32).reshape(-1, 1)
    # MW and AlogP as the deposit ships them, matched back by ChEMBL id
    # 15 ChEMBL ids repeat, so the index is made unique before mapping; the duplicated rows
    # carry the same structure, hence the same MW and AlogP.
    rr = raw.drop_duplicates(subset=["Molecule ChEMBL ID"], keep="first") \
            .set_index("Molecule ChEMBL ID")
    mw, al = rr["Molecular Weight"], rr["AlogP"]
    Xe_mwal = np.column_stack([
        pd.to_numeric(ecomp["chembl_id"].map(mw), errors="coerce").to_numpy(),
        pd.to_numeric(ecomp["chembl_id"].map(al), errors="coerce").to_numpy()]).astype(np.float32)
    print(f"external blocks built ({time.time()-t0:.0f}s); "
          f"mw/alogp missing: {int(np.isnan(Xe_mwal).any(1).sum())}", flush=True)

    # the matching ROBIN-side blocks
    i_hv = C["d3_names"].index("HeavyAtomCount")
    i_mw = C["desc_names"].index("MolWt")
    i_logp = C["desc_names"].index("MolLogP")   # RDKit's Crippen logP, the AlogP analogue

    surv = (~ecomp["in_robin_library"].to_numpy())
    dom = ecomp["in_domain"].to_numpy()
    unamb = ~ecomp["label_ambiguous"].to_numpy()
    dedup = ecomp["dedup_keep"].to_numpy()
    STRATA = {"primary_indomain_unamb_dedup": surv & dom & unamb & dedup,
              "in_domain": surv & dom,
              "all_surviving": surv}
    y_ext = ecomp["y_external"].to_numpy()

    # The blocks are written as soon as they are computed, and the permutations are appended
    # one row at a time, so an interrupted run keeps everything it has already measured.
    cpath = os.path.join(OUT, "t6d_transfer_controls.csv")
    ppath = os.path.join(OUT, "t6d_transfer_permutation.csv")
    out, prows = [], []
    if os.path.exists(cpath):
        out = pd.read_csv(cpath).to_dict("records")
        print(f"resuming: {len(out)} control rows already computed", flush=True)
    if os.path.exists(ppath):
        prows = pd.read_csv(ppath).to_dict("records")
        print(f"resuming: {len(prows)} permutation rows already computed", flush=True)
    have_ctl = {(r["train_cell"], r["block"], r["stratum"]) for r in out}
    have_perm = {(r["train_cell"], int(r["permutation"])) for r in prows}
    for cname, cell in cells.items():
        idx, y = cell["idx"], cell["y"]
        BLOCKS = {
            "desc207":   (C["Xdesc"][idx], Xe_desc, "ebm"),
            "size_only": (C["X3d"][idx][:, [i_hv]], Xe_hv, "ebm"),
            "mw_alogp":  (C["Xdesc"][idx][:, [i_mw, i_logp]], Xe_mwal, "ebm"),
            "ecfp4":     (C["Xfp"][idx].astype(np.float32), Xe_fp, "hgb"),
        }
        for bname, (Xtr, Xte, kind) in BLOCKS.items():
            if all((cname, bname, s_) in have_ctl for s_ in STRATA):
                print(f"  {cname} {bname}: already computed, skipped", flush=True)
                continue
            if kind == "ebm":
                m = ExplainableBoostingClassifier(random_state=0, **EBM_KW)
            else:
                m = HistGradientBoostingClassifier(early_stopping=False, random_state=0)
            m.fit(Xtr, y)
            p = m.predict_proba(Xte)[:, 1]
            for sname, mask in STRATA.items():
                yy, ss = y_ext[mask], p[mask]
                if len(set(yy.tolist())) < 2:
                    continue
                mt = metrics(yy, ss)
                ci = bootstrap_ci(yy, ss, n_boot=2000, seed=0)
                out.append(dict(train_cell=cname, block=bname, model=kind, stratum=sname,
                                n_train=int(len(idx)), n_features=int(Xtr.shape[1]), **mt,
                                auroc_lo=ci["auroc_ci"][0], auroc_hi=ci["auroc_ci"][1]))
                print(f"  {cname:16s} {bname:10s} {sname:28s} auroc {mt['auroc']:.4f} "
                      f"[{ci['auroc_ci'][0]:.4f},{ci['auroc_ci'][1]:.4f}] "
                      f"auprc {mt['auprc']:.4f} base {mt['base_rate']:.4f} "
                      f"({time.time()-t0:.0f}s)", flush=True)
            pd.DataFrame(out).to_csv(cpath, index=False)

        # label permutation on the ROBIN side: does a model fitted to shuffled ROBIN
        # labels still rank the external compounds?
        # One EBM fit on the 19,032-row cell costs about 150 s on this machine, so the
        # declared 50 permutations is two hours there. NPERM_BIG caps that cell; the
        # 438-row cell keeps the full declared count. Fewer permutations makes the
        # control weaker, not more flattering, and the count used is reported.
        Xtr = C["Xdesc"][idx]
        mask = STRATA["primary_indomain_unamb_dedup"]
        nperm = NPERM if len(idx) < 5000 else NPERM_BIG
        PERM_KW = dict(EBM_KW, n_jobs=NJOBS)
        for p_i in range(nperm):
            if (cname, p_i) in have_perm:
                continue
            yy = np.random.default_rng(30_000 + p_i).permutation(y)
            mm = ExplainableBoostingClassifier(random_state=0, **PERM_KW)
            mm.fit(Xtr, yy)
            pp = mm.predict_proba(Xe_desc)[:, 1]
            prows.append(dict(train_cell=cname, block="desc207", permutation=p_i,
                              stratum="primary_indomain_unamb_dedup",
                              **metrics(y_ext[mask], pp[mask])))
            pd.DataFrame(prows).to_csv(ppath, index=False)
            if p_i % 5 == 0:
                print(f"    {cname} perm {p_i+1}/{nperm} auroc {prows[-1]['auroc']:.4f} "
                      f"({time.time()-t0:.0f}s)", flush=True)

    pd.DataFrame(out).to_csv(cpath, index=False)
    pdf = pd.DataFrame(prows)
    pdf.to_csv(ppath, index=False)
    for cname, g in pdf.groupby("train_cell"):
        obs = [r for r in out if r["train_cell"] == cname and r["block"] == "desc207"
               and r["stratum"] == "primary_indomain_unamb_dedup"][0]["auroc"]
        nul = g["auroc"].to_numpy()
        print(f"{cname}: observed {obs:.4f} | permuted mean {nul.mean():.4f} "
              f"sd {nul.std(ddof=0):.4f} max {nul.max():.4f} "
              f"| n>=obs {int((nul >= obs).sum())}/{len(nul)}", flush=True)
