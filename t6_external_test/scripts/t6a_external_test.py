#!/usr/bin/env python3
"""Plan v7 T6-A — train on ROBIN, test on the external ChEMBL-derived G-quadruplex activity set.

The external archive is untrusted downloaded data: it is read from the path given on the command
line, never executed, and nothing is imported from its directory.

    OMP_NUM_THREADS=1 python3 -I t6a_external_test.py <robin_repo> <cache_dir> <out_dir> \
        <external_archive_or_csv> [n_jobs]

Writes, in <out_dir>:
  t6a_external_compounds.csv   per-compound: label, prediction, AD verdict, nearest neighbour
  t6a_external_cells.csv       one row per (training cell x stratum) with metrics and CIs
  t6a_external_summary.json    counts, overlap, refusal rate, and the deposited-vs-found check
"""
import sys, os, io, json, time, zipfile
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import pandas as pd
from multiprocessing import Pool
from sklearn.metrics import roc_auc_score, average_precision_score
from interpret.glassbox import ExplainableBoostingClassifier

from rdkit import Chem, RDLogger, DataStructs
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Chem.MolStandardize import rdMolStandardize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t6_common import load_cache, build_cells, bootstrap_ci, EBM_KW

RDLogger.DisableLog("rdApp.*")
REPO, CACHE, OUT, EXT = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
NJOBS = int(sys.argv[5]) if len(sys.argv) > 5 else 4
os.makedirs(OUT, exist_ok=True)
AD_FLOOR = 0.4                      # standing rule 6
FPSIZE, RADIUS = 2048, 2
DEPOSITED = dict(n_records=954, n_class1=441, n_class0=513)   # [INHERITED] from the deposit

_chooser = rdMolStandardize.LargestFragmentChooser()
_gen = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=FPSIZE)
DESC = [(n, f) for n, f in Descriptors.descList]


# ---------------------------------------------------------------- reading the archive
def read_external(path):
    """Pull the one tabular file out of the deposited archive, or read a csv/xlsx directly."""
    def _load(name, raw):
        low = name.lower()
        if low.endswith((".csv", ".tsv", ".txt")):
            sep = "\t" if low.endswith(".tsv") else None
            return pd.read_csv(io.BytesIO(raw), sep=sep, engine="python")
        if low.endswith((".xlsx", ".xls")):
            return pd.read_excel(io.BytesIO(raw))
        return None

    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            members = [m for m in z.namelist() if not m.endswith("/")]
            print("archive members:", members, flush=True)
            cands = []
            for m in members:
                if os.path.basename(m).startswith((".", "__MACOSX")):
                    continue
                df = _load(m, z.read(m))
                if df is None or df.empty:
                    continue
                cols = {str(c).strip().lower() for c in df.columns}
                score = sum(k in " ".join(cols) for k in ("smiles", "chembl", "class"))
                cands.append((score, len(df), m, df))
            if not cands:
                raise SystemExit("no tabular file with SMILES found in the archive")
            cands.sort(key=lambda t: (t[0], t[1]), reverse=True)
            score, n, m, df = cands[0]
            print(f"using member {m!r}: {n} rows, {len(df.columns)} columns", flush=True)
            return df, m
    low = path.lower()
    with open(path, "rb") as f:
        raw = f.read()
    df = _load(path, raw)
    if df is None:
        raise SystemExit(f"cannot read {path} as a table")
    return df, os.path.basename(path)


def pick(df, *keys):
    """Find a column whose lowercased name contains all of `keys`."""
    for c in df.columns:
        lc = str(c).strip().lower()
        if all(k in lc for k in keys):
            return c
    return None


# ---------------------------------------------------------------- featurising externals
def row_feats(args):
    i, smi = args
    m = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
    if m is None:
        return i, None
    try:
        m = _chooser.choose(m)
    except Exception:
        return i, None
    fp = np.zeros(FPSIZE, dtype=np.uint8)
    fp[:] = _gen.GetFingerprintAsNumPy(m)
    d = {}
    for nm, f in DESC:
        try:
            d[nm] = float(f(m))
        except Exception:
            d[nm] = np.nan
    try:
        scaf = Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m)) or Chem.MolToSmiles(m)
    except Exception:
        scaf = Chem.MolToSmiles(m)
    return i, (Chem.MolToSmiles(m), Chem.MolToInchiKey(m), scaf, fp, d)


def to_bitvects(fp_matrix):
    out = []
    for row in fp_matrix:
        bv = DataStructs.ExplicitBitVect(len(row))
        bv.SetBitsFromList([int(i) for i in np.nonzero(row)[0]])
        out.append(bv)
    return out


def metrics(y, s):
    base = float(np.mean(y))
    ap = average_precision_score(y, s)
    return dict(n=int(len(y)), n_pos=int(np.sum(y)), base_rate=round(base, 4),
                auroc=round(float(roc_auc_score(y, s)), 4), auprc=round(float(ap), 4),
                auprc_lift=round(float(ap / base), 4) if base else None)


if __name__ == "__main__":
    t0 = time.time()
    raw, member = read_external(EXT)
    print(f"external table: {len(raw)} rows", flush=True)
    print("columns:", list(raw.columns), flush=True)

    c_smi = pick(raw, "smiles") or pick(raw, "smile")
    c_cls = (pick(raw, "activity", "class") or pick(raw, "class")
             or pick(raw, "label") or pick(raw, "active"))
    c_id = pick(raw, "chembl") or pick(raw, "molecule", "id")
    c_name = pick(raw, "name")
    if c_smi is None or c_cls is None:
        raise SystemExit(f"need a SMILES and a class column; found {list(raw.columns)}")
    print(f"smiles={c_smi!r} class={c_cls!r} id={c_id!r} name={c_name!r}", flush=True)

    c_rel = pick(raw, "relation")
    c_val = pick(raw, "standard", "value")
    c_typ = pick(raw, "standard", "type")
    ext = pd.DataFrame({
        "chembl_id": raw[c_id].astype(str) if c_id else "",
        "mol_name": raw[c_name].astype(str) if c_name else "",
        "smiles_deposited": raw[c_smi].astype(str),
        "y_external": pd.to_numeric(raw[c_cls], errors="coerce"),
        "relation": raw[c_rel].astype(str).str.strip("'\" ") if c_rel else "",
        "value": pd.to_numeric(raw[c_val], errors="coerce") if c_val else np.nan,
        "activity_type": raw[c_typ].astype(str) if c_typ else "",
    })
    n_unparsed_label = int(ext["y_external"].isna().sum())
    ext = ext.dropna(subset=["y_external"]).reset_index(drop=True)
    ext["y_external"] = ext["y_external"].astype(int)
    found = dict(n_records=int(len(raw)), n_class1=int((ext["y_external"] == 1).sum()),
                 n_class0=int((ext["y_external"] == 0).sum()))
    print("deposited:", DEPOSITED, "| found:", found, flush=True)

    # ---- featurise the external compounds with the project's own pipeline ----
    with Pool(NJOBS) as pool:
        res = pool.map(row_feats, list(enumerate(ext["smiles_deposited"].tolist())), chunksize=32)
    got = {i: v for i, v in res if v is not None}
    keep = sorted(got)
    print(f"parsed {len(keep)} / {len(ext)} external SMILES ({time.time()-t0:.0f}s)", flush=True)
    ext = ext.iloc[keep].reset_index(drop=True)
    ext["smiles_parent"] = [got[i][0] for i in keep]
    ext["inchikey"] = [got[i][1] for i in keep]
    ext["scaffold"] = [got[i][2] for i in keep]
    Xfp_ext = np.stack([got[i][3] for i in keep])
    dext = pd.DataFrame([got[i][4] for i in keep])

    C = load_cache(CACHE)
    desc_names = C["desc_names"]
    missing = [n for n in desc_names if n not in dext.columns]
    if missing:
        raise SystemExit(f"descriptor names absent for externals: {missing[:5]}")
    X_ext = dext[desc_names].to_numpy(dtype=np.float32)
    bad = ~np.isfinite(X_ext).all(1)
    print(f"external rows with a non-finite descriptor: {int(bad.sum())}", flush=True)

    # ---- the ROBIN library, for overlap and the applicability domain ----
    # Standing rule 6's derivation uses the FULL library, not the complete-case subset.
    hits = pd.read_csv(os.path.join(REPO, "SMM_full_results", "SMM_Target_Hits.csv"))
    lib_smiles = hits["Smile"].dropna().astype(str).tolist()
    with Pool(NJOBS) as pool:
        lres = pool.map(row_feats, list(enumerate(lib_smiles)), chunksize=64)
    lgot = {i: v for i, v in lres if v is not None}
    lkeep = sorted(lgot)
    lib_keys = {lgot[i][1] for i in lkeep}
    lib_scaf = {lgot[i][2] for i in lkeep}
    Xfp_lib = np.stack([lgot[i][3] for i in lkeep])
    print(f"ROBIN library: {len(lkeep)} parsed of {len(lib_smiles)} "
          f"({time.time()-t0:.0f}s)", flush=True)

    ext["in_robin_library"] = ext["inchikey"].isin(lib_keys)
    n_overlap = int(ext["in_robin_library"].sum())
    print(f"external compounds also in the ROBIN library: {n_overlap}", flush=True)

    lib_bv = to_bitvects(Xfp_lib)
    ext_bv = to_bitvects(Xfp_ext)
    nn, nn_idx = np.empty(len(ext_bv)), np.empty(len(ext_bv), dtype=int)
    for i, bv in enumerate(ext_bv):
        sims = DataStructs.BulkTanimotoSimilarity(bv, lib_bv)
        j = int(np.argmax(sims))
        nn[i], nn_idx[i] = sims[j], j
    ext["nn_tanimoto_to_library"] = np.round(nn, 4)
    ext["nn_library_compound"] = [hits["Name"].dropna().astype(str).to_numpy()[lkeep[j]]
                                  if lkeep[j] < len(hits) else "" for j in nn_idx]
    ext["in_domain"] = ext["nn_tanimoto_to_library"] >= AD_FLOOR
    ext["scaffold_in_library"] = ext["scaffold"].isin(lib_scaf)

    # ---- the two label strata added by prereg Amendment 1, built from labels alone ----
    # Unambiguous: a class-0 record whose relation is "<" or "<=" states the class-1
    # condition (IC50 at most the stated value) and is negative only by the boundary
    # convention at exactly 1,000 nM. Those records are dropped from this stratum.
    ext["label_ambiguous"] = (ext["y_external"] == 0) & ext["relation"].isin(["<", "<="])
    # Deduplicated: one row per ChEMBL ID. A compound carrying both classes is dropped
    # outright rather than resolved, since neither row can be preferred without a rule.
    byid = ext.groupby("chembl_id")["y_external"].nunique()
    conflicted = set(byid[byid > 1].index)
    ext["label_conflicted"] = ext["chembl_id"].isin(conflicted)
    first = ~ext.duplicated(subset=["chembl_id"], keep="first")
    ext["dedup_keep"] = first & (~ext["label_conflicted"])
    print(f"ambiguous class-0 records: {int(ext['label_ambiguous'].sum())} | "
          f"compounds with both classes: {len(conflicted)} | "
          f"rows kept after dedup: {int(ext['dedup_keep'].sum())}", flush=True)

    # ---- train on each ROBIN cell, predict the externals ----
    cells = build_cells(REPO, C)
    cell_rows, pred_cols = [], {}
    for cname, cell in cells.items():
        idx, y = cell["idx"], cell["y"]
        Xtr = C["Xdesc"][idx]
        m = ExplainableBoostingClassifier(random_state=0, **EBM_KW)
        m.fit(Xtr, y)
        p = m.predict_proba(X_ext)[:, 1]
        pred_cols[f"pred_{cname}"] = np.round(p, 6)
        print(f"  fitted {cname}: n={len(idx)} n_pos={int(y.sum())} "
              f"({time.time()-t0:.0f}s)", flush=True)

        surv = (~ext["in_robin_library"].to_numpy()) & (~bad)
        dom = ext["in_domain"].to_numpy()
        unamb = ~ext["label_ambiguous"].to_numpy()
        dedup = ext["dedup_keep"].to_numpy()
        sdis = ~ext["scaffold_in_library"].to_numpy()
        STRATA = {
            # declared primary (prereg Amendment 1)
            "primary_indomain_unamb_dedup": surv & dom & unamb & dedup,
            # declared secondary strata, each isolating one choice
            "in_domain":          surv & dom,
            "all_surviving":      surv,
            "unamb_dedup_alldomain": surv & unamb & dedup,
            "in_domain_unambiguous": surv & dom & unamb,
            "in_domain_dedup":    surv & dom & dedup,
            "scaffold_disjoint":  surv & sdis,
            "in_domain_scaffold_disjoint": surv & dom & sdis,
            "primary_scaffold_disjoint":   surv & dom & unamb & dedup & sdis,
        }
        for sname, mask in STRATA.items():
            yy = ext.loc[mask, "y_external"].to_numpy()
            ss = p[mask]
            if len(set(yy.tolist())) < 2:
                cell_rows.append(dict(train_cell=cname, stratum=sname, n=int(mask.sum()),
                                      note="stratum has only one class"))
                continue
            mt = metrics(yy, ss)
            ci = bootstrap_ci(yy, ss, n_boot=2000, seed=0)
            cell_rows.append(dict(
                train_cell=cname, stratum=sname, n_train=int(len(idx)),
                n_train_pos=int(y.sum()), **mt,
                auroc_lo=ci["auroc_ci"][0], auroc_hi=ci["auroc_ci"][1],
                auprc_lo=ci["auprc_ci"][0], auprc_hi=ci["auprc_ci"][1]))
            print(f"    {sname:28s} n={mt['n']:4d} auroc {mt['auroc']:.4f} "
                  f"[{ci['auroc_ci'][0]:.4f},{ci['auroc_ci'][1]:.4f}] "
                  f"auprc {mt['auprc']:.4f} base {mt['base_rate']:.4f}", flush=True)

    for k, v in pred_cols.items():
        ext[k] = v
    ext.drop(columns=["smiles_deposited"]).to_csv(
        os.path.join(OUT, "t6a_external_compounds.csv"), index=False)
    pd.DataFrame(cell_rows).to_csv(os.path.join(OUT, "t6a_external_cells.csv"), index=False)

    surv = (~ext["in_robin_library"].to_numpy()) & (~bad)
    summ = dict(
        source_doi="10.17632/cn86scxtx3.1", archive_member=member,
        deposited=DEPOSITED, found=found,
        counts_match=bool(found["n_records"] == DEPOSITED["n_records"] and
                          found["n_class1"] == DEPOSITED["n_class1"] and
                          found["n_class0"] == DEPOSITED["n_class0"]),
        n_unparsed_label=n_unparsed_label,
        n_smiles_parsed=int(len(ext)),
        n_nonfinite_descriptors=int(bad.sum()),
        n_overlap_with_robin=n_overlap,
        overlap=[dict(chembl_id=str(r.chembl_id), name=str(r.mol_name),
                      y_external=int(r.y_external),
                      nn=float(r.nn_tanimoto_to_library),
                      robin_name=str(r.nn_library_compound))
                 for r in ext.loc[ext["in_robin_library"]].itertuples()][:40],
        n_surviving=int(surv.sum()),
        n_in_domain=int((surv & ext["in_domain"].to_numpy()).sum()),
        refusal_rate_ad=round(float(1 - (surv & ext["in_domain"].to_numpy()).sum() / max(surv.sum(), 1)), 4),
        nn_tanimoto_median=round(float(np.median(ext.loc[surv, "nn_tanimoto_to_library"])), 4),
        nn_tanimoto_p90=round(float(np.percentile(ext.loc[surv, "nn_tanimoto_to_library"], 90)), 4),
        n_scaffold_shared=int((surv & ext["scaffold_in_library"].to_numpy()).sum()),
        n_label_ambiguous=int(ext["label_ambiguous"].sum()),
        n_compounds_both_classes=int(ext.loc[ext["label_conflicted"], "chembl_id"].nunique()),
        n_duplicate_rows=int(len(ext) - ext["chembl_id"].nunique()),
        n_primary_stratum=int((surv & ext["in_domain"].to_numpy() &
                               (~ext["label_ambiguous"].to_numpy()) &
                               ext["dedup_keep"].to_numpy()).sum()),
        activity_types=sorted(set(ext["activity_type"].astype(str))),
        relation_counts={k: int(v) for k, v in ext["relation"].value_counts().items()},
        ad_floor=AD_FLOOR, fp=dict(radius=RADIUS, bits=FPSIZE),
        n_desc=len(desc_names), robin_library_parsed=int(len(lkeep)),
        seconds=round(time.time() - t0, 1))
    with open(os.path.join(OUT, "t6a_external_summary.json"), "w") as f:
        json.dump(summ, f, indent=2)
    print(json.dumps(summ, indent=2))
