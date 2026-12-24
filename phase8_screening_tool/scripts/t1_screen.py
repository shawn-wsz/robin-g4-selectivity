#!/usr/bin/env python3
"""Plan v7 T1 - fit the tool, check it reproduces the spine, and score a library.

Four things happen here, in this order, and the order matters: the reproduction gate (prereg
P1) runs before anything is scored, so that a failure is recorded against an unscored library
rather than discovered afterwards.

  1. reproduction gate   refit the 224-term block on F-RNA-primary over N partitions and
                         compare against rerun_2026-12-23/tables/s1_spine_cells.csv
  2. shipped models      one EBM per declared cell, fitted on that cell entire
  3. applicability gate  max ECFP4 Tanimoto to the 24,572-row ROBIN library, leave-one-out
                         for any library drawn from ROBIN, at the 0.4 floor and across the
                         0.279-0.545 sensitivity range
  4. candidate table     score, explain each row from the shape functions, rank

    OMP_NUM_THREADS=1 python3 -I t1_screen.py <cache_dir> <rerun_dir> <out_dir> \\
        <library_tag> [n_partitions] [n_jobs]

`library_tag` is `robin_excluded` or the tag given to t1_features.py; `robin_excluded` is
built here from the ROBIN cache and needs no separate featurisation run.
"""
import sys
import os
import json
import time
import pickle

os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, average_precision_score
from interpret.glassbox import ExplainableBoostingClassifier

CACHE, RERUN, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
# Several libraries are scored from one fit: the reproduction gate and the two shipped models
# are the expensive part and are identical whatever is being scored.
LIBTAGS = [t for t in sys.argv[4].split(",") if t]
NPART = int(sys.argv[5]) if len(sys.argv) > 5 else 10
NJOBS = int(sys.argv[6]) if len(sys.argv) > 6 else 4
os.makedirs(OUT, exist_ok=True)
NSPLIT = 5
AD_FLOOR = 0.4
AD_RANGE = [0.279, 0.290, 0.357, 0.375, 0.400, 0.409, 0.460, 0.545]   # README rule 6 table
PBF_CROSSING = 0.758                                                   # s1_ebm_curves.csv
RNG = np.random.default_rng(0)


# --------------------------------------------------------------------------- spine pieces
def partition(groups, r):
    """Identical to s1_spine.partition - scaffold groups dealt into NSPLIT folds."""
    uniq = np.array(sorted(set(groups)))
    rs = np.random.default_rng(r).permutation(len(uniq))
    a = {u: int(rs[i] % NSPLIT) for i, u in enumerate(uniq)}
    fa = np.array([a[x] for x in groups])
    return [(np.where(fa != k)[0], np.where(fa == k)[0]) for k in range(NSPLIT)]


def new_ebm(names=None, seed=0):
    return ExplainableBoostingClassifier(random_state=seed, n_jobs=NJOBS, interactions=0,
                                         outer_bags=8, feature_names=names)


def metrics(y, s):
    base = float(np.mean(y))
    ap = float(average_precision_score(y, s))
    return dict(n=int(len(y)), n_pos=int(np.sum(y)), base_rate=base,
                auroc=float(roc_auc_score(y, s)), auprc=ap,
                auprc_lift=(ap / base if base else float("nan")))


def enrichment(y, s, frac=0.10, n_boot=2000):
    """Top-fraction precision, its lift over the base rate, and a bootstrap interval."""
    y = np.asarray(y)
    k = max(1, int(round(frac * len(y))))
    order = np.argsort(-np.asarray(s))
    base = float(y.mean())
    prec = float(y[order[:k]].mean())
    lifts = np.empty(n_boot)
    for b in range(n_boot):
        idx = RNG.integers(0, len(y), len(y))
        yb, sb = y[idx], np.asarray(s)[idx]
        ob = np.argsort(-sb)
        bb = yb.mean()
        lifts[b] = (yb[ob[:k]].mean() / bb) if bb > 0 else np.nan
    lo, hi = np.nanpercentile(lifts, [2.5, 97.5])
    return dict(top_frac=frac, k=k, top_precision=prec, base_rate=base,
                lift=(prec / base if base else float("nan")),
                lift_lo=float(lo), lift_hi=float(hi),
                screen_to_find_10_ranked=(10.0 / prec if prec > 0 else float("inf")),
                screen_to_find_10_random=(10.0 / base if base > 0 else float("inf")))



def both(y, s, frac=0.10):
    """metrics() and enrichment() merged; both report base_rate, so keep one."""
    m = metrics(y, s)
    e = enrichment(y, s, frac=frac)
    e.pop("base_rate", None)
    m.update(e)
    return m

# --------------------------------------------------------------------------- tanimoto
def max_tanimoto(query_fp, ref_fp, drop_self=False, chunk=256):
    """Max ECFP4 Tanimoto of each query row against every reference row.

    `drop_self` removes an exact self-match (Tanimoto 1.0 against an identical fingerprint),
    which is what makes the gate meaningful for a library drawn from ROBIN itself; the
    README's own derivation of the 0.4 floor is leave-one-out for the same reason.
    """
    A = ref_fp.astype(np.float32)
    pa = A.sum(1)
    best = np.zeros(len(query_fp), dtype=np.float32)
    arg = np.zeros(len(query_fp), dtype=np.int64)
    for i in range(0, len(query_fp), chunk):
        B = query_fp[i:i + chunk].astype(np.float32)
        inter = B @ A.T
        denom = B.sum(1)[:, None] + pa[None, :] - inter
        tan = np.divide(inter, denom, out=np.zeros_like(inter), where=denom > 0)
        if drop_self:
            tan[tan >= 0.999999] = -1.0
        arg[i:i + chunk] = tan.argmax(1)
        best[i:i + chunk] = tan[np.arange(len(B)), arg[i:i + chunk]]
    best[best < 0] = 0.0
    return best, arg


# --------------------------------------------------------------------------- main
def main():
    t0 = time.time()
    d = np.load(os.path.join(CACHE, "t1_robin.npz"), allow_pickle=True)
    desc_names = [str(x) for x in d["desc_names"]]
    int_names = [str(x) for x in d["int_names"]]
    int_terms = list(d["int_terms"])
    TERM_NAMES = desc_names + [int_names[i] for i in int_terms]
    Xblock = np.hstack([d["Xdesc"], d["Xint"][:, int_terms]])
    assert Xblock.shape[1] == len(TERM_NAMES)
    print(f"block: {Xblock.shape[1]} terms "
          f"({len(desc_names)} descriptors + {len(int_terms)} intensive)", flush=True)

    Y = d["Y"]
    SCAF = d["scaffold"].astype(str)
    int_ok = d["int_ok"]
    CELLS = {"F-RNA-primary": d["m_primary"] & int_ok,
             "F-RNA-vs-silent": d["m_silent"] & int_ok}
    for k, m in CELLS.items():
        print(f"  {k:16s} n={m.sum():6d} pos={Y[m].sum():5d} base={Y[m].mean():.4f}",
              flush=True)

    # ---------------- 1. reproduction gate, before anything is scored ----------------
    rep_path = os.path.join(OUT, "t1_reproduction.csv")
    committed = pd.read_csv(os.path.join(RERUN, "tables", "s1_spine_cells.csv"))
    com = committed[(committed["task"] == "F-RNA-primary") &
                    (committed["block"] == "desc+intensive") &
                    (committed["labels"] == "real")].set_index("partition")["auroc"]
    m = CELLS["F-RNA-primary"]
    idx = np.where(m)[0]
    Xp, yp, gp = Xblock[idx], Y[idx], SCAF[idx]
    rep = []
    _done = {}
    if os.path.exists(rep_path):
        _prev = pd.read_csv(rep_path)
        _done = {int(r.partition): float(r.auroc_here) for r in _prev.itertuples()}
        print(f"  resuming the gate: {len(_done)} partitions already on disk", flush=True)
    for r in range(NPART):
        if r in _done:
            a = _done[r]
        else:
            folds = partition(gp, r)
            s = np.empty(len(yp))
            for tr, te in folds:
                mod = new_ebm(seed=0)
                mod.fit(Xp[tr], yp[tr])
                s[te] = mod.predict_proba(Xp[te])[:, 1]
            a = float(roc_auc_score(yp, s))
        c = float(com.get(r, np.nan))
        rep.append(dict(partition=r, auroc_here=round(a, 6),
                        auroc_committed=(round(c, 6) if np.isfinite(c) else None),
                        diff=(round(a - c, 6) if np.isfinite(c) else None)))
        print(f"  repro p{r}: here {a:.4f} committed {c:.4f} diff {a-c:+.4f} "
              f"({time.time()-t0:.0f}s)", flush=True)
    rep_df = pd.DataFrame(rep)
    rep_df.to_csv(os.path.join(OUT, "t1_reproduction.csv"), index=False)
    dd = rep_df["diff"].dropna().to_numpy(dtype=float)
    gate = {"n_partitions": int(len(dd)),
            "mean_abs_diff": float(np.abs(dd).mean()),
            "mean_here": float(rep_df["auroc_here"].mean()),
            "mean_committed": float(rep_df["auroc_committed"].dropna().mean()),
            "pass_mean_abs_diff_le_0.010": bool(np.abs(dd).mean() <= 0.010)}
    gate["mean_offset"] = gate["mean_here"] - gate["mean_committed"]
    gate["pass_mean_within_0.020"] = bool(abs(gate["mean_offset"]) <= 0.020)
    gate["P1_pass"] = bool(gate["pass_mean_abs_diff_le_0.010"] and
                           gate["pass_mean_within_0.020"])
    print("\nP1 reproduction gate: " + json.dumps(gate, indent=2), flush=True)

    # ---------------- 2. the shipped models, one per declared cell ----------------
    # Fitting the 19,032-row cell is the expensive step, so a fitted model and its
    # out-of-fold summary are cached and a re-run reuses them. Deleting the cache files
    # forces a refit; the EBM is deterministic at a fixed seed, so a reuse and a refit
    # give the same model.
    shipped, cellinfo = {}, {}
    for cell, mk in CELLS.items():
        ii = np.where(mk)[0]
        mpath = os.path.join(CACHE, f"t1_shipped_{cell.replace('-', '_')}.pkl")
        if os.path.exists(mpath):
            with open(mpath, "rb") as fh:
                blob = pickle.load(fh)
            shipped[cell], cellinfo[cell] = blob["model"], blob["info"]
            print(f"  reused cached model for {cell}", flush=True)
            continue
        mod = new_ebm(names=TERM_NAMES, seed=0)
        mod.fit(Xblock[ii], Y[ii])
        shipped[cell] = mod
        oof = np.empty(len(ii))
        folds = partition(SCAF[ii], 0)
        for tr, te in folds:
            mm = new_ebm(seed=0)
            mm.fit(Xblock[ii][tr], Y[ii][tr])
            oof[te] = mm.predict_proba(Xblock[ii][te])[:, 1]
        cellinfo[cell] = dict(metrics_oof_partition0=metrics(Y[ii], oof),
                              enrichment_oof_partition0=enrichment(Y[ii], oof))
        with open(mpath, "wb") as fh:
            pickle.dump({"model": mod, "info": cellinfo[cell]}, fh)
        print(f"  fitted {cell}: oof p0 {cellinfo[cell]['metrics_oof_partition0']}",
              flush=True)

    # per-term importance of the shipped primary model, for the explanation column
    ex = shipped["F-RNA-primary"].explain_global().data()
    pd.DataFrame({"term": ex["names"], "importance": ex["scores"]}) \
        .sort_values("importance", ascending=False) \
        .to_csv(os.path.join(OUT, "t1_shipped_term_importance.csv"), index=False)

    # ---------------- 3-4. each library, from the same fit ----------------
    for LIBTAG in LIBTAGS:
        print(f"\n{'='*20} library {LIBTAG} {'='*20}", flush=True)
        # ---------------- 3. the library ----------------
        gate_fp = d["gate_fp"]
        gate_name = d["gate_name"].astype(str)
        gate_smiles = d["gate_smiles"].astype(str)

        lib = np.load(os.path.join(CACHE, f"t1_library_{LIBTAG}.npz"), allow_pickle=True)

        lib_desc_all = [str(x) for x in lib["desc_names_all"]]
        col = {n: i for i, n in enumerate(lib_desc_all)}
        missing = [n for n in desc_names if n not in col]
        if missing:
            raise SystemExit(f"library lacks descriptor columns: {missing[:5]}")
        Xl_desc = lib["Xdesc_all"][:, [col[n] for n in desc_names]]
        Xl = np.hstack([Xl_desc, lib["Xint"][:, int_terms]])
        ok = lib["parsed"] & lib["int_ok"] & np.isfinite(Xl).all(1)
        print(f"\nlibrary `{LIBTAG}`: {len(ok)} rows, {int(ok.sum())} featurised "
              f"({len(ok)-int(ok.sum())} unparsed or no conformer)", flush=True)

        sel = np.where(ok)[0]
        drop_self = LIBTAG.startswith("robin")
        tan, arg = max_tanimoto(lib["Xfp"][sel], gate_fp, drop_self=drop_self)
        print(f"  nearest-neighbour Tanimoto (self-match {'dropped' if drop_self else 'kept'}): "
              f"median {np.median(tan):.3f}, {100*np.mean(tan < AD_FLOOR):.1f}% below {AD_FLOOR}",
              flush=True)

        scores = {c: shipped[c].predict_proba(Xl[sel])[:, 1] for c in CELLS}

        # per-term contributions of the shipped primary model, in log-odds
        prim = shipped["F-RNA-primary"]
        try:
            contrib = np.asarray(prim.eval_terms(Xl[sel]))
        except Exception:
            contrib = np.vstack([np.asarray(prim.explain_local(Xl[sel][i:i + 1]).data(0)["scores"])
                                 for i in range(len(sel))])
        term_order = list(prim.term_names_)

        i_pbf = TERM_NAMES.index("pbf")
        rows = []
        for j, i in enumerate(sel):
            c = contrib[j]
            top = np.argsort(-np.abs(c))[:4]
            reasons = "; ".join(
                f"{term_order[t]}={Xl[i, TERM_NAMES.index(term_order[t])]:.4g} "
                f"({c[t]:+.3f})" for t in top)
            rows.append(dict(
                id=str(lib["id"][i]) if "id" in lib.files else str(lib["name"][i]),
                name=str(lib["name"][i]),
                smiles=str(lib["smiles"][i]),
                score_primary=float(scores["F-RNA-primary"][j]),
                score_silent=float(scores["F-RNA-vs-silent"][j]),
                pbf=float(Xl[i, i_pbf]),
                pbf_vs_crossing=("flatter" if Xl[i, i_pbf] < PBF_CROSSING else "less flat"),
                nn_tanimoto=float(tan[j]),
                nn_robin=gate_name[arg[j]],
                nn_robin_smiles=gate_smiles[arg[j]],
                in_domain=bool(tan[j] >= AD_FLOOR),
                verdict=("scored" if tan[j] >= AD_FLOOR else "refused: outside applicability domain"),
                top_terms=reasons,
            ))
        cand = pd.DataFrame(rows).sort_values("score_primary", ascending=False)
        cand.insert(0, "rank", np.arange(1, len(cand) + 1))
        cand.to_csv(os.path.join(OUT, f"t1_candidates_{LIBTAG}.csv"), index=False)

        # ---------------- 4. gate audit, planarity check, enrichment ----------------
        audit = [dict(floor=f, n=int(len(tan)), refused=int((tan < f).sum()),
                      refused_pct=round(100 * float((tan < f).mean()), 2))
                 for f in AD_RANGE]
        pd.DataFrame(audit).to_csv(os.path.join(OUT, f"t1_ad_audit_{LIBTAG}.csv"), index=False)

        scored = cand[cand["in_domain"]]
        top50 = scored.head(50)
        p5 = dict(n_top50=int(len(top50)),
                  frac_pbf_below_crossing=float((top50["pbf"] < PBF_CROSSING).mean()),
                  median_pbf_top50=float(top50["pbf"].median()),
                  median_pbf_all_scored=float(scored["pbf"].median()),
                  P5_pass=bool((top50["pbf"] < PBF_CROSSING).mean() >= 0.80))

        # Scaffold overlap with the fitted cell: these libraries are outside the fitted rows,
        # but a compound can still share a Bemis-Murcko scaffold with a training compound, and
        # that is the weaker sense in which it is "unseen".
        fit_scaf = set(SCAF[np.where(CELLS["F-RNA-primary"])[0]])
        lib_scaf = lib["scaffold"].astype(str)[sel]
        shared = np.array([s in fit_scaf for s in lib_scaf])

        out = {"library": LIBTAG, "P1_gate": gate, "cells": cellinfo,
               "library_rows": int(len(ok)), "library_featurised": int(ok.sum()),
               "scaffold_shared_with_fitted_cell": int(shared.sum()),
               "scaffold_shared_pct": round(100 * float(shared.mean()), 2),
               "refused_at_0.4": int((tan < AD_FLOOR).sum()),
               "refused_at_0.4_pct": round(100 * float((tan < AD_FLOOR).mean()), 2),
               "scored": int((tan >= AD_FLOOR).sum()),
               "nn_tanimoto_median": float(np.median(tan)),
               "self_match_dropped": bool(drop_self),
               "P5_planarity": p5, "seconds": round(time.time() - t0, 1)}

        # Measured enrichment, where the library carries ROBIN labels. Labels are read from the
        # library's source CSV and matched on id, so adding or changing a label definition costs
        # no re-featurisation.
        lab_csv = os.path.join(CACHE, f"t1_library_{LIBTAG}.csv")
        if os.path.exists(lab_csv):
            lab = pd.read_csv(lab_csv, dtype={"id": str}).set_index("id")
            ids = np.array([str(x) for x in lib["id"][sel]])
            meas = {}
            for ycol, hcol, tag in (("y", "has_label", "silent_rule"),
                                    ("y_restricted", "has_restricted", "restricted_rule")):
                if ycol not in lab.columns:
                    continue
                yl_all = lab[ycol].reindex(ids).to_numpy()
                hl = lab[hcol].reindex(ids).fillna(0).to_numpy().astype(bool)
                entry = {"n_determinable": int(hl.sum())}
                if hl.sum() > 20 and 0 < np.nansum(yl_all[hl]) < hl.sum():
                    yl = yl_all[hl].astype(int)
                    sl = scores["F-RNA-primary"][hl]
                    dom = tan[hl] >= AD_FLOOR
                    entry["all"] = both(yl, sl)
                    if dom.sum() > 20 and 0 < yl[dom].sum() < dom.sum():
                        entry["in_domain_only"] = both(yl[dom], sl[dom])
                else:
                    entry["not_evaluable"] = ("no determinable label on this library, or one "
                                              "class empty")
                meas[tag] = entry
            out["measured_on_labelled_subset"] = meas

            # The restricted task's reference point inside the fitted data: the same label
            # computed on the complete-case rows, so the held-out lift has something to sit
            # against. Both label definitions live in t1_library_robin.py.
            RNA_ALWAYS = ["AKTIP", "EWSR1", "Zika_NS5"]
            G4_ALWAYS = ["AKTIP", "BCL2", "CKIT", "EWSR1", "KRAS", "MYB", "MYC_Pu22", "RB1",
                         "VEGF", "Zika_NS5"]
            TGT = [str(x) for x in d["targets"]]
            H = d["H"]
            nbr = H[:, [TGT.index(t) for t in RNA_ALWAYS]].sum(1)
            nar = H[:, [TGT.index(t) for t in G4_ALWAYS]].sum(1)
            mr = int_ok & ((nbr > 0) | (nar == 0))
            yr = (nbr > 0).astype(int)
            jj = np.where(mr)[0]
            oofr = np.empty(len(jj))
            for tr, te in partition(SCAF[jj], 0):
                mm = new_ebm(seed=0)
                mm.fit(Xblock[jj][tr], yr[jj][tr])
                oofr[te] = mm.predict_proba(Xblock[jj][te])[:, 1]
            out["restricted_task_inside_complete_case"] = both(yr[jj], oofr)
            print("\nrestricted task inside the complete-case set: "
                  + json.dumps(out["restricted_task_inside_complete_case"], indent=2,
                               default=float), flush=True)
        with open(os.path.join(OUT, f"t1_summary_{LIBTAG}.json"), "w") as f:
            json.dump(out, f, indent=2, default=float)
        print("\n" + json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main()
