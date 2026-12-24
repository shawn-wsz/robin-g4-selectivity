#!/usr/bin/env python3
"""Add the F-RNA-vs-silent model's own explanations to each candidate table.

`t1_screen.py` reports both cells' scores but explains only the F-RNA-primary one, because
that cell is the project's declared primary. The published-ligand placement makes the other
cell the one worth reading, and a score shown without the contributions that produced it
cannot be checked, so this script writes `top_terms_silent` beside `top_terms` and emits the
silent model's per-term importance for comparison with the committed
`rerun_2026-12-23/tables/s1_ebm_term_importance.csv`, which was fitted on that same cell.

Usage: t1_explain_silent.py <cache_dir> <rerun_dir> <tables_dir> <libtag[,libtag...]>
"""
import os
import pickle
import sys

import numpy as np
import pandas as pd

CACHE, RERUN, OUT, LIBTAGS = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4].split(",")


def main():
    d = np.load(os.path.join(CACHE, "t1_robin.npz"), allow_pickle=True)
    desc_names = [str(x) for x in d["desc_names"]]
    int_names = [str(x) for x in d["int_names"]]
    int_terms = list(d["int_terms"])
    TERM_NAMES = desc_names + [int_names[i] for i in int_terms]

    with open(os.path.join(CACHE, "t1_shipped_F_RNA_vs_silent.pkl"), "rb") as fh:
        mod = pickle.load(fh)["model"]

    ex = mod.explain_global().data()
    imp = (pd.DataFrame({"term": ex["names"], "importance": ex["scores"]})
             .sort_values("importance", ascending=False).reset_index(drop=True))
    imp.to_csv(os.path.join(OUT, "t1_shipped_term_importance_silent.csv"), index=False)

    com = pd.read_csv(os.path.join(RERUN, "tables", "s1_ebm_term_importance.csv")) \
            .reset_index(drop=True)
    here_rank = int(imp.index[imp.term == "pbf"][0]) + 1
    com_rank = int(com.index[com.term == "pbf"][0]) + 1
    print(f"pbf, F-RNA-vs-silent fitted here : rank {here_rank} of {len(imp)}, "
          f"importance {float(imp.importance[imp.term == 'pbf'].iloc[0]):.4f}")
    print(f"pbf, committed s1_ebm_term_importance.csv: rank {com_rank} of {len(com)}, "
          f"importance {float(com.importance[com.term == 'pbf'].iloc[0]):.4f}")
    top10_here = list(imp.term[:10])
    top10_com = list(com.term[:10])
    print(f"top-10 terms shared with the committed table: "
          f"{len(set(top10_here) & set(top10_com))} of 10")
    print("  here     :", top10_here)
    print("  committed:", top10_com)

    order = list(mod.term_names_)
    for tag in LIBTAGS:
        lib = np.load(os.path.join(CACHE, f"t1_library_{tag}.npz"), allow_pickle=True)
        col = {n: i for i, n in enumerate(str(x) for x in lib["desc_names_all"])}
        Xl = np.hstack([lib["Xdesc_all"][:, [col[n] for n in desc_names]],
                        lib["Xint"][:, int_terms]])
        ok = lib["parsed"] & lib["int_ok"] & np.isfinite(Xl).all(1)
        sel = np.where(ok)[0]
        contrib = np.asarray(mod.eval_terms(Xl[sel]))

        # the candidate table is written sorted by score, not in library-row order, so the
        # explanations are keyed by the library id rather than assigned positionally
        lib_id = np.array([str(x) for x in (lib["id"] if "id" in lib.files else lib["name"])])
        by_id = {}
        for j in range(len(sel)):
            c = contrib[j]
            top = np.argsort(-np.abs(c))[:4]
            by_id[lib_id[sel[j]]] = "; ".join(
                f"{order[t]}={Xl[sel[j], TERM_NAMES.index(order[t])]:.4g} ({c[t]:+.3f})"
                for t in top)
        assert len(by_id) == len(sel), (tag, "library ids are not unique")

        path = os.path.join(OUT, f"t1_candidates_{tag}.csv")
        cand = pd.read_csv(path)
        cand["top_terms_silent"] = cand["id"].astype(str).map(by_id)
        miss = int(cand.top_terms_silent.isna().sum())
        assert miss == 0, (tag, f"{miss} candidate rows had no matching library id")
        cand.to_csv(path, index=False)
        print(f"  {tag}: wrote top_terms_silent for {len(cand)} rows")

    for name in ("t1_top50_silent.csv", "t1_top50_primary.csv"):
        p = os.path.join(OUT, name)
        if not os.path.exists(p):
            continue
        t = pd.read_csv(p)
        full = pd.read_csv(os.path.join(OUT, "t1_candidates_chembl_approved.csv"))
        t = t.drop(columns=[c for c in ("top_terms_silent",) if c in t.columns]) \
             .merge(full[["id", "top_terms_silent"]], on="id", how="left")
        t.to_csv(p, index=False)
        print(f"  refreshed {name}")


if __name__ == "__main__":
    main()
