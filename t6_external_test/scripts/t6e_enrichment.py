#!/usr/bin/env python3
"""Plan v7 T6-E — enrichment at the top of the external ranking (prereg Amendment 3).

Plan v7 T1 says to headline the tool's output in user units, enrichment and
compounds-to-screen, never AUROC. AUROC is a whole-ranking statistic and a model can hold a
good one while the top of its list is poor, which is the part a screening user actually reads.
This script measures the top of the list.

Reads the per-compound table T6-A wrote; fits nothing.

    python3 -I t6e_enrichment.py <tables_dir>

Writes <tables_dir>/t6e_enrichment.csv.
"""
import sys, os
import numpy as np
import pandas as pd

TAB = sys.argv[1]
FRACTIONS = [0.01, 0.02, 0.05, 0.10, 0.20, 0.50]


def enrichment(y, p, frac):
    """Actives among the top `frac` of the ranking, over the base rate."""
    n = len(y)
    k = max(1, int(round(frac * n)))
    order = np.argsort(-p, kind="stable")
    top = y[order[:k]]
    base = float(y.mean())
    return dict(k=k, n_actives_top=int(top.sum()), hit_rate_top=round(float(top.mean()), 4),
                base_rate=round(base, 4),
                enrichment=round(float(top.mean() / base), 4) if base else None)


if __name__ == "__main__":
    d = pd.read_csv(os.path.join(TAB, "t6a_external_compounds.csv"))
    surv = ~d["in_robin_library"].to_numpy()
    dom = d["in_domain"].to_numpy()
    unamb = ~d["label_ambiguous"].to_numpy()
    dedup = d["dedup_keep"].to_numpy()
    STRATA = {"primary_indomain_unamb_dedup": surv & dom & unamb & dedup,
              "in_domain": surv & dom,
              "all_surviving": surv}
    rows = []
    for cell in ["F-RNA-vs-silent", "F-RNA-primary"]:
        col = f"pred_{cell}"
        for sname, mask in STRATA.items():
            y = d.loc[mask, "y_external"].to_numpy()
            p = d.loc[mask, col].to_numpy()
            for f in FRACTIONS:
                rows.append(dict(train_cell=cell, stratum=sname, n=int(mask.sum()),
                                 top_fraction=f, **enrichment(y, p, f)))
            # compounds-to-screen-to-find-ten, the second unit plan v7 T1 names
            order = np.argsort(-p, kind="stable")
            cum = np.cumsum(y[order])
            hit10 = int(np.argmax(cum >= 10) + 1) if cum[-1] >= 10 else None
            rows.append(dict(train_cell=cell, stratum=sname, n=int(mask.sum()),
                             top_fraction=None, k=hit10,
                             n_actives_top=10 if hit10 else None,
                             base_rate=round(float(y.mean()), 4),
                             enrichment=round(10 / hit10 / float(y.mean()), 4) if hit10 else None,
                             note="compounds_to_screen_to_find_ten"))
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(TAB, "t6e_enrichment.csv"), index=False)
    pd.set_option("display.width", 200)
    print(out.to_string(index=False))
