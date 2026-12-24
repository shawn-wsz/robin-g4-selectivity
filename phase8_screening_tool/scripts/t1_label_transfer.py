#!/usr/bin/env python3
"""Does the shipped model's six-target score transfer to the three-target restricted label?

Amendment A1 measures the shipped model on compounds excluded from the complete-case set,
scored against a restricted label (binds at least one of AKTIP, EWSR1, Zika_NS5). That check
changes two things at once: the label and the population. This script holds the population
fixed and changes only the label, so the two can be told apart.

The shipped F-RNA-vs-silent model is refitted out of fold on the complete-case rows, exactly
as `t1_screen.py` fits it, and that out-of-fold score is then evaluated against the restricted
label on the same rows. Comparing the result with the 5,282 excluded rows says whether the
failure there is the label or the population.

Usage: t1_label_transfer.py <cache_dir> <out_dir>
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from interpret.glassbox import ExplainableBoostingClassifier
from sklearn.metrics import average_precision_score, roc_auc_score

CACHE, OUT = sys.argv[1], sys.argv[2]
NSPLIT = 5
RNG = np.random.default_rng(0)
RESTR = ["AKTIP_hit", "EWSR1_hit", "Zika_NS5_hit"]
ALWAYS = ["AKTIP_hit", "BCL2_hit", "BCL_XL_hit", "CKIT_hit", "EWSR1_hit", "KRAS_hit",
          "MYB_hit", "MYC_Pu22_hit", "VEGF_hit", "Zika_NS5_hit"]


def partition(groups, r):
    """Identical to s1_spine.partition and t1_screen.partition."""
    uniq = np.array(sorted(set(groups)))
    rs = np.random.default_rng(r).permutation(len(uniq))
    a = {u: int(rs[i] % NSPLIT) for i, u in enumerate(uniq)}
    fa = np.array([a[x] for x in groups])
    return [(np.where(fa != k)[0], np.where(fa == k)[0]) for k in range(NSPLIT)]


def enrich(y, s, frac=0.10, n_boot=2000):
    y, s = np.asarray(y), np.asarray(s)
    k = max(1, int(round(frac * len(y))))
    base = float(y.mean())
    prec = float(y[np.argsort(-s)[:k]].mean())
    lifts = np.empty(n_boot)
    for b in range(n_boot):
        i = RNG.integers(0, len(y), len(y))
        yb, sb = y[i], s[i]
        bb = yb.mean()
        lifts[b] = yb[np.argsort(-sb)[:k]].mean() / bb if bb > 0 else np.nan
    lo, hi = np.nanpercentile(lifts, [2.5, 97.5])
    ap = float(average_precision_score(y, s))
    return dict(n=int(len(y)), n_pos=int(y.sum()), base_rate=base, k=k,
                auroc=float(roc_auc_score(y, s)), auprc=ap,
                auprc_lift=(ap / base if base else float("nan")),
                top_precision=prec, lift=(prec / base if base else float("nan")),
                lift_lo=float(lo), lift_hi=float(hi),
                screen_to_find_10_ranked=(10.0 / prec if prec > 0 else float("inf")),
                screen_to_find_10_random=(10.0 / base if base > 0 else float("inf")))


def main():
    d = np.load(os.path.join(CACHE, "t1_robin.npz"), allow_pickle=True)
    int_terms = list(d["int_terms"])
    Xblock = np.hstack([d["Xdesc"], d["Xint"][:, int_terms]])
    Y = d["Y"]
    SCAF = d["scaffold"].astype(str)
    ids = d["name"].astype(str)
    mm = d["m_silent"] & d["int_ok"]
    ii = np.where(mm)[0]
    print(f"F-RNA-vs-silent rows {len(ii)}, positives {int(Y[ii].sum())}, "
          f"base {Y[ii].mean():.5f}", flush=True)

    rob = pd.read_csv(os.path.join("data", "ROBIN", "SMM_full_results",
                                   "SMM_Target_Hits.csv"), low_memory=False)
    rob["Name"] = rob["Name"].astype(str)
    sub = rob.set_index("Name").reindex(ids[ii])
    pos = sub[RESTR].fillna(0).sum(axis=1).to_numpy() > 0
    neg = sub[ALWAYS].fillna(0).sum(axis=1).to_numpy() == 0
    det = pos | neg
    y_restr = pos.astype(int)
    print(f"restricted label determinable for {int(det.sum())} of {len(ii)}; "
          f"positives {int(y_restr[det].sum())}, base {y_restr[det].mean():.5f}", flush=True)

    oof = np.empty(len(ii))
    for f, (tr, te) in enumerate(partition(SCAF[ii], 0)):
        m = ExplainableBoostingClassifier(interactions=0, outer_bags=8, random_state=0)
        m.fit(Xblock[ii][tr], Y[ii][tr])
        oof[te] = m.predict_proba(Xblock[ii][te])[:, 1]
        print(f"  fold {f} done", flush=True)

    out = {"silent_label_on_complete_case": enrich(Y[ii], oof),
           "restricted_label_on_complete_case": enrich(y_restr[det], oof[det])}
    print(json.dumps(out, indent=2, default=float), flush=True)
    with open(os.path.join(OUT, "t1_label_transfer.json"), "w") as fh:
        json.dump(out, fh, indent=2, default=float)


if __name__ == "__main__":
    main()
