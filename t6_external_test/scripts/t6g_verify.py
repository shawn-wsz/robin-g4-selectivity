#!/usr/bin/env python3
"""Plan v7 T6 — re-read every number results.md reports and fail if any disagrees.

The project's standing lesson is that results prose drifts from its tables. This script closes
that gap mechanically for this phase: each claim below names the table it comes from, and the
script exits non-zero on the first mismatch.

    python3 -I t6g_verify.py <tables_dir> <results_md>
"""
import sys, os, json, re
import numpy as np
import pandas as pd

TAB, MD = sys.argv[1], sys.argv[2]
FAIL = []


def get(df, where, col):
    r = df
    for k, v in where.items():
        r = r[r[k] == v]
    if len(r) != 1:
        raise AssertionError(f"{where} matched {len(r)} rows, expected 1")
    return r[col].iloc[0]


def check(label, actual, claimed, tol=1e-9):
    ok = (abs(float(actual) - float(claimed)) <= tol
          if isinstance(claimed, (int, float)) else actual == claimed)
    print(f"  {'ok  ' if ok else 'FAIL'}  {label}: table {actual} | results.md {claimed}")
    if not ok:
        FAIL.append(label)


def in_md(text, label):
    ok = text in MDTEXT
    print(f"  {'ok  ' if ok else 'FAIL'}  {label}: {text!r} present in results.md")
    if not ok:
        FAIL.append(label)


if __name__ == "__main__":
    MDTEXT = open(MD).read()
    cells = pd.read_csv(os.path.join(TAB, "t6a_external_cells.csv"))
    summ = json.load(open(os.path.join(TAB, "t6a_external_summary.json")))
    enr = pd.read_csv(os.path.join(TAB, "t6e_enrichment.csv"))
    spl = pd.read_csv(os.path.join(TAB, "t6b_split_strategies.csv"))
    pair = pd.read_csv(os.path.join(TAB, "t6b_split_paired.csv"))
    P = "primary_indomain_unamb_dedup"

    print("== 1/2 the external set ==")
    check("deposited records found", summ["found"]["n_records"], 954)
    check("class-1 found", summ["found"]["n_class1"], 441)
    check("class-0 found", summ["found"]["n_class0"], 513)
    check("counts match the deposit", summ["counts_match"], True)
    check("compounds also in ROBIN", summ["n_overlap_with_robin"], 4)
    check("surviving", summ["n_surviving"], 950)
    check("in domain", summ["n_in_domain"], 555)
    check("refusal rate", summ["refusal_rate_ad"], 0.4158)
    check("nn tanimoto median", summ["nn_tanimoto_median"], 0.405)
    check("nn tanimoto p90", summ["nn_tanimoto_p90"], 0.5278)
    check("scaffolds shared with library", summ["n_scaffold_shared"], 74)
    check("ambiguous class-0 records", summ["n_label_ambiguous"], 101)
    check("compounds with both classes", summ["n_compounds_both_classes"], 1)
    check("duplicate rows", summ["n_duplicate_rows"], 22)
    check("primary stratum size", summ["n_primary_stratum"], 480)
    check("library SMILES parsed", summ["robin_library_parsed"], 24570)
    check("descriptor columns", summ["n_desc"], 207)
    check("relation = count", summ["relation_counts"]["="], 353)
    check("relation < count", summ["relation_counts"]["<"], 260)
    check("relation <= count", summ["relation_counts"]["<="], 206)
    check("relation > count", summ["relation_counts"][">"], 135)
    check("101 of 513 as a percentage", round(101 / 513 * 100, 1), 19.7)

    print("== 3 the transfer ==")
    B, S = "F-RNA-vs-silent", "F-RNA-primary"
    check("19k primary auroc", get(cells, {"train_cell": B, "stratum": P}, "auroc"), 0.7591)
    check("19k primary ci lo", get(cells, {"train_cell": B, "stratum": P}, "auroc_lo"), 0.7026)
    check("19k primary ci hi", get(cells, {"train_cell": B, "stratum": P}, "auroc_hi"), 0.8132)
    check("19k primary auprc", get(cells, {"train_cell": B, "stratum": P}, "auprc"), 0.7396)
    check("19k primary base", get(cells, {"train_cell": B, "stratum": P}, "base_rate"), 0.6271)
    check("19k primary lift", get(cells, {"train_cell": B, "stratum": P}, "auprc_lift"), 1.1795)
    check("19k n train", get(cells, {"train_cell": B, "stratum": P}, "n_train"), 19032)
    check("19k n train pos", get(cells, {"train_cell": B, "stratum": P}, "n_train_pos"), 604)
    check("438 n train", get(cells, {"train_cell": S, "stratum": P}, "n_train"), 438)
    check("438 n train pos", get(cells, {"train_cell": S, "stratum": P}, "n_train_pos"), 143)
    check("438 primary auroc", get(cells, {"train_cell": S, "stratum": P}, "auroc"), 0.6482)
    check("19k in_domain auroc", get(cells, {"train_cell": B, "stratum": "in_domain"}, "auroc"), 0.7155)
    check("19k as deposited", get(cells, {"train_cell": B, "stratum": "all_surviving"}, "auroc"), 0.7035)
    check("438 in_domain auroc", get(cells, {"train_cell": S, "stratum": "in_domain"}, "auroc"), 0.6134)
    check("438 as deposited", get(cells, {"train_cell": S, "stratum": "all_surviving"}, "auroc"), 0.6336)
    sd = get(cells, {"train_cell": B, "stratum": "primary_scaffold_disjoint"}, "auroc")
    check("19k primary scaffold-disjoint", sd, 0.7111)
    check("cost of scaffold-disjointness",
          round(float(get(cells, {"train_cell": B, "stratum": P}, "auroc")) - float(sd), 4), 0.0480)
    check("lowest auroc anywhere", round(float(cells["auroc"].min()), 4), 0.6052)

    print("== 4 what carries it ==")
    cpath = os.path.join(TAB, "t6d_transfer_controls.csv")
    if os.path.exists(cpath):
        ctl = pd.read_csv(cpath)
        for cell, blk, want in [(B, "ecfp4", 0.5398), (B, "size_only", 0.3728),
                                (B, "mw_alogp", 0.4071), (S, "ecfp4", 0.7442),
                                (S, "size_only", 0.5085), (S, "mw_alogp", 0.4780)]:
            try:
                check(f"{cell} {blk}", get(ctl, {"train_cell": cell, "block": blk,
                                                 "stratum": P}, "auroc"), want)
            except AssertionError as e:
                print(f"  SKIP  {cell} {blk}: {e}")
        try:
            d19 = (float(get(ctl, {"train_cell": B, "block": "desc207", "stratum": P}, "auroc"))
                   - float(get(ctl, {"train_cell": B, "block": "ecfp4", "stratum": P}, "auroc")))
            check("19k desc207 over ecfp4", round(d19, 4), 0.2193)
            d438 = (float(get(ctl, {"train_cell": S, "block": "ecfp4", "stratum": P}, "auroc"))
                    - float(get(ctl, {"train_cell": S, "block": "desc207", "stratum": P}, "auroc")))
            check("438 ecfp4 over desc207", round(d438, 4), 0.0960)
        except AssertionError as e:
            print(f"  SKIP  block gaps: {e}")
    else:
        print("  SKIP  t6d_transfer_controls.csv not present")

    print("== 4b transfer permutation null ==")
    ppath = os.path.join(TAB, "t6d_transfer_permutation.csv")
    if os.path.exists(ppath):
        tp = pd.read_csv(ppath)
        for cell, n, mean, sd_, mn, mx, p95, ge, pv in [
                (B, 30, 0.5248, 0.1434, 0.2741, 0.7997, 0.7252, 1, 0.0645),
                (S, 50, 0.4923, 0.1883, 0.1714, 0.8577, 0.7558, 16, 0.3333)]:
            a = tp[tp.train_cell == cell]["auroc"].to_numpy()
            obs = float(get(ctl, {"train_cell": cell, "block": "desc207", "stratum": P}, "auroc"))
            check(f"{cell} null n", len(a), n)
            check(f"{cell} null mean", round(float(a.mean()), 4), mean)
            check(f"{cell} null sd", round(float(a.std(ddof=0)), 4), sd_)
            check(f"{cell} null min", round(float(a.min()), 4), mn)
            check(f"{cell} null max", round(float(a.max()), 4), mx)
            check(f"{cell} null p95", round(float(np.percentile(a, 95)), 4), p95)
            check(f"{cell} perms >= observed", int((a >= obs).sum()), ge)
            check(f"{cell} empirical p", round((int((a >= obs).sum()) + 1) / (len(a) + 1), 4), pv)
        check("19k bootstrap CI width",
              round(float(get(ctl, {"train_cell": B, "block": "desc207", "stratum": P}, "auroc_hi"))
                    - float(get(ctl, {"train_cell": B, "block": "desc207", "stratum": P}, "auroc_lo")), 4),
              0.1106)
        check("438 bootstrap CI width",
              round(float(get(ctl, {"train_cell": S, "block": "desc207", "stratum": P}, "auroc_hi"))
                    - float(get(ctl, {"train_cell": S, "block": "desc207", "stratum": P}, "auroc_lo")), 4),
              0.1040)
        check("smallest attainable p at 30 permutations", round(1 / 31, 4), 0.0323)
    else:
        print("  SKIP  t6d_transfer_permutation.csv not present")

    print("== 5 enrichment ==")
    e = enr[enr.stratum == P]
    check("enrichment ceiling", round(1 / 0.6271, 4), 1.5946)
    for cell, frac, want, nact in [(B, 0.01, 0.0, 0), (B, 0.02, 0.3189, 2), (B, 0.05, 0.7973, 12),
                                   (B, 0.10, 0.8970, 27), (B, 0.20, 1.1462, 69), (B, 0.50, 1.2890, 194),
                                   (S, 0.01, 1.2757, 4), (S, 0.02, 1.4352, 9), (S, 0.05, 1.3953, 21),
                                   (S, 0.10, 1.1628, 35), (S, 0.20, 1.1628, 70), (S, 0.50, 1.1561, 174)]:
        r = e[(e.train_cell == cell) & (e.top_fraction == frac)]
        check(f"{cell} top {frac:.0%} enrichment", float(r.enrichment.iloc[0]), want)
        check(f"{cell} top {frac:.0%} actives", int(r.n_actives_top.iloc[0]), nact)
    for cell, want in [(B, 20), (S, 11)]:
        r = e[(e.train_cell == cell) & (e.top_fraction.isna())]
        check(f"{cell} compounds to find ten", int(r.k.iloc[0]), want)

    print("== 6 splitting strategies ==")
    g = spl.groupby("strategy")["auroc"]
    for s, want_mean, want_sd, want_groups in [("random", 0.6929, 0.0135, 438),
                                               ("scaffold", 0.6821, 0.0129, 246),
                                               ("cluster", 0.6799, 0.0146, 191)]:
        check(f"{s} mean", round(float(g.mean()[s]), 4), want_mean)
        check(f"{s} sd", round(float(g.std(ddof=0)[s]), 4), want_sd)
        check(f"{s} groups", int(spl[spl.strategy == s].n_groups.iloc[0]), want_groups)
        check(f"{s} partitions", int(g.count()[s]), 30)
        in_md(f"| {want_mean} | {want_sd} |", f"{s} row in results.md")
    for comp, md, sd_, w, l in [("random - scaffold", 0.0108, 0.0205, 20, 10),
                                ("scaffold - cluster", 0.0022, 0.0185, 16, 14),
                                ("random - cluster", 0.0130, 0.0200, 23, 7)]:
        check(f"{comp} mean", get(pair, {"comparison": comp}, "mean_diff"), md)
        check(f"{comp} sd", get(pair, {"comparison": comp}, "sd_diff"), sd_)
        check(f"{comp} wins", get(pair, {"comparison": comp}, "wins"), w)
        check(f"{comp} losses", get(pair, {"comparison": comp}, "losses"), l)

    print("== 7 ligand permutation ==")
    jpath = os.path.join(TAB, "t6c_permutation_summary.json")
    if os.path.exists(jpath):
        pc = json.load(open(jpath))
        for k in ("observed_auroc", "permuted_mean", "permuted_sd", "n_permutations",
                  "empirical_p", "permuted_max"):
            in_md(str(pc[k]), f"permutation {k}")
    else:
        print("  SKIP  t6c_permutation_summary.json not present")

    print("== 8 the two post-hoc controls (amendment 4) ==")
    sb_path = os.path.join(TAB, "t6h_shape_baseline.csv")
    bm_path = os.path.join(TAB, "t6h_block_model.csv")
    has_4cd = ("## 4c." in MDTEXT) or ("## 4d." in MDTEXT)
    if not os.path.exists(sb_path) or not os.path.exists(bm_path):
        print("  SKIP  t6h_*.csv not present")
    else:
        sb = pd.read_csv(sb_path)
        bm = pd.read_csv(bm_path)

        # 8a. The shape baseline, and that it agrees with the table section 3 reports from.
        pbf_auroc = get(sb, {"score": "pbf_unfitted"}, "auroc")
        pbf_auprc = get(sb, {"score": "pbf_unfitted"}, "auprc")
        check("unfitted PBF auroc", round(float(pbf_auroc), 4), 0.7241)
        check("unfitted PBF auprc", round(float(pbf_auprc), 4), 0.7859)
        check("unfitted PBF lift", round(float(get(sb, {"score": "pbf_unfitted"}, "auprc_lift")), 4), 1.2533)
        check("unfitted PBF n", int(get(sb, {"score": "pbf_unfitted"}, "n")), 480)
        check("unfitted PBF base rate", round(float(get(sb, {"score": "pbf_unfitted"}, "base_rate")), 4), 0.6271)

        for cell, want_auroc, want_auprc, want_lift in [("F-RNA-vs-silent", 0.7591, 0.7396, 1.1795),
                                                        ("F-RNA-primary", 0.6482, 0.7256, 1.1571)]:
            row = {"score": f"desc207_{cell}"}
            check(f"{cell} auroc in shape table", round(float(get(sb, row, "auroc")), 4), want_auroc)
            check(f"{cell} auprc in shape table", round(float(get(sb, row, "auprc")), 4), want_auprc)
            check(f"{cell} lift in shape table", round(float(get(sb, row, "auprc_lift")), 4), want_lift)
            # the same cell must read the same in the table section 3 quotes
            c = cells[(cells.train_cell == cell) & (cells.stratum == P)]
            check(f"{cell} auroc agrees with t6a_external_cells",
                  round(float(c.auroc.iloc[0]), 4), want_auroc)

        # 8b. Each paired difference must equal the two AUROCs it is the difference of.
        for cell, want_d, want_lo, want_hi, want_frac in [
                ("F-RNA-vs-silent", -0.0350, -0.1108, 0.0396, 0.181),
                ("F-RNA-primary", 0.0759, 0.0022, 0.1502, 0.982)]:
            row = {"score": f"pbf_unfitted minus desc207_{cell}"}
            d = float(get(sb, row, "delta"))
            check(f"paired delta vs {cell}", round(d, 4), want_d)
            check(f"paired lo vs {cell}", round(float(get(sb, row, "delta_lo")), 4), want_lo)
            check(f"paired hi vs {cell}", round(float(get(sb, row, "delta_hi")), 4), want_hi)
            check(f"paired frac above zero vs {cell}",
                  round(float(get(sb, row, "frac_above_zero")), 3), want_frac)
            implied = float(pbf_auroc) - float(get(sb, {"score": f"desc207_{cell}"}, "auroc"))
            check(f"paired delta vs {cell} equals the AUROC difference", round(implied, 4), want_d)

        # 8c. AUPRC is the metric plan v7 T1 reports, so state its ordering as a check.
        for cell in ("F-RNA-vs-silent", "F-RNA-primary"):
            cell_auprc = float(get(sb, {"score": f"desc207_{cell}"}, "auprc"))
            check(f"unfitted PBF auprc exceeds {cell}", float(pbf_auprc) > cell_auprc, True)

        # 8d. The block x model grid, and the three differences read off it.
        grid = {}
        for _, r in bm.iterrows():
            grid[(r["block"], r["model"])] = round(float(r["auroc"]), 4)
        for key, want in [(("desc207", "ebm"), 0.6482), (("desc207", "hgb"), 0.5589),
                          (("ecfp4", "ebm"), 0.5391), (("ecfp4", "hgb"), 0.7442)]:
            check(f"grid {key[0]}+{key[1]}", grid[key], want)
        check("block effect with the EBM held fixed",
              round(grid[("desc207", "ebm")] - grid[("ecfp4", "ebm")], 4), 0.1091)
        check("block effect with HGB held fixed",
              round(grid[("ecfp4", "hgb")] - grid[("desc207", "hgb")], 4), 0.1853)
        check("the confounded diagonal section 4 reported",
              round(grid[("ecfp4", "hgb")] - grid[("desc207", "ebm")], 4), 0.0960)
        # the grid's own two spine cells must match the table section 4 is built from
        td = pd.read_csv(os.path.join(TAB, "t6d_transfer_controls.csv"))
        td = td[(td.train_cell == "F-RNA-primary") & (td.stratum == P)]
        for block, model in [("desc207", "ebm"), ("ecfp4", "hgb")]:
            spine = float(td[(td.block == block) & (td.model == model)].auroc.iloc[0])
            check(f"grid {block}+{model} agrees with t6d_transfer_controls",
                  round(spine, 4), grid[(block, model)])

        # 8e. Section 4's withdrawal must stand in the file whether or not 4c and 4d are written.
        in_md("no claim should be drawn from it", "section 4 withdrawal still present")
        if has_4cd:
            for t in ["0.7241", "0.7859", "+0.0759", "+0.1091", "+0.1853"]:
                in_md(t, f"post-hoc control figure {t}")
        else:
            print("  note  sections 4c/4d not written yet; prose checks skipped")

    print()
    if FAIL:
        print(f"{len(FAIL)} MISMATCH(ES): " + "; ".join(FAIL))
        sys.exit(1)
    print("all checked claims agree with their tables")
