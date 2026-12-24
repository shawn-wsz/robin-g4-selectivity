#!/usr/bin/env python3
"""Plan v5 §0 — apply the pre-registered decision rules to s0_deltaZ_cells.csv.

Reads only what prereg_s0_deltaZ.md fixed. No metric or threshold is chosen here.

    python3 -I s0_summarise.py <tables_dir>
"""
import sys, os, json
import numpy as np
import pandas as pd

T = sys.argv[1]
df = pd.read_csv(os.path.join(T, "s0_deltaZ_cells.csv"))
df = df[df.representation != "ERROR"]
out = {}
lines = []


def P(s=""):
    lines.append(s)
    print(s)


# ---------- fold axis, primary: paired across partitions ----------
P("## Fold axis — primary bar (paired across random scaffold partitions)\n")
P("| task | rep | variant | partitions | AUROC binary | AUROC ΔZ | paired diff | sd of diff | ΔZ wins? |")
P("|---|---|---|---|---|---|---|---|---|")
fold = df[df.axis == "fold"]
for (task, rep, variant), g in fold.groupby(["task", "representation", "variant"]):
    d = (g.auroc_deltaz - g.auroc_binary).to_numpy()
    if len(d) < 3:
        continue
    sd = float(np.std(d, ddof=1))
    win = d.mean() > sd
    out[f"fold|{task}|{rep}|{variant}"] = dict(
        n_partitions=len(d), auroc_binary=round(float(g.auroc_binary.mean()), 4),
        auroc_deltaz=round(float(g.auroc_deltaz.mean()), 4),
        paired_diff=round(float(d.mean()), 4), paired_sd=round(sd, 4), deltaz_wins=bool(win))
    P(f"| {task} | {rep} | {variant} | {len(d)} | {g.auroc_binary.mean():.4f} | "
      f"{g.auroc_deltaz.mean():.4f} | {d.mean():+.4f} | {sd:.4f} | "
      f"**{'YES' if win else 'no'}** |")

# ---------- fold axis, secondary: the pre-registered seed bar ----------
P("\n## Fold axis — secondary bar (§3 as pre-registered: seed spread)\n")
P("| task | rep | AUROC binary (seed range) | AUROC ΔZ (seed range) | diff | binary seed spread | ΔZ wins? |")
P("|---|---|---|---|---|---|---|")
for _, r in df[df.axis == "fold_seed"].iterrows():
    diff = r.auroc_deltaz - r.auroc_binary
    win = diff > r.binary_seed_spread
    out[f"fold_seed|{r.task}|{r.representation}"] = dict(
        auroc_binary=r.auroc_binary, auroc_deltaz=r.auroc_deltaz,
        diff=round(float(diff), 4), bar=r.binary_seed_spread, deltaz_wins=bool(win))
    P(f"| {r.task} | {r.representation} | {r.auroc_binary:.4f} "
      f"({r.auroc_binary_min:.4f}–{r.auroc_binary_max:.4f}) | {r.auroc_deltaz:.4f} "
      f"({r.auroc_deltaz_min:.4f}–{r.auroc_deltaz_max:.4f}) | {diff:+.4f} | "
      f"{r.binary_seed_spread:.4f} | **{'YES' if win else 'no'}** |")

# ---------- within-fold axis ----------
pair = df[df.axis == "pair"].copy()
if len(pair):
    P("\n## Within-fold axis — per pair, averaged over partitions\n")
    per = (pair.groupby(["task", "stratum", "representation", "variant"])
              .agg(n_part=("partition", "count"), n_xor=("n_xor", "first"),
                   n_wide=("n_wide", "first"),
                   auroc_binary=("auroc_binary", "mean"),
                   auroc_deltaz=("auroc_deltaz", "mean")).reset_index())
    per["diff"] = per.auroc_deltaz - per.auroc_binary
    per.to_csv(os.path.join(T, "s0_pair_summary.csv"), index=False)
    P("| stratum | rep | variant | pairs | median AUROC binary | median AUROC ΔZ | "
      "median diff | median |diff| spread | ΔZ wins? |")
    P("|---|---|---|---|---|---|---|---|---|")
    for (strat, rep, variant), g in per.groupby(["stratum", "representation", "variant"]):
        # pre-registered bar: median across pairs of the binary arm's own spread
        sub = pair[(pair.stratum == strat) & (pair.representation == rep) &
                   (pair.variant == variant)]
        spreads = sub.groupby("task").auroc_binary.agg(lambda x: np.ptp(x))
        bar = float(spreads.median())
        md = float(g["diff"].median())
        win = md > bar
        key = f"pair|{strat}|{rep}|{variant}"
        out[key] = dict(pairs=int(len(g)),
                        median_auroc_binary=round(float(g.auroc_binary.median()), 4),
                        median_auroc_deltaz=round(float(g.auroc_deltaz.median()), 4),
                        median_diff=round(md, 4), bar=round(bar, 4),
                        pairs_deltaz_ahead=int((g["diff"] > 0).sum()), deltaz_wins=bool(win))
        P(f"| {strat} | {rep} | {variant} | {len(g)} | {g.auroc_binary.median():.4f} | "
          f"{g.auroc_deltaz.median():.4f} | {md:+.4f} | {bar:.4f} | "
          f"**{'YES' if win else 'no'}** |")

    P("\n### Primary stratum (Amendment 1: RNA–RNA), desc, filtered max — every pair\n")
    pr = per[(per.stratum == "RNA-RNA") & (per.representation == "desc") &
             (per.variant == "filtered_max")].sort_values("diff", ascending=False)
    P("| pair | n XOR | n wide | AUROC binary | AUROC ΔZ | diff |")
    P("|---|---|---|---|---|---|")
    for _, r in pr.iterrows():
        P(f"| {r.task} | {int(r.n_xor)} | {int(r.n_wide)} | {r.auroc_binary:.4f} | "
          f"{r.auroc_deltaz:.4f} | {r['diff']:+.4f} |")

    P("\n### Amendment 2 — the named genes\n")
    P("| pair | stratum | n XOR | n wide | AUROC binary | AUROC ΔZ | diff |")
    P("|---|---|---|---|---|---|---|")
    named = per[(per.representation == "desc") & (per.variant == "filtered_max") &
                (per.task.str.contains("KRAS") | per.task.str.contains("MYC"))]
    for _, r in named.sort_values("diff", ascending=False).iterrows():
        P(f"| {r.task} | {r.stratum} | {int(r.n_xor)} | {int(r.n_wide)} | "
          f"{r.auroc_binary:.4f} | {r.auroc_deltaz:.4f} | {r['diff']:+.4f} |")

with open(os.path.join(T, "s0_deltaZ_summary.json"), "w") as f:
    json.dump(out, f, indent=2)
with open(os.path.join(T, "s0_deltaZ_summary.md"), "w") as f:
    f.write("\n".join(lines) + "\n")
print("\nwrote s0_deltaZ_summary.{json,md} and s0_pair_summary.csv")
