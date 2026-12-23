#!/usr/bin/env python3
"""Phase 5b, experiment 5b-2 — audit the published mutant control before anything is scored.

Pre-registered in prereg_addendum_2026-12-21.md section 3, committed before this ran.

prereg.md section 4 E2 reads: the wild-type / G4-disrupted 41-mer pair "is expected to separate
if the contact terms carry structure and not composition". That inference holds only if the two
sequences are matched on composition. This checks whether they are, and puts them in one table
with ROBIN's 15 G4 constructs at the same bar.

The sequence metrics are Phase 4x audit A1's, function for function
(phase4x_binding_site_verification/scripts/phase4x_construct_audit.py), so the external pair is
graded by the same rule as ROBIN's constructs. Duplicated rather than imported: this repository
has no shared module by design. The run checks its own copies against A1's committed table.

    python3 -I phase5b_control_audit.py <robin_repo_dir> <out_dir> [<phase4x_table.csv>]
"""
import sys, os, re, json
import pandas as pd

REPO, OUT = sys.argv[1], sys.argv[2]
A1_TABLE = sys.argv[3] if len(sys.argv) > 3 else None
os.makedirs(OUT, exist_ok=True)
SMM = os.path.join(REPO, "SMM_full_results")

G4HUNTER_THRESHOLD = 1.2   # Bedrat 2016
MAX_LOOP = 7
WINDOW = 25                # G4Hunter window, this experiment's own addition

# --- Phase 4x A1 functions, copied verbatim -------------------------------------------------


def clean(seq):
    s = seq.replace("(m6A)", "A").replace(" and ", "")
    return re.sub(r"[^ACGUTacgut]", "", s).upper()


def g4hunter(seq):
    s = seq.replace("U", "T")
    sc = []
    for m in re.finditer(r"G+|C+|[^GC]+", s):
        t, n = m.group(), len(m.group())
        sc += [min(n, 4)] * n if t[0] == "G" else ([-min(n, 4)] * n if t[0] == "C" else [0] * n)
    return sum(sc) / len(sc)


def tracts(seq, minlen):
    s = seq.replace("U", "T")
    return [(m.start(), len(m.group())) for m in re.finditer(r"G{%d,}" % minlen, s)]


def intramolecular(seq, minlen, max_loop=MAX_LOOP):
    ts = tracts(seq, minlen)
    for i in range(len(ts) - 3):
        w = ts[i:i + 4]
        loops = [w[j + 1][0] - (w[j][0] + w[j][1]) for j in range(3)]
        if all(1 <= L <= max_loop for L in loops):
            return True, min(t[1] for t in w), loops
    return False, None, None


# --- this experiment's additions -------------------------------------------------------------


def g4hunter_window_max(seq, w=WINDOW):
    """Highest G4Hunter score over any w-nt window; the whole sequence if it is shorter."""
    if len(seq) <= w:
        return g4hunter(seq)
    return max(g4hunter(seq[i:i + w]) for i in range(len(seq) - w + 1))


def run_histogram(seq, base="G"):
    s = seq.replace("U", "T")
    runs = [len(m.group()) for m in re.finditer(base + "{1,}", s)]
    return "|".join(str(n) for n in sorted(runs, reverse=True)), len(runs)


def row(name, group, seq, note=""):
    s = clean(seq)
    ok3, _, loops3 = intramolecular(s, 3)
    ok2, _, loops2 = intramolecular(s, 2)
    gh, gr, gn = g4hunter(s), *run_histogram(s, "G")
    cr, cn = run_histogram(s, "C")
    return dict(
        name=name, group=group, sequence=s, length=len(s),
        n_G=s.count("G"), n_C=s.count("C"),
        pct_G=round(100 * s.count("G") / len(s), 2),
        pct_GC=round(100 * (s.count("G") + s.count("C")) / len(s), 2),
        max_G_run=max((len(m.group()) for m in re.finditer("G+", s)), default=0),
        G_runs=gr, n_G_runs=gn, C_runs=cr, n_C_runs=cn,
        n_tracts_G3=len(tracts(s, 3)), n_tracts_G2=len(tracts(s, 2)),
        intramolecular_4x_G3=int(ok3), intramolecular_4x_G2=int(ok2),
        loops_G3="|".join(map(str, loops3)) if loops3 else "",
        loops_G2="|".join(map(str, loops2)) if loops2 else "",
        g4hunter=round(gh, 3), g4hunter_over_threshold=int(gh >= G4HUNTER_THRESHOLD),
        g4hunter_win25_max=round(g4hunter_window_max(s), 3), note=note)


# --- the external pair, verbatim from prereg.md section 1 -------------------------------------
# Typed from the pre-registration, not from memory. Source: Cortolezzis et al., NAR 2025
# 53(17), doi:10.1093/nar/gkaf886 [INHERITED]. The individual motif sequences utr-1, utr-z and
# utr-c are NOT in the pre-registration and are deliberately absent here.
EXTERNAL = [
    ("KRAS_5UTR_41mer_WT", "external",
     "GCAGCGGCGGCGGCAGUGGCGGCGGCGAAGGUGGCGGCGGC", "wild type, prereg.md section 1"),
    ("KRAS_5UTR_41mer_G4mut", "external",
     "GCAGCGCCAGCCGCAGUCGCGUCCGCGAACGUAGCCGCCGC", "G4-disrupted control, prereg.md section 1"),
]

rows = [row(*e) for e in EXTERNAL]

# --- ROBIN's own constructs, from the raw sequence table --------------------------------------
seq = pd.read_csv(os.path.join(SMM, "SMM_Sequence_Table_hit_rates.csv"))
for _, r in seq.iterrows():
    grp = ("ROBIN_G4" if r["Structure Type"] == "G-quadruplex" else "ROBIN_non_G4")
    rows.append(row(r["Nucleic Acid Target"], grp, r["Sequence (5' to 3')"],
                    f'{r["Biomolecule Type"]}, {r["Structure Type"]}'))

df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, "phase5b_control_audit.csv"), index=False)

# --- guard: the copied functions must reproduce Phase 4x's committed column -------------------
check = dict(checked=False)
if A1_TABLE and os.path.exists(A1_TABLE):
    a1 = pd.read_csv(A1_TABLE)
    key = "target" if "target" in a1.columns else a1.columns[0]
    m = df.merge(a1, left_on="name", right_on=key, suffixes=("", "_a1"))
    cmp_cols = [c for c in ("g4hunter", "n_tracts_G3", "n_tracts_G2") if c + "_a1" in m.columns]
    diffs = {c: int((m[c].round(3) != m[c + "_a1"].round(3)).sum()) for c in cmp_cols}
    check = dict(checked=True, rows_matched=int(len(m)), columns=cmp_cols, mismatches=diffs)
    assert all(v == 0 for v in diffs.values()), (diffs, "copied A1 functions disagree with A1")

wt = df[df["name"] == "KRAS_5UTR_41mer_WT"].iloc[0]
mu = df[df["name"] == "KRAS_5UTR_41mer_G4mut"].iloc[0]
g4 = df[df["group"] == "ROBIN_G4"]

summary = dict(
    experiment="5b-2 mutant control audit",
    a1_self_check=check,
    pair=dict(
        length_equal=bool(wt["length"] == mu["length"]), length=int(wt["length"]),
        n_G=dict(wt=int(wt["n_G"]), mutant=int(mu["n_G"]),
                 ratio=round(mu["n_G"] / wt["n_G"], 3),
                 pct_change=round(100 * (mu["n_G"] - wt["n_G"]) / wt["n_G"], 1)),
        n_C=dict(wt=int(wt["n_C"]), mutant=int(mu["n_C"])),
        pct_GC=dict(wt=float(wt["pct_GC"]), mutant=float(mu["pct_GC"]),
                    abs_change=round(abs(mu["pct_GC"] - wt["pct_GC"]), 2)),
        g4hunter=dict(wt=float(wt["g4hunter"]), mutant=float(mu["g4hunter"])),
        g4hunter_win25_max=dict(wt=float(wt["g4hunter_win25_max"]),
                                mutant=float(mu["g4hunter_win25_max"])),
        max_G_run=dict(wt=int(wt["max_G_run"]), mutant=int(mu["max_G_run"])),
        n_tracts_G2=dict(wt=int(wt["n_tracts_G2"]), mutant=int(mu["n_tracts_G2"])),
        n_tracts_G3=dict(wt=int(wt["n_tracts_G3"]), mutant=int(mu["n_tracts_G3"])),
        intramolecular_4x_G3=dict(wt=int(wt["intramolecular_4x_G3"]),
                                  mutant=int(mu["intramolecular_4x_G3"])),
        intramolecular_4x_G2=dict(wt=int(wt["intramolecular_4x_G2"]),
                                  mutant=int(mu["intramolecular_4x_G2"]))),
    # The pre-registered decision rule, section 3 of the addendum: matched = G count within 10%.
    composition_matched=bool(abs(mu["n_G"] - wt["n_G"]) / wt["n_G"] <= 0.10),
    wt_vs_robin_g4=dict(
        g4hunter_rank_of_wt=int((g4["g4hunter"] > wt["g4hunter"]).sum()) + 1,
        n_robin_g4=int(len(g4)),
        robin_g4_g4hunter_min=float(g4["g4hunter"].min()),
        robin_g4_g4hunter_max=float(g4["g4hunter"].max()),
        robin_g4_clearing_A1_G3=int(g4["intramolecular_4x_G3"].sum()),
        robin_g4_clearing_A1_G2=int(g4["intramolecular_4x_G2"].sum())))
with open(os.path.join(OUT, "phase5b_control_audit_summary.json"), "w") as f:
    json.dump(summary, f, indent=2)

cols = ["name", "group", "length", "n_G", "n_C", "pct_GC", "max_G_run", "n_tracts_G3",
        "n_tracts_G2", "intramolecular_4x_G3", "intramolecular_4x_G2", "g4hunter",
        "g4hunter_win25_max"]
print(df[df["group"].isin(["external", "ROBIN_G4"])][cols].to_string(index=False))
print(json.dumps(summary, indent=2))
