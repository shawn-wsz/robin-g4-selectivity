#!/usr/bin/env python3
"""Item F step 1 — expected topology of all fifteen quadruplex targets, from loop lengths.

No predictor is involved. Loop lengths determine topology across 353 PDB structures
(Granzhan & Mouawad 2026, read via PMC), and Phase 4x already computed the G-tract and loop
structure of every ROBIN construct, so the assignment is a lookup plus a published rule.

Rules applied, in this order, and NOTHING is assigned beyond them:
  R1  two loops of one nucleotide  -> parallel, whatever the third loop does
  R2  loops 1 and 3 both two nucleotides -> the middle loop decides:
        1 or 2 nt -> parallel; 3 nt -> antiparallel-chair; 4 or 5 nt -> antiparallel-basket
  otherwise                        -> UNASSIGNED, and recorded as such

A target with no intramolecular four-tract G3 solution gets no topology at all: it cannot be
built as an intramolecular quadruplex from G3 tracts, which is a stronger statement than
"topology unknown" and is reported separately.

    python3 -I f1_topology_table.py <robin_repo> <phase4x_dir> <out_dir>
"""
import sys, os, csv
import pandas as pd

REPO, P4X, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(OUT, exist_ok=True)
SMM = os.path.join(REPO, "SMM_full_results")

seq = pd.read_csv(os.path.join(SMM, "SMM_Sequence_Table_hit_rates.csv"))
aud = pd.read_csv(os.path.join(P4X, "tables", "phase4x_construct_audit.csv"))
seq_col = [c for c in seq.columns if "Sequence" in c or "sequence" in c]
SEQ = dict(zip(seq["Nucleic Acid Target"], seq[seq_col[0]])) if seq_col else {}


def assign(loops):
    """loops: list of ints, or None. Returns (topology, rule, note)."""
    if not loops or len(loops) != 3:
        return "UNASSIGNED", "-", "no three-loop intramolecular solution"
    l1, l2, l3 = loops
    if sum(1 for x in loops if x == 1) >= 2:
        return "parallel", "R1", "two or more single-nucleotide loops"
    if l1 == 2 and l3 == 2:
        if l2 in (1, 2):
            return "parallel", "R2", "flanking loops 2 nt, middle 1-2 nt"
        if l2 == 3:
            return "antiparallel-chair", "R2", "flanking loops 2 nt, middle 3 nt"
        if l2 in (4, 5):
            return "antiparallel-basket", "R2", "flanking loops 2 nt, middle 4-5 nt"
        return "UNASSIGNED", "-", f"flanking loops 2 nt but middle {l2} nt is outside the rule"
    return "UNASSIGNED", "-", f"loop pattern {l1}|{l2}|{l3} is not covered by R1 or R2"


rows = []
for _, r in aud[aud.is_g4_label == 1].iterrows():
    t = r["target"]
    loops_s = str(r["loops_if_G3"]) if pd.notna(r["loops_if_G3"]) else ""
    loops = [int(x) for x in loops_s.split("|")] if loops_s and loops_s != "nan" else None
    intramolecular = str(r["intramolecular_4x_G3"]) == "1"
    if not intramolecular:
        topo, rule, note = "NOT BUILDABLE", "-", (
            "no intramolecular four-tract G3 solution; cannot be built as an intramolecular "
            "quadruplex from G3 tracts")
    else:
        topo, rule, note = assign(loops)
    rows.append(dict(
        target=t, biomolecule=r["biomolecule_type"], length=r["length"],
        tracts_G3=r["tract_lengths_G3"] if pd.notna(r["tract_lengths_G3"]) else "",
        loops_G3=loops_s if loops_s != "nan" else "",
        tetrads_if_G3=r["tetrads_if_G3"] if pd.notna(r["tetrads_if_G3"]) else "",
        intramolecular_4x_G3=int(intramolecular),
        expected_topology=topo, rule=rule, note=note,
        sequence=SEQ.get(t, "")))

df = pd.DataFrame(rows).sort_values(["expected_topology", "target"])
df.to_csv(os.path.join(OUT, "f1_expected_topology.csv"), index=False)
print(df[["target", "biomolecule", "loops_G3", "expected_topology", "rule"]].to_string(index=False))
print()
print(df.expected_topology.value_counts().to_string())
