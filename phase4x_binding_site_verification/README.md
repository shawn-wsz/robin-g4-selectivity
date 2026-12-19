# Phase 4x — Binding-site verification — GATE

**Status: partly run (audits A1, A3, A5 complete).** Blocks Phases 3, 4, 4b and 4c.

**Question.** For each target, what evidence is there that a ROBIN hit binds the quadruplex
rather than another part of the same oligonucleotide — and does that quadruplex form at all?

**Why it exists.** Docking cannot answer this. Give a docking program a quadruplex and it
returns a quadruplex pose for almost any ligand, including one that in the assay bound a flank.
Phase 4x fixes what the labels can carry *before* any pose is scored, so that Phase 4 is a
mechanism test rather than a circular one. See [`prereg.md`](prereg.md) §0 for the full
statement of what this phase can and cannot establish.

**Gate.** A target enters the mechanism arm only at evidence grade E2 or better
([`prereg.md`](prereg.md) §2). Fewer than six targets at E2 means Phase 4 is reported as a case
study, not as a general claim.

```bash
python3 -I phase4x_binding_site_verification/scripts/phase4x_construct_audit.py \
        data/ROBIN phase4x_binding_site_verification/tables
```

Results so far: [`results.md`](results.md). Seven of the fifteen declared quadruplex constructs
fall short of a **canonical three-tetrad** intramolecular quadruplex as written, and four of
those seven are in the RNA primary set. Three of the seven — MYB, Zika_NS5, Zika3PrimeUTR — do
satisfy the **two-tetrad** geometry, so "cannot fold the structure it is named for" is wrong for
those three; only RB1, MYCN, TERRA and EWSR1 fail at both thresholds. A1 is a filter, not a
folding test: the grade comes from A2.
