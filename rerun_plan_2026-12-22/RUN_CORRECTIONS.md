# Corrections for the overnight run — written 2026-12-22, before the run reported anything

Read this with [`plan_v5.md`](plan_v5.md). Two claims that circulated in planning are wrong or
weaker than stated, and both bear on items plan v5 ranks highly. Found by reading the committed
tables rather than the prose summarising them.

## 1. The decoy result is three sign flips inside noise, not three defeats

The sentence "a non-quadruplex decoy receptor beat the real one on three of five rDock pairs" is a
true count of which number is larger and a misleading account of what was measured.
`phase3_structures_docking/tables/phase3_rdock_decoy.csv` carries its own adequacy column, and
**`gap_exceeds_both_ci_widths` reads `no` on all five rows** [VERIFIED]. The gaps run 0.0175 to
0.0948 against bootstrap confidence intervals near 0.15, on 218 to 248 shared compounds per cell.
KRAS on 6T2G is the largest gap at 0.0948 and still does not clear its own interval.

This does not weaken the case for plan v5 §2's decoy benchmark. It sharpens the endpoint and makes
the benchmark the only way to settle the question, because **no single pair will ever resolve a gap
of that size, whereas a win rate across many pairs will.** So the reported quantity is the win rate
over receptors and pairs with its own interval, not any individual gap, and the write-up does not
describe the existing five rows as five defeats.

Credit: read off the table by the execution thread, 2026-12-22, and confirmed here.

## 2. G4LDB has no non-quadruplex negative class, which is a harder problem than the endpoint

The README's correction block says the live risk in §4 is that G4LDB's endpoint is stabilisation by
FRET or melting rather than the SMM binding readout. That is true and it is not the binding
constraint. **Every target in G4LDB is a quadruplex, so it supplies no non-quadruplex negative
class and therefore cannot test the fold label as this project defines it** — "binds a quadruplex
rather than another structured RNA" needs the second half, and G4LDB has only the first.

What G4LDB can test is enrichment of known binders among ranked compounds, which is a weaker and
different claim, and §4's pre-registration says which of the two it is claiming before the arm is
committed to. The cross-assay point stands as a second limitation beneath this one.

Credit: the execution thread, 2026-12-22. This supersedes the §4 line in the README's correction
block.

## 3. Branch note

The plan branch began from PR 10's branch, so `phase3_structures_docking/` was a stub holding only
a README and the rDock tables the decoy benchmark builds on were absent. PR 8's branch
(`claude/project-thread-gz7jk5`, Phase 3) and PR 9's (`claude/project-thread-c96t2k`, Phase 5b) are
now merged in, so all of Phases 3, 4, 4b, 4x and 5b are present and the benchmark has its inputs.
Phases 3, 4 and 5b remain unmerged to `main`; this branch carries them together only so the run has
what it needs.
