# Pre-registration — plan v5 §2, the decoy-receptor benchmark

**Written 2026-12-23, before any new docking cell was run.** The five rDock cells already
committed in `phase3_structures_docking/rdock/` are inputs to this item, not results of it; nothing
below was chosen after seeing a new score.

Governing documents: [`plan_v5.md`](../rerun_plan_2026-12-22/plan_v5.md) §2 and §6,
[`RUN_CORRECTIONS.md`](../rerun_plan_2026-12-22/RUN_CORRECTIONS.md) §1, and Phase 3's
[`prereg.md`](../phase3_structures_docking/prereg.md) Addendum C, whose docking protocol this
item reuses unchanged.

---

## 1. The claim this benchmark can support, and the one it cannot

**Can:** *structure-based scoring functions do not distinguish G-quadruplex receptors from
non-quadruplex decoys on this task, at a measured rate.*

**Cannot:** anything about an individual receptor pair. Per RUN_CORRECTIONS §1,
`gap_exceeds_both_ci_widths` reads `no` on all five committed rows, with gaps 0.0175 to 0.0948
against bootstrap intervals near 0.15. Those are sign flips inside noise. **The reported quantity
is the win rate across comparisons with its own interval. No individual gap is reported as a
result, and the five existing rows are not described as three defeats.**

This is the one item in the docking arm where more sampling strengthens a negative result rather
than sampling a broken function more finely, which is why it gets the compute.

## 2. Receptors

**Experimental stratum — run first and unconditionally.** The three targets with solved structures
of their own construct or a close variant, graded E2 or better by the Phase 4x audit:

| target | real receptors | cavity mode, from Phase 3 |
|---|---|---|
| CKIT | 2O3M, 4WO2 | blind |
| KRAS | 6T2G, 7X8M | blind; 7X8M site-placed on the deposited berberine |
| TERRA | 3IBK | site-placed, terminal tetrad face |

**Decoys — five, all non-quadruplex, all RNA-only, all structures of ROBIN's own non-G4 RNA
targets.** That last property is the point: these compounds were screened against these very
targets, so the decoy class is not an arbitrary foreign receptor but *another structured RNA from
the same screen* — which is exactly the negative class the project's fold label names.

| decoy | ROBIN target | method, resolution | why |
|---|---|---|---|
| 1CSL | RRE2B | X-ray 1.6 Å | Phase 3's existing decoy; carried for continuity |
| 2GDI | TPP | X-ray 2.05 Å | TPP riboswitch, a real small-molecule pocket |
| 2QWY | SAM_ll | X-ray 2.8 Å | SAM-II riboswitch |
| 3Q50 | PreQ1 | X-ray 2.75 Å | PreQ1 class I riboswitch |
| 4PLX | MALAT1 / ENE_A9 | X-ray 3.1 Å | ENE triple helix, a non-pocket RNA fold |

All five verified RNA-only against the RCSB entry API (`polymer_entity_count_protein == 0`) on
2026-12-23. **N goes from 1 to 5**, giving 5 real receptors × 5 decoys = **25 comparisons**, from
15 cells of which 3 are already docked.

## 3. The confound, declared before the first cell

Blind cavity detection on the committed probe returns **0 cavities for 3IBK and 7X8M** and
**1,031 Å³ for 1CSL**. Riboswitches are *defined* by having a metabolite pocket, so 2GDI, 2QWY and
3Q50 will almost certainly return large cavities too, while the quadruplexes return few or none.

**So a decoy win may measure pocket geometry rather than a failure of quadruplex recognition.**
That is not a reason to drop the decoys — it may be the finding, stated as *the score rewards
enclosure, and quadruplexes are not enclosed* — but it must not be discovered afterwards. Fixed
now:

1. **Cavity count and largest-cavity volume are reported in the same table as every AUROC**, for
   every receptor, real and decoy.
2. **4PLX is the within-decoy control.** A triple helix is non-quadruplex *and* non-pocket, so if
   decoys win because of enclosure, 4PLX should behave like the quadruplexes and the three
   riboswitches should not. This comparison is pre-specified and is reported whichever way it goes.
3. The win rate is reported **both** over all 25 comparisons **and** split by decoy, so a result
   driven by the riboswitches alone cannot hide inside the pooled figure.

## 4. Protocol — unchanged from Phase 3 Addendum C

`rxcmd dock`, RxDock 0.1.0 from bioconda, `-n 5` runs per ligand, seed 1, `SphereSiteMapper` over
the whole receptor where cavity detection returns at least one cavity, declared site placement
where it returns none. Ranking variable: `rxdock.score`, best of the runs, as fixed in Addendum C
before any rDock score existed. Ligand sets: each target's Phase 3 set — every ROBIN hit plus 150
non-hits at seed 0 — identical across every receptor that target is docked into, so the compound
set is never a variable.

Receptors are prepared by the committed `phase3_prep_receptors.py` with no change to its logic:
nucleic acid and channel cation kept, waters and additives dropped, model 1 of an NMR ensemble,
protonated at pH 7.4.

## 5. Metric and interval

Per cell: AUROC of `rxdock.score` against the ROBIN label, computed by Phase 3's own `auroc`, on
the compounds shared by the cell and its comparator, with `boot_ci` over compounds — the same
functions, so the new numbers are commensurable with the committed five.

**Primary: win rate** = the fraction of the 25 comparisons in which the decoy's AUROC exceeds the
real receptor's, with a **Wilson interval** over comparisons. Pre-registered reading:

- **Win rate interval excludes 0.5** → the scoring function discriminates receptors, in whichever
  direction the point estimate falls.
- **Win rate interval contains 0.5** → *structure-based scoring cannot tell a G-quadruplex receptor
  from another structured RNA on this task.* On 25 comparisons a Wilson interval is about ±0.19, so
  this is the likely outcome and it is the stated result, not a failure to detect one.

Secondary, reported beside it: the median gap and its spread; the win rate per decoy; the win rate
per target; and the per-cell table with cavity volumes.

## 6. Checkpointing

One CSV per cell, written on completion, resumed on restart. A night that ends early extends the
win rate next time rather than restarting it; the win rate is reported over whatever comparisons
exist, with the count stated.

## 7. What is not in this item

No predicted or generated receptor enters this benchmark. Those are item F, they form a **separate
stratum**, and on a predicted receptor a decoy win is **ambiguous** — it can mean the scoring
function cannot tell receptors apart, or that the model is simply wrong. The experimental stratum
carries the claim; anything built rather than deposited is supporting evidence at most and says so
in every caption.
