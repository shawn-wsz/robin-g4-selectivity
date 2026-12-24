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

---

# Amendment 1 — cavity modes, 2026-12-23

**Written after the cavity probe and before any new docking cell ran.** The probe is a property of
the receptors, not a result of the benchmark, so running it first does not pre-empt anything; the
site-placement rule below has to be fixed in writing because the probe's answer decides it.

**The probe reproduces Phase 3 exactly** on all seven committed receptors — 2M18 0, 3IBK 0, 7X8M 0,
6T2G 1 at 275.625 Å³, 2O3M 4 at 585.25 Å³, 4WO2 8 at 1694.88 Å³, 1CSL 1 at 1031.25 Å³. That is the
stop condition met for the whole rDock toolchain on this machine, down to the cavity volumes.

On the four new decoys:

| decoy | heavy atoms | blind cavities | volume Å³ | cavity mode used |
|---|---|---|---|---|
| 1CSL | 595 | 1 | 1031.25 | blind (as committed) |
| 2GDI | 1673 | 7 | 2990.88 | blind |
| 2QWY | 1119 | **0** | 0.0 | **reference, deposited SAM** |
| 3Q50 | 702 | **0** | 0.0 | **reference, deposited preQ1 (PRF)** |
| 4PLX | 1568 | **0** | 0.0 | **reference, deposited A23** |

**§3's confound is weaker than §3 assumed, and the benchmark is better for it.** §3 predicted that
the riboswitches would all return large pockets while the quadruplexes returned none, making a
decoy win hard to separate from a pocket-geometry effect. Three of the four do not: 2QWY, 3Q50 and
4PLX return no blind cavity, exactly like the quadruplexes 3IBK and 7X8M. So the decoy set now
spans both conditions — two cavity-bearing (1CSL, 2GDI) and three cavity-free — and so does the
real-receptor set — three cavity-bearing (6T2G, 2O3M, 4WO2) and two cavity-free (3IBK, 7X8M).
Enclosure is therefore **crossed with** receptor class rather than confounded with it, and the
pre-specified per-decoy breakdown in §3.3 reads it off directly. This is recorded as a change in
the strength of a declared confound, not as a new hypothesis.

**The site-placement rule, fixed now and applied to both strata alike:** where blind detection
returns no cavity, the cavity is placed on the entry's **deposited cognate ligand**. That is the
same rule Phase 3 applied to KRAS 7X8M, whose cavity was placed on deposited berberine, so real and
decoy receptors are treated identically. Where an entry carries more than one candidate the one
chosen is named in the table above and in the job list, before the run.

**One limitation this creates, stated now.** 4PLX is a triple helix and its A23 is not a
small-molecule binding site in the sense berberine is for KRAS; it is a discrete deposited
heteroatom group at a defined position. 4PLX's cell is therefore the weakest-sited of the five and
is flagged as such wherever it appears. It remains the within-decoy control of §3.2 because it is
the only non-quadruplex, non-pocket receptor in the set.

**Cavity mode travels with every number**, so a blind cell is never silently compared with a
site-placed one, per Phase 3's own convention.

---

# Amendment 2 — 2GDI's cavity mode and a shard timeout, 2026-12-23

**Written after a technical failure and before any benchmark AUROC was read.** Nothing here was
decided from a score; the two scores quoted below are reproductions of committed Phase 3 numbers,
used as the toolchain check.

## The failure

Blind docking into 2GDI hangs. CKIT ligand **L00068** (28 heavy atoms, 8 rotatable bonds,
MW 399.5 — an unremarkable molecule, and one that docked without incident into 2O3M in Phase 3)
ran for **35 minutes against roughly 30 seconds for its shard-mates** and never finished. The
committed driver waits on its children, so one hang stalls the whole queue. 2GDI's blind cavity is
the outlier of the set at **7 cavities and 2,990.88 Å³**, roughly three times 1CSL's single
1,031.25 Å³, and that is the search space the hang occurred in.

## Two changes

**1. 2GDI moves from blind to reference mode, on its deposited TPP**, which is the rule already
applied to 2QWY, 3Q50 and 4PLX, and to KRAS 7X8M in Phase 3. Its cavity becomes **1 cavity at
1,279.75 Å³** and the CKIT cell completes in 1.2 minutes. The decoy set therefore has **one blind
cell (1CSL) and four site-placed**, and the reason is recorded here as mechanical, not chosen.

**2. Every rxcmd invocation is wrapped in a hard 25-minute timeout.** A shard killed by timeout
writes no `.done` and the next pass retries it; a shard that hangs on every pass loses its ligands,
and those ligands are **reported as unscored rather than silently dropped**. Phase 3's driver had
no such guard, which is why this stalled rather than failed.

## Toolchain check, which the move made possible

Recomputing AUROC on the committed cells with this analysis path reproduces Phase 3 exactly:
**CKIT into 1CSL 0.5342** and **CKIT into 2O3M 0.4501**, both matching `phase3_rdock_decoy.csv` to
four decimals. Together with the cavity probe reproducing all seven committed volumes, the rDock
arm is verified end to end on this machine.

## The cost, stated rather than buried

**Cavity mode changes the search effort by more than an order of magnitude.** A site-placed cavity
is a single small sphere and costs ~1 minute a cell; a blind multi-cavity search costs tens of
minutes. So the benchmark now compares cells that did not receive equal search, and the real
stratum is itself mixed — 2O3M, 4WO2 and 6T2G blind, 3IBK and 7X8M site-placed.

Three consequences, fixed now:

1. **Cavity mode is a column on every row of the result table**, per Phase 3's convention and §4.
2. The win rate is reported **additionally split by mode-matched comparisons** — blind-vs-blind and
   site-placed-vs-site-placed — so a result driven by unequal search is visible. With one blind
   decoy and two site-placed real receptors the mode-matched subsets are small, and their counts
   are reported with them.
3. **If the mode-matched and pooled win rates disagree, the mode-matched reading is the one
   reported**, and the pooled figure is shown beside it as the less controlled number.

This weakens the benchmark relative to §2's design and it is better than reporting a win rate whose
cells were searched unequally without saying so.

---

# Amendment 3 — widening to eight targets, 2026-12-23

**Written before any extension cell was run, and before any benchmark win rate had been
computed.** Only the three pre-registered targets' cells existed at this point and none had been
analysed.

§2 narrowed plan v5 §2's *"N decoy receptors against all 15 real targets"* to three targets for
time. Amendment 2's move to site-placed cavities made cells cost about a minute rather than the
budgeted 4.9 core-hours, so the width is affordable and is restored in part.

**Five more ROBIN quadruplex targets join, one deposited receptor each, all graded E2 by the
Phase 4x audit:**

| target | receptor | blind cavities | volume Å³ | mode |
|---|---|---|---|---|
| NRAS | 7SXP | 2 | 347.5 | blind |
| VEGF | 2M27 | 2 | 547.875 | blind |
| BCL2 | 6ZX6 | 5 | 1135.5 | blind |
| MYC_Pu22 | 6YY4 | 3 | 435.5 | blind |
| MYB | 1MYQ | **0** | 0.0 | **tetrad-face**, the declared site placement Phase 3 used for TERRA 3IBK |

Modes follow §4's existing rule — blind where detection returns a cavity — applied to receptors
the probe had not seen, and the probe was run before the job list was built. 1MYQ carries no
deposited ligand, so its fallback is the terminal tetrad face from the committed finder rather
than a reference ligand.

**Two caveats carried from the Phase 3 receptor table, which travel with every number these two
produce:** 6YY4 is a close variant by sequence and **is not a MYC construct**, and 1MYQ is a
(GGA)₄ repeat quadruplex and **is not a MYB construct**. They are receptors of the right fold
class for the right gene's neighbourhood, not of the screened sequence, and the benchmark asks
whether scoring separates quadruplex receptors from non-quadruplex ones, which is a question they
can still answer. They are reported as a declared sub-stratum and excluded from any win rate
quoted as construct-exact.

**New totals.** 8 targets, 10 real receptors (the 5 pre-registered plus these 5), 5 decoys, so up
to **50 comparisons** against the 25 in §2. Ligand sets are each target's own Phase 3 set — every
ROBIN hit plus 150 non-hits at seed 0 — and the hit counts reproduce Phase 2's table exactly
(NRAS 92, VEGF 97, BCL2 79, MYC_Pu22 59, MYB 70).

**The primary analysis is still §2's 25 comparisons on the three pre-registered targets.** The
extension is reported as a declared secondary with its own win rate and interval, and if the two
disagree the pre-registered three-target figure is the one that carries the claim. Widening after
seeing that cells were cheap is a scope change, not a result-driven one, and it is recorded here
so that it cannot be mistaken for the latter.
