# Pre-registration — plan v5 item F, generated quadruplex receptors

**Written 2026-12-23, before any structure was generated and before any generated structure was
docked or scored.** The three gates below were drafted in
[`../rerun_plan_2026-12-22/structure_generation/sourcing_and_validation.md`](../rerun_plan_2026-12-22/structure_generation/sourcing_and_validation.md)
§3 on 2026-12-22 and are fixed here with thresholds, counts and failure branches. Nothing in this
file was chosen after seeing a gate score.

This item is **preparation only tonight**: the topology table, the reference set, the gate-scoring
script and the sequence handoff file. No web service was used and no model was built, because both
usable builders are web services and neither has an API. What a human must do is in
[`structure_generation/f3_sequences_to_submit.md`](structure_generation/f3_sequences_to_submit.md).

---

## 0. Two findings that change this item's value, recorded before the gates

Both were computed tonight from tables the project already held, before any gate existed.

### Finding 1 — generation would add exactly one target, not twelve

The loop-length rules of [Granzhan & Mouawad 2026](https://doi.org/10.1093/nar/gkag435) were
applied to all fifteen ROBIN quadruplex constructs using Phase 4x's committed tract and loop
table. Result, in [`structure_generation/f1_expected_topology.csv`](structure_generation/f1_expected_topology.csv):

| outcome | n | targets |
|---|---|---|
| **NOT BUILDABLE** as an intramolecular quadruplex from G3 tracts | **7** | EWSR1, MYB, MYCN, RB1, TERRA, Zika3PrimeUTR, Zika_NS5 |
| **UNASSIGNED** — loop pattern outside rules R1 and R2 | **4** | BCL2 (1\|3\|5), CKIT (1\|4\|4), KRAS (6\|4\|4), MTOR (5\|4\|2) |
| **assignable, parallel by rule R1** | **4** | AKTIP, MYC_Pu22, NRAS, VEGF |

Three of the four assignable targets — MYC_Pu22, NRAS, VEGF — **already have deposited receptors in
the decoy benchmark** (6YY4, 7SXP, 2M27). So the entire coverage gain from structure generation, on
this target set, is **one target: AKTIP**.

That reverses the item's purpose. Generation was motivated as a way to widen the benchmark to
targets with no solved structure; measured against the rules, it widens it by one. **Gate 3 —
docking invariance — is therefore the only gate whose result matters**, because the question worth
answering is no longer "can we cover more targets" but "does substituting a model for an
experimental receptor move a docking score". Gates 1 and 2 remain as necessary conditions.

### Finding 2 — the non-parallel reference set exists and is adequately powered

§3 of the drafting note required non-parallel references, because every experimental quadruplex this
project holds is parallel and a generator that emitted parallel folds unconditionally would score
perfectly on the project's own structures. 150 PDB quadruplex entries were pulled from the RCSB
search API and classified with the project's own ElTetrado 1.7.1, blind to any model:

| topology class | n |
|---|---|
| hybrid | 50 |
| parallel | 47 |
| antiparallel | 41 |
| no quadruplex found by ElTetrado | 8 |
| download failed | 4 |

**138 classified, of which 91 are non-parallel.** A topology gate scored on these has real power to
fail. List: [`structure_generation/f2_reference_topologies.csv`](structure_generation/f2_reference_topologies.csv).

One incidental corroboration, worth recording because it affected another item tonight: **ElTetrado
finds no quadruplex in 1MYQ**, independently of the blind cavity detection that returned 0 cavities
and the committed tetrad finder that reported no terminal tetrad there. Three independent checks
agree, which is why MYB was dropped from the benchmark extension as a coverage gap rather than
worked around with an invented site.

---

## 1. What generates the structures

Fixed now, on the evidence in the drafting note:

- **In:** 3D-NuS-Qplex and the web G4Composer. Both are topology-guided knowledge-based builders —
  they are *told* the topology rather than inferring it, which is the only reason the rule-based
  assignment above is useful. Both are web services; the local `quadro` needs CYANA 2.1, a
  commercial licence, and is unavailable.
- **Out, on evidence:** every deep-learning co-folding predictor — AlphaFold3, Boltz-1, Chai-1,
  RhoFold+ and the rest of the ten benchmarked by
  [Ludaic & Elofsson 2026](https://doi.org/10.1093/nar/gkag813), where small G-quadruplexes ranked
  among the worst-predicted folds across 79 monomeric RNAs and 158 complexes with near-duplicates
  removed. This exclusion is on the published benchmark, not on the archived, unpublished
  "co-folding models default to parallel G-quadruplexes" dataset, **which is not cited as evidence
  anywhere in this project** because it links no article DOI and PubMed indexes nothing.
- The local RTX 5080 is Blackwell `sm_120` and needs CUDA 12.8 builds that are not installed, so the
  co-folding arm could not have run tonight either. The scientific argument is the operative one;
  this is noted so that a later session does not mistake the exclusion for a hardware excuse.

## 2. Topology is assigned by rule, never by a model

Every build is told its topology from `f1_expected_topology.csv`, which is derived from loop lengths
alone. `UNASSIGNED` targets are **not** built with a guessed topology: a target the published rules
decline to classify is left unbuilt and recorded as a coverage gap. `NOT BUILDABLE` targets are not
built at all.

Two caveats travel with every number this item produces:

1. The rules were derived from solved structures with NMR-unconfirmed sequences deliberately
   excluded, so applying them to an unsolved sequence is an **extrapolation, not a measurement**.
2. The same paper reports non-parallel RNA quadruplexes are overwhelmingly two-tetrad (28 of 34),
   usually stabilised by a duplex or by dimerisation. That lands on this project's primary RNA
   stratum and on Phase 4x's finding that TERRA is at least bimolecular.

A third caveat is new tonight and is the sharpest of the three. **ElTetrado on 2O3M shows real loops
of 1, 1, 2 and a non-contiguous G-tract — DG10 together with DG21–22 — which a sequence scan cannot
find.** CKIT's `1|4|4` → `UNASSIGNED` is therefore a mis-assignment of tracts, not a genuine gap in
the rules: given the deposited tract assignment the same rules call it parallel by R1, which is what
the deposited structure is. **The rules are conservative rather than wrong, and a sequence-only
tract scan is the weak link.** Any later attempt to assign the four `UNASSIGNED` targets must
enumerate alternative tract assignments rather than take the greedy scan's answer.

## 3. The three gates, with thresholds fixed

Models are generated from sequence alone, blind to the deposited coordinates of the reference.

### Gate 1 — topology. Categorical, primary, scored on the reference set.

The generated model's topology, classified by the project's ElTetrado 1.7.1, must match the
deposited structure's topology. Reported as a fraction correct **and broken out by topology class**.

- **Threshold: ≥ 0.70 correct overall AND ≥ 0.50 correct on the 91 non-parallel references.**
- A pass driven only by parallel references does not count. If non-parallel accuracy is at or below
  the parallel-everything baseline — which on this set scores 47/138 = **0.341** overall and
  **0.000** on non-parallel — the gate fails whatever the overall figure is.
- The parallel-everything baseline is stated here so that the gate cannot later be declared passed
  by a generator that has learned nothing.

### Gate 2 — core geometry. Continuous.

Heavy-atom RMSD over the tetrad core, G residues of the tetrads only, loops excluded, after optimal
superposition. Loops are excluded because they are the part no method predicts well and including
them would measure the wrong failure.

- **Threshold: median core RMSD ≤ 2.5 Å across references, and ≥ 60 % of individual references
  ≤ 2.5 Å.** A median alone can hide a bimodal generator.
- Reported with the distribution, not only the median.

### Gate 3 — docking invariance. The gate the benchmark actually rests on.

Re-run an existing rDock cell against the **generated** model of a target whose **experimental**
structure was already docked, with every docking parameter identical, and require the AUROC to land
within that cell's own bootstrap confidence width of the experimental run.

- **Threshold: |AUROC(generated) − AUROC(experimental)| ≤ the experimental cell's own bootstrap CI
  width**, cell by cell, which for this project's cells is about 0.15.
- **Qualifying cells, fixed now:** MYC_Pu22/6YY4, NRAS/7SXP and VEGF/2M27 — the three assignable
  targets that already have deposited receptors. CKIT and KRAS qualified in the draft but are
  `UNASSIGNED` under the rules, so they are **not** available unless the tract re-assignment above
  is done first and recorded as a separate, dated amendment.
- **Required: at least 2 of the 3 qualifying cells within tolerance.**

## 4. Declared failure branches

| gate that fails | consequence, fixed now |
|---|---|
| Gate 1 on non-parallel references | Generated receptors do **not** enter the benchmark as real receptors. They may enter as an **additional decoy class**, which costs nothing and is informative. |
| Gate 2 only | Generated receptors enter as a separate stratum with the RMSD stated in every caption; no generated score becomes a headline number. |
| Gate 3, with 1 and 2 passing | The benchmark reports **experimental receptors only** and the generated arm becomes a stated limitation, not a silent ingredient. |
| Gate 3 passes, all three gates pass | AKTIP joins as a generated-stratum target. One target. The win rate is reported with and without it. |

Whatever passes, real and generated receptors stay separate strata on every panel and Phase 3's
standing E-grade rule continues to apply.

## 5. Why a wrong model damages this benchmark less than it looks

The benchmark's claim is that structure-based scoring cannot distinguish real quadruplex receptors
from non-quadruplex decoys. **A generated receptor that behaves like a decoy is consistent with that
claim rather than a confound.** The confound bites in one direction only — where a generated
receptor loses to a decoy because the model is wrong rather than because scoring is blind — and
Gate 3 is precisely what separates those two readings. That is why Gate 3 is required and the other
two are necessary conditions.

## 6. What is pre-registered as *not* happening

- No generated receptor enters the **primary** benchmark stratum under any gate outcome.
- No claim about **where on a quadruplex** a compound binds is made from a generated structure, per
  plan v5 §7's validity cut.
- No co-folding predictor is run, and the archived parallel-default benchmark is not cited.
- The four `UNASSIGNED` targets are not built on a guessed topology, and the seven `NOT BUILDABLE`
  targets are not built at all.

---

# Amendment 1 — the reference sample, 2026-12-23

**Written before any model existed and before any gate had been scored.** Only the deposited
reference set existed at this point.

§3 scored Gate 1 on "the reference set". Three reductions are fixed here, each with its reason,
because the raw set is not a fair scoring population.

1. **138 classified → 107 non-redundant by sequence.** The raw RCSB pull is 22 % redundant;
   156D's `GGGGTTTTGGGG` bimolecular molecule appears **nine** times. A sample drawn from the raw
   set would score one molecule nine times. Granzhan & Mouawad reduced 353 structures to 218
   non-redundant sequences for the same reason.
2. **107 → 52 buildable**: one polymer chain, no modified residues. Modified guanines force *syn*
   configurations and are the published counterexample class to the loop-length rules, so a builder
   given the unmodified string cannot be fairly scored on them.
3. **52 → 24 drawn**, 8 per topology class, seed 0, by
   [`scripts/f3_draw_gate_sample.py`](scripts/f3_draw_gate_sample.py). Sixteen are non-parallel and
   carry Gate 1. The parallel-everything baseline scores **0 of 16** there, so a generator that has
   learned nothing fails decisively at the 0.50 threshold.

Gate 1's thresholds are unchanged. Its denominators are now the 24 drawn and the 16 non-parallel,
and the two baseline figures are recomputed on the same population.

**One limitation this amendment cannot fix, and it is not small.** All 24 are **DNA**. Of the 107
non-redundant references only **two** are RNA — 1MY9 and 2M18 — and both are parallel *and*
multi-chain, so neither enters the buildable population. On this pull there is **no non-parallel RNA
quadruplex reference at all.** Gate 1 is therefore a DNA measurement and transfers to this project's
RNA stratum only by assumption. Any statement that a Gate 1 pass licenses an RNA receptor must carry
that sentence beside it. This is consistent with the published picture — non-parallel RNA
quadruplexes are reported as overwhelmingly two-tetrad, 28 of 34, usually duplex- or
dimer-stabilised — rather than an artefact of the search, but the consequence for this project is
the same either way.

**The scorer was verified before the sample was drawn**, in both directions: five deposited
structures fed as their own models give 5/5 topology matches and 0.000 Å core RMSD over 176–432 core
atoms; deliberately mismatched structures give 0/2 and 3.47 Å, failing both gates. A pass is
therefore not an artefact of the best-case alignment convention, and a failure is not an artefact of
the tetrad parser.

---

# Amendment 2 — the reference set widened to the full pull, 2026-12-23

**Written before any model existed.** The 150-entry classification of Amendment 1 was the first
slice of a 399-entry RCSB pull; the remaining 249 were classified after the sample was drawn. All
399 are now classified.

**The drawn sample is NOT redone.** It was registered at seed 0 from the 150-entry population and
redrawing it from a larger pool after the fact would make a registered object result-contingent,
even though nothing about a model has been seen. The 24 sequences in
[`structure_generation/f3_sequences_to_submit.md`](structure_generation/f3_sequences_to_submit.md)
remain Gate 1's primary population.

What does change: the **baselines and the buildable-population counts** are recomputed on the full
set, because the gate scorer reads whatever reference CSV it is given and the larger set is the
better estimate of the parallel-everything floor.

| | 150-entry slice | **full 399-entry pull** |
|---|---|---|
| classified | 138 | **271 non-redundant by sequence** (of 361 classified) |
| parallel | 47 → 39 non-redundant | **117**, of which 62 buildable |
| hybrid | 50 → 42 | **98**, of which 47 buildable |
| antiparallel | 41 → 26 | **56**, of which 26 buildable |
| buildable population | 52 | **135** |
| no quadruplex found by ElTetrado | 8 | 31 |
| download failed | 4 | 7 |

## The RNA limitation is improved, from zero to two, and is declared as a secondary

Amendment 1 recorded that **no** buildable non-parallel RNA reference existed. On the full pull there
are **22 non-redundant RNA references, 9 of them buildable: 7 parallel and 2 hybrid.** Two is not
many and it is not zero.

Because this addresses the project's own stratum directly, the nine are added as a **declared
secondary population**, scored and reported separately from the registered 24, never pooled with
them: [`structure_generation/f3_rna_supplement.csv`](structure_generation/f3_rna_supplement.csv).

- **Reported separately, with n stated on every figure.** Two non-parallel RNA references cannot pass
  or fail a 0.50 threshold meaningfully, so **no gate verdict is computed on the RNA secondary.** It
  is descriptive: it says whether the builder produced anything RNA-shaped at all.
- **One of the nine is 7SXP, NRAS's own receptor in the decoy benchmark.** Building 7SXP from
  sequence and measuring its core RMSD against the deposited coordinates is a direct Gate 2 test on a
  receptor this benchmark actually uses, which makes it the single most informative structure in
  either population. It is called out here so that it is not lost among the other eight.
- Gate 1's thresholds, Gate 2's thresholds and Gate 3 are unchanged.

**The honest summary of the limitation after this amendment:** Gate 1 is still a DNA measurement.
Nine RNA references let it be *described* on RNA, and two non-parallel ones are not enough to
license anything. The sentence Amendment 1 required — that a Gate 1 pass transfers to the RNA
stratum only by assumption — stands.
