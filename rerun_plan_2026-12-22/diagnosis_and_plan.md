# Revised plan for Phases 2, 3 and 4 — diagnosis first, then the design

Written 2026-12-22, after Phase 4 and 4b (PR 10) and before anything in this plan is run. It is a
plan, not a result: it contains no new measurement of its own, and every number in it is carried
from a committed phase with its provenance tag.

Provenance tags: **[VERIFIED]** computed in this repository by a committed script;
**[INHERITED]** from a publication or an earlier phase's committed table; **[INFERRED]** reasoned
to rather than computed.

Companion files: [`model_and_prior_art.md`](model_and_prior_art.md) for the model and what can be
adapted from other fields, [`local_run.md`](local_run.md) for the run itself, and
[`chemistry_workstream.md`](chemistry_workstream.md) for the per-compound arm.

---

## 0. The two constraints this plan is written under

**The Phase 4b prereg §5 is in force.** It was committed before anything ran and says that if P2
matches P1, Phase 4c may not be built on terms P2 showed to be region-independent. P2 exceeded P1
under both models — GBM lift 1.129 against 1.069 [VERIFIED, `../phase4b_physics_interaction_model/results.md`] —
so the region partition is removed from the design rather than refined. Nothing below recovers it
under another name, and a reading of this plan that has Phase 4c resuming on the named region
terms is a misreading.

**This plan is not a search for a configuration that passes the gate.** Every change below names
the measured cause it addresses, carries its own pre-registered threshold, and carries its own
failure branch. Where a change would raise a number without addressing a diagnosed cause it is
left out, and the two places where that applies are named in §6.

---

## 1. What Phase 4 actually diagnosed

Section 8b of `../phase4_mechanism/results.md` was written after the result was in view and is
labelled post hoc there, so it decides nothing on its own. It does, however, measure three things,
and those three measurements are what this plan is built on.

### Cause A — every named term was an extensive quantity, so the physics block was size

All 45 terms are counts or areas summed over a pose. The rank correlation between the total
number of region-partitioned contacts and heavy-atom count is +0.567 on 7X8M, +0.546 on 3IBK,
+0.613 on 2O3M and +0.571 on 4WO2 [VERIFIED], and the free-surface term runs at ρ 0.88 to 0.93
with heavy-atom count on every cell [VERIFIED]. Heavy-atom count is already available to a
ligand-only baseline, so a block of extensive terms cannot add information that the baseline
lacks. The single term that escaped is the one that is intensive by construction:
`buried_fraction_mean` on KRAS, AUROC 0.610 at ρ −0.608 with size [VERIFIED], which is the most
informative structural quantity the phase produced.

The same pattern appears a phase earlier. Heavy-atom count reproduced the CKIT docking score's
AUROC to four decimal places at 0.5407 [VERIFIED, Phase 3], and on the one rDock cell that passed
the gate, ligand efficiency scored 0.6188 against the docking score's 0.6125 [VERIFIED, Phase 3
re-run]. Three phases have now measured the same confound, which is why it is treated here as the
primary diagnosed cause rather than as one limitation among several.

### Cause B — the region partition was a receptor constant

The share of a ligand's contacts falling in each region is a property of the structure and not of
the compound. Terminal-tetrad share runs from 0.440 on 7X8M down to 0.023 on 4WO2 and loop share
from 0.108 up to 0.783 [VERIFIED], while within one receptor hits and non-hits differ by at most
ten percentage points [VERIFIED, largest gap 10.4 pp on the 3IBK flank]. Each region column is
therefore close to a receptor-fixed fraction of a size-driven total, and permuting the labels
hands the model a different fixed fraction of the same total, which is why scrambling is free.

The consequence that matters for the design is not about regions at all. It is that pooling rows
across receptors lets any model read receptor identity out of the feature values, which is why a
receptor one-hot on its own recovers lift 1.2817 of the full 45-term model's 1.394 [VERIFIED,
post hoc, Phase 4b].

### Cause C — the discriminating geometry is the part the method represents worst

The terminal tetrad is the same four guanines in every parallel quadruplex, and it is the feature
docking reproduces best, with 47 of 48 top poses landing on the deposited ligand's own region
[VERIFIED, Phase 3]. What differs between targets is the loops and the flanks, and those are
flexible, often poorly resolved, and modelled throughout Phases 3 and 4 as rigid with no water and
no ion dynamics. The blind cavity probe found zero detectable cavities on 2M18, 3IBK and 7X8M at
rDock's documented defaults, while the non-quadruplex control 1CSL returned 1,031 Å³, larger than
four of the six quadruplexes [VERIFIED, Phase 3 re-run].

So the best-reproduced part of the structure is the part that cannot discriminate, and the part
that could discriminate is modelled in the form least able to show it.

---

## 2. Revised Phase 2 — the aromaticity and planarity question, on the axis that has an effect

### Why it belongs here and not in Phase 4

Aromatic surface area and planarity are ligand properties, and the project's one real effect is on
the ligand axis: the backbone-matched primary fold task gives ECFP4 AUROC 0.674 at lift 1.45× over
a 0.326 base rate [VERIFIED, PR #7]. The within-target axis is at chance — median 0.522 over 91
pairs, 0.493 over the 474 monogamous binders [VERIFIED, Phase 2], and 1.04 within the RNA
quadruplex alone [VERIFIED, Phase 4b] — so a planarity test run there cannot return anything
interpretable whichever way it falls. The Phase 4 thread measured exactly that on 2026-12-22:
largest fused aromatic system gives AUROC 0.527 on KRAS, 0.457 on TERRA and 0.501 on CKIT, with
TERRA's hits *less* aromatic at 6.88 against 7.21 atoms [VERIFIED in that thread, carried here as
INHERITED].

### The design problem that has to be fixed before the test means anything

Aromatic surface area is extensive, so it co-varies with molecule size, and a test that shows
aromatic surface area ranking hits better than chance would be Cause A again with a different
label. The ladder below is therefore built so that size is the floor rather than an unstated
passenger.

| rung | content | why |
|---|---|---|
| **L0** | heavy-atom count and molecular weight alone | the floor every other rung must clear, because three phases have found size reproducing a structural result |
| **L1** | intensive shape and aromaticity only: aromatic heavy atoms as a fraction of heavy atoms, largest fused aromatic system divided by heavy atoms, NPR1 and NPR2, plane-of-best-fit deviation, fraction sp3, aromatic SASA over total SASA, rotatable bonds per heavy atom | the flat-face narrative's own prediction, stated so that it cannot be satisfied by size |
| **L2** | ECFP4, 2048 bits, radius 2 | the standing 0.674, as the ceiling |

Fitted on the Phase 2 splits and seeds, scaffold `GroupKFold(5)` with ten seeds, on the
backbone-matched primary fold task (6 RNA quadruplexes against the 21 non-G4 RNA targets, n = 438,
143 positives, base rate 0.326) and on the declared variant F-RNA-vs-silent (n = 19,035, base rate
0.032), reported as lift with the base rate beside it.

### Thresholds and failure branches

- **T2.1.** L1 beats L0 by more than the seed spread on the primary fold task. *If it does not*,
  the flat-face narrative loses its cheapest support, `/topics/robin-g4-narrative.md` and the
  narrative paragraph in the report are amended to say so, and the re-run does not go looking for
  a different flatness descriptor until one is justified by something other than this failure.
- **T2.2.** L1 reaches within 0.02 AUROC of L2, which is the gap Phase 2 measured between ECFP4,
  207 RDKit descriptors and a 31.8k-parameter GINE [VERIFIED]. *If L1 sits well below L2*, then
  planarity is not what the fingerprint reads, and the sentence that gets written is that a
  learned fingerprint carries fold selectivity which named shape descriptors do not reproduce —
  reported as a negative for interpretability rather than softened.
- **T2.3, the one that can embarrass the project.** Plane-of-best-fit deviation and the normalised
  principal moments separate hits from non-hits *after* heavy-atom count is regressed out. *If the
  partial effect is null*, then "flat aromatic surface drives binding" is a restatement of "larger
  molecules bind more often", and that is what the results file says.

### The prediction recorded before the run

The within-target measurements point the opposite way to the canonical G-quadruplex pharmacophore.
Rotatable bonds is the one term moving consistently, at 0.515, 0.557 and 0.538 with hits more
flexible on all three cells, and hits are smaller on two of the three [INHERITED from the Phase 4
thread, 2026-12-22]. Rotatable bonds also out-ranked the docking score on TERRA at 0.557 against
0.356 [VERIFIED, Phase 3].

So the prediction entered before the fold-axis run is that **ROBIN's quadruplex binders will come
out smaller and more flexible rather than flatter and more aromatic**. If the fold axis agrees,
the finding is that the compounds this screen calls quadruplex binders are chemically unlike the
published G-quadruplex ligand class, which sits consistently beside Phase 5b's result that three
published G4 ligands in the library are called non-hits on every quadruplex they were screened
against [VERIFIED, Phase 5b]. That is a claim about the labels the field now trains on, and it is
worth more than a confirmation of the pharmacophore would have been.

---

## 3. Revised Phase 3 — three changes, each tied to one cause

### 3r.1 Receptor ensembles in place of single structures (Cause C)

Dock into every deposited model of the NMR entries rather than model 1 alone, and score by the
best value across the ensemble. Where only a crystal structure exists, a short restrained-dynamics
ensemble is the fallback arm and is declared the weaker one, because the published comparison on
HIV-1 TAR found a single apo structure correlating with measured affinity at R = 0.13, twenty
naive apo-MD snapshots at R = 0.39, and a twenty-member ensemble selected against NMR residual
dipolar couplings at R = 0.66 against R = 0.71 for the known bound structure
([Stelzer 2011](https://doi.org/10.1038/nchembio.596)) [INHERITED]. An unrestrained ensemble
recovers roughly a third of what a restrained one does, so the fallback arm is reported as a
weaker test and not as the test.

- **T3.1.** Ensemble docking raises the gate statistic on at least one previously failing cell by
  more than the seed spread, which Phase 3 measured as tight — AUROC differing by 0.0003 between
  seeds on TERRA at seed ρ 0.880 [VERIFIED]. *If ensembles do not move it*, rigid-receptor
  modelling was not the binding constraint, no further receptor work is done, and Phase 4 proceeds
  on the ligand axis alone.
- **T3.2, the loop-reproducibility stop condition.** Loop-region contact assignment agrees across
  ensemble members above a shuffled null. Phase 3's E-C4 already found that per-ligand pose
  placement carries no information across two structures of one target, at agreement 0.674 against
  a shuffled-null median of 0.679, p = 0.79 [VERIFIED]. *If placement does not reproduce across
  models of a single entry either*, then no loop claim can be made with this method at all, and
  the narrative's "selectivity would live in the loops" is recorded as untestable here rather than
  as unsupported — which is itself a result the board can carry.

### 3r.2 Cavity-bearing receptors, and a prediction already in trouble

One cell passed the gate: KRAS on 6T2G, blind cavity, AUROC 0.6125, lift 1.367×, permutation
p = 0.006, with a second seed also passing [VERIFIED, Phase 3 re-run]. It is also the one gate
cell whose receptor has a detected cavity at 275.6 Å³ where 2M18, 3IBK and 7X8M have none
[VERIFIED]. The obvious re-test is whether the gate passes more often where there is a pocket, and
that is pre-registered here with its own difficulty stated: **2O3M at 585.3 Å³ and 4WO2 at
1,694.9 Å³ have larger cavities than 6T2G and both failed** [VERIFIED], so a pocket already looks
necessary rather than sufficient.

- **T3.3.** Across the six quadruplex receptors, the gate statistic correlates positively with
  detected cavity volume. *If the correlation is null or negative*, the cavity probe's result is
  reported as descriptive only, the sentence "docking should start working on receptors with a
  real pocket" is withdrawn from the narrative document, and the single passing cell stays a
  single cell with no mechanism attached to it.
- Run at `-n 50` rather than `-n 5` on the cells that carry this test, because the convergence
  cell showed ten times the search perturbing the ranking slightly more than a seed change does,
  at ρ 0.776 against 0.8525 [VERIFIED].

### 3r.3 The size-normalised score, reported on every cell (Cause A)

For each cell, report the gate statistic three times: for the raw score, for ligand efficiency,
and for the score with its linear size dependence removed. Phase 3's re-run already has the first
two on the passing cell at 0.6125 and 0.6188, and the size-removed score at 0.5331 on seed 1 and
0.4789 on seed 2 [VERIFIED, post hoc there].

- **T3.4.** *If the size-removed score sits at chance on every cell including 6T2G*, the docking
  arm's conclusion is that these functions rank by molecular size on a flat face and that the one
  pass is a size effect too. No new computation is needed to make that statement; the re-run only
  makes it on every cell at once instead of post hoc on one.

---

## 4. Revised Phase 4 — what replaces the region partition

The model, the prior art and what can be adapted are in
[`model_and_prior_art.md`](model_and_prior_art.md). The design constraints are here.

Phase 4b's ladder says what "more capable" cannot mean. P4, which is the named terms plus a
learned residual, scored 1.359 against P3's frozen ligand fingerprint at 1.401 [VERIFIED], so more
capacity over the same features reproduces the ligand-only control with a worse name. Three things
can add capability without that happening, and all three are changes to what the model is shown
rather than to how much it can fit: finer features, better geometry, and a model class whose
non-linearities are readable.

Three design rules follow, each from a cause:

1. **Every feature is intensive by construction** (Cause A). Contacts per ligand heavy atom,
   buried fraction rather than buried area, stacking overlap per aromatic ring, hydrogen bonds per
   donor or acceptor. Not a size covariate added to extensive features, because regressing size
   out afterwards leaves the features still carrying it.
2. **No region labels anywhere, and features are standardised within receptor before pooling**
   (Cause B). Within-receptor standardisation is what makes the receptor one-hot control
   meaningful, because a model that still works once each cell's features are centred on that
   cell cannot be reading a base rate.
3. **Features are computed over all retained poses of all ensemble members** (Cause C), with the
   single structure each hypothesis came from named, as Phase 3's E-C4 requires.

### Thresholds and failure branches

- **T4.1, the only threshold that decides the phase.** The model beats both the receptor one-hot
  at 1.2817 and frozen ECFP4 at 1.401 **on leave-one-target-out**, not on cross-validation.
  Leave-one-target-out is the only split where a target-identity lookup cannot help, and Phase 4b
  already showed the asymmetry: P1 does not transfer, at 0.985, 1.024 and 1.120, while P3
  transfers better than it cross-validates, at 1.68 to 1.93 [VERIFIED]. *If the model beats ECFP4
  in cross-validation but not under leave-one-target-out*, it is reported as having learned the
  targets and the mechanism claim is not made.
- **T4.2, intensiveness.** Heavy-atom count alone no longer reproduces the model's AUROC to within
  the seed spread on any cell. *If it does*, the normalisation failed and the phase reports that
  the quantity is still size.
- **T4.3, receptor-blinding.** After within-receptor standardisation, a receptor one-hot drops to
  base rate. *If it does not*, pooling still leaks target identity and no pooled number is quoted
  at all, which would leave the phase with four per-cell results and no headline.
- **T4.4, reporting.** Every per-term shape function is reported whichever direction it points,
  including where a physically expected term comes out with the wrong sign. A model class was
  chosen partly so that a wrong sign is visible, and hiding one would waste the choice.

### What is deliberately not done

Phase 4c does not resume on the named region terms, under Phase 4b prereg §5. The region partition
is not re-derived with a better tetrad finder either, because ElTetrado already matches 10 of 11
published tetrad counts [VERIFIED] and the partition's failure was never an annotation error.

---

## 5. The per-compound chemistry arm

Specified in [`chemistry_workstream.md`](chemistry_workstream.md), because shawnwang asked for the
hits to be examined individually and the findings compiled and generalised. The short version is
that the arm is designed as a characterisation of the hit class rather than as a mechanism study,
its strata are declared by rule before any label is read, and the two readings of a null are
written down before the run.

---

## 6. Where the ROBIN labels bound this, and no change in §2 to §4 can rescue it

Four bounds, stated once and carried into every file this re-run produces.

**No site resolution.** The small-molecule microarray reports that a compound bound an immobilised
oligonucleotide and not where on it. Every mechanism claim about which part of a quadruplex a
ligand touches is therefore a claim about a docked pose scored against a label that cannot see
poses. Ensembles do not change this, atom-pair potentials do not change this, and no model class
changes it. The ceiling on the whole structural arm is "consistent with", and the published
state of the art has the same ceiling, since RNAmigos2's own authors list unmodelled binding-site
flexibility as a limitation ([Carvajal-Patiño 2025](https://doi.org/10.1038/s41467-025-57852-0))
[INHERITED].

**One threshold.** A hit is a single cut, so the labels cannot support a graded affinity claim and
no regression target exists. Every number in Phases 2, 4 and 4b is a ranking statistic on a binary
with a stated base rate, and that is the strongest form available.

**A 4 % hit rate on the library-wide axis.** The docked cells sit at 0.3644, 0.3952 and 0.3119
only because they were sampled to be roughly balanced [VERIFIED], so a pooled docked number rests
on about 700 rows and four targets, which the Phase 4b prereg already prints on its own figure.

**Three published G-quadruplex ligands in the library, all called non-hits.** Berberine,
mitoxantrone and CX-5461, each screened on 11 of the 15 quadruplex targets with zero hits
[VERIFIED, Phase 5b]. Berberine is the sharpest case, because it is 7X8M's own deposited ligand
and Phase 3 redocked it to 0.6 Å on five of six runs [VERIFIED] — the project can reproduce its
crystallographic pose and the labels it trains on call it a non-hit. Mitoxantrone is independently
a 55 nM binder of HIV-1 TAR, recovered and validated in a published ensemble screen
([Stelzer 2011](https://doi.org/10.1038/nchembio.596)) [INHERITED], so it is a real nucleic-acid
binder that this screen's quadruplex calls still decline.

### The consequence, stated plainly

**On the within-target axis the labels bound the result below anything this plan could recover.**
Phase 2 measured 0.522 across 91 pairs with a monogamous-binder floor of 0.493, and Phase 4b
measured 1.04 within the RNA quadruplex alone. Both are at chance, and a revised Phase 4 that
reported a within-target win should be disbelieved by its own authors before anyone else gets the
chance. Two of the changes above would raise a within-target number without addressing a diagnosed
cause — adding more structures until one pair separates, and tuning the contact-distance cutoff —
and both are left out for that reason.

**The value of this revision is on the fold axis**, where the effect is real at 1.45× over a 0.326
base rate and where the mechanism question is answerable, because on that axis the question is
about what kind of molecule binds a quadruplex rather than about where on a quadruplex it binds,
and the labels can speak to the first.

### What this does to the headline

The mechanism headline is kept, as decided on 2026-12-16, and its subject moves from *where on the
target* to *what kind of molecule*. Panel 1 stays the core-and-loop schematic, and its sentence
changes from "the core is shared, the loops are not" to the version the measurements support: the
core is shared and carries no discrimination, the loops differ and are the part this method
represents worst, and such discrimination as exists is carried by the compound. That is a
mechanism claim, it is physical, it is testable on the fold axis, and §2 contains the test that
could falsify it.
