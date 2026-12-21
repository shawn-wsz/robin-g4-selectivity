# Phase 3 — Structures and docking — GATE

**Status: run 2026-12-21, re-run the same day with a second scoring function. The gate FAILED on
every Vina cell and on four of five rDock gate cells; one rDock cell passed.** Results in
[`results.md`](results.md); pre-registration in [`prereg.md`](prereg.md), committed before
anything ran.

**Question.** Are there structures of adequate quality for these targets, and does docking add signal over the Phase 2 baseline?

**Gate.** If docking does not beat Phase 2, Phases 4, 4b and 4c do not run on docked poses and must be rescoped in writing first.

**Outcome in one line.** The docking score does not rank ROBIN's quadruplex hits above non-hits:
on the pre-registered primary cell it ranks them *below* non-hits, and it scores them no
differently against a non-quadruplex RNA receptor. **Pose geometry is a separate matter and
partly survives** — 47 of 48 redocked poses land on the deposited ligand's own region — so, as
`prereg.md` §4 fixed in advance, contact geometry may still be used in Phase 4b **as a hypothesis
generator, never as evidence**, while docked-pose *scores* may not be used at all.

**Re-run, same day (`prereg.md` Addendum C, `results.md` §9–§11, one page in
[`brief_notes.md`](brief_notes.md)).** Three additions. rDock, whose scoring function was
built for nucleic acids, fails the same gate on four of five gate cells; **the fifth — KRAS on the
G25T mutant structure 6T2G — passes** (AUROC 0.613, lift 1.37×, p = 0.006), so the verdict is
now about docking in general *and* has to name that cell. Beside it: preferring smaller
molecules alone gives 0.583 on the same ligands and ligand efficiency gives 0.619, the same
receptor fails under `vinardo`, and it is one gate cell of five with no multiplicity
correction. It is also the one rDock pair where the quadruplex clearly beats its non-quadruplex
decoy (0.613 vs 0.518); in three of the five decoy pairs the decoy wins.
Also: rDock's pocket finder finds **no cavity at all** on three of six quadruplexes
while the non-quadruplex control has a larger one than four of the six; and per-ligand pose
placement
**does not reproduce between two structures of the same target** (67% region agreement against a
68% shuffled baseline), which narrows the "geometry survives" claim to within one structure.

**Phase 4x audit A2 was run as part of this phase (2026-12-21)**, because Phase 3 reads its table
and the audit had never been run. 8 of 20 graded rows reach E2 or better, so the structural arm
is not forced to be a single-target case study. See
[`../phase4x_binding_site_verification/results.md`](../phase4x_binding_site_verification/results.md)
§A2. Structure coverage is graded E0–E3 for the evidence that each construct folds; only
E1-or-better targets are docked, because an E0 target has no structure to dock into that is not a
prediction of the thing being tested.

**Scope (Amendments 1 and 2, 2026-12-16).** For *within-fold preference* statistics the primary
set is the **6 RNA quadruplexes** — AKTIP, EWSR1, NRAS, TERRA, Zika3PrimeUTR, Zika_NS5 — and the
**8 DNA quadruplexes** are a secondary stratum, reported separately and never pooled into a
headline (Amendment 1). **Structure search and docking are not restricted to that set**
(Amendment 2): the target list here is every target at grade E1 or better, and **KRAS and MYC
appear by name in this phase's primary table whatever the grades turn out to be**. Where a DNA
quadruplex's fold number is reported, the backbone confound is named in the caption. See
[`../phase2_ligand_only_baselines/prereg.md`](../phase2_ligand_only_baselines/prereg.md).

**External targets (Amendment 2, 2026-12-16).** The three KRAS 5′ UTR quadruplexes are in this
phase's target list. **No experimentally determined 3D structure of a KRAS RNA quadruplex
exists**, so they are **grade E1** — solution biophysics only — and anything docked into them is
docked into a *model*. The E1 rule is not relaxed because the target is wanted: every panel,
caption and table entry says E1 and says the structure is predicted, and no KRAS rG4 docking
score is a headline number. The same bar applies to any later addition to the external set.
See [`../phase5b_external_validation/prereg.md`](../phase5b_external_validation/prereg.md).
