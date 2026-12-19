# Phase 4x pre-registration — binding-site verification

Written 2026-12-16, before audits A2 and A4 are run. Audits A1, A3 and A5 were computed while
this phase was being scoped and are therefore **not** pre-registered; they are reported in
`results.md` as descriptive, with no pass/fail threshold attached after the fact.

---

## 0. What this phase can and cannot establish

The question that prompted it: *will the Phase 3/4 simulations show whether the ligands bind the
quadruplex and not some other part of the target?*

**No, and nothing downstream of docking can.** Three reasons, and they are independent.

1. **The measurement has no site resolution.** A ROBIN hit is a fluorescence intensity from one
   labelled oligonucleotide over one immobilised compound. It records that the oligo was
   retained. It records nothing about which part of the oligo touched the compound.
   Site information absent from the measurement cannot be recovered by computation.
2. **Docking is circular here by construction.** The search space is the structure supplied. Give
   it a quadruplex and every ligand gets a quadruplex pose, ranked against other quadruplex
   poses. A compound that in the assay bound a single-stranded flank, a duplex stem, or the
   fluorophore returns a confident tetrad-stacking pose. Redocking a co-crystallised ligand to
   under 2.0 Å RMSD tests the geometry engine, not the provenance of a ROBIN label.
3. **For several of the fifteen constructs the quadruplex may not exist in the tube.** Audit A1
   below. Where a construct cannot fold an intramolecular quadruplex, "binds the quadruplex" is
   not a statement about that well. A1 applies a **canonical three-tetrad** criterion (four
   G-tracts of ≥3 guanines, loops 1–7 nt); it finds seven constructs short of it, of which three
   still satisfy the **two-tetrad** geometry (four G≥2 tracts). A1 is a filter, not a folding
   test, and only A2's experimental evidence assigns a grade — **an A1 failure is not an E0
   grade.** Two-tetrad quadruplexes are a real class, and the external KRAS constructs of
   `../phase5b_external_validation/prereg.md` are reported as two-tetrad folds, so the
   three-tetrad criterion is a property of ROBIN's declared set and not a bar any target must
   clear to enter the project.

**What Phase 4x does instead.** It grades, per target, the independent evidence that (a) the
construct folds into a quadruplex under the screen's conditions and (b) ligands of this class
engage the tetrad face rather than a flank. The grade then limits what the mechanism arm is
allowed to claim about that target. This converts an unstated assumption into a stated,
per-target bound — which is the only honest form the question has.

**What would settle it, and what this project will not do.** Settling it requires experiments:
CD or UV-melting shifts for each compound against the construct; binding in K⁺ against Li⁺;
binding against a G-to-T mutant that cannot fold; footprinting or SHAPE with ligand bound; NMR
imino-proton titration; ITC for stoichiometry. None is computational and none is in scope. Where
the literature already reports one of these for a construct, A2 captures it; otherwise the limit
is declared and the claim is narrowed, not argued around.

---

## 1. Audits

| # | Audit | Input | Status |
|---|---|---|---|
| A1 | Construct folding plausibility: tract census, G4Hunter, intramolecular geometry | public ROBIN sequence table | run |
| A2 | Published folding and binding-site evidence per construct, graded E0–E3 | literature, PDB, `g4.x3dna.org` | **not started** |
| A3 | Label-confound test: does hit rate track G-richness, length or G4Hunter rather than class | ROBIN hit matrix | run |
| A4 | Orthogonal evidence for ROBIN hits: published affinities, competition, or structures for any compound in the library | BindingDB, ChEMBL, cited follow-ups | **not started** |
| A5 | Label overlap: pairwise sequence similarity among the 15 constructs | ROBIN sequence table | run |

A1, A3 and A5 are in `scripts/phase4x_construct_audit.py` and re-run from the public release
alone. A2 and A4 are literature work and produce a table each, with one row per target or
compound and a source for every cell.

---

## 2. Evidence grades (A2)

Assigned per target, by the strongest evidence found. The grade is a property of the
**construct**, not of the gene.

| Grade | Requires |
|---|---|
| **E3** | An experimental structure of this exact construct, with the screen's cation present, plus solution folding data (CD and/or thermal melting) on the same sequence |
| **E2** | An experimental structure of a variant differing by at most 2 substitutions or 3 flanking nucleotides; **or** solution folding data on the exact construct plus a structure of the same sequence family |
| **E1** | Solution biophysics only — CD, thermal melting, imino-proton counting, native gel — on the construct or a close variant. No structure |
| **E0** | Prediction or assertion only: G4Hunter, Quadparser, "a G4 has been reported in this gene" with no data on this sequence |

Each row of the A2 table carries: target, grade, PDB ID or citation, method, resolution or
restraint count, cation modelled, exact sequence of the deposited construct, number of
differences from the ROBIN construct, and whether the structure includes a bound small molecule.
A grade with no source in the row is a bug.

**Gate.** A target enters Phases 3, 4, 4b and 4c as a *primary* target only at E2 or better.
E1 targets may be docked and reported, labelled E1 on every figure and in every table. **E0
targets are not docked**: there is no structure to dock into that is not a prediction of the
thing being tested.

**A2 covers the external targets too (added 2026-12-16, Amendment 2 to the Phase 2 prereg).**
The three KRAS 5′ UTR RNA quadruplexes of
[`../phase5b_external_validation/prereg.md`](../phase5b_external_validation/prereg.md) get a
row in the A2 table on the same terms as the 15 ROBIN constructs, scored by the same grade
definitions, with the same required fields. **No exemption is made for a target the project
wants.** On the evidence in hand they grade **E1** — CD, CD melting, imino-proton counting,
cation dependence and in-cell BG4 data, and no deposited 3D structure — so the E1 handling
above applies to them in full: dockable, labelled on every figure, never a headline number.
If a structure of a KRAS rG4 appears later, the row is regraded by this table and not by
argument. They also bring the one thing the ROBIN constructs lack, a **published G4-disrupted
mutant** of the same sequence, which is a stronger control than any grade: it enters A4.

---

## 3. Expected outcomes, stated before A2 and A4 run

- **E1 (coverage).** We expect **2 of the 6 RNA primary targets** to reach E2 — NRAS and TERRA —
  and expect the **DNA secondary set to be better covered than the RNA primary set**, because
  promoter quadruplexes have been solved for twenty years and most RNA quadruplexes have not.
  If that inversion holds it is a result, and an awkward one: the scope decision of 2026-12-16
  (Amendment 1 to the Phase 2 prereg) put the primary set where the structures are not.
  Amendment 2, written the same day, makes the gene the unit of scope, so a well-covered DNA
  promoter set is no longer an embarrassment: it is KRAS and MYC, which the board opens on.
- **E2 (threshold).** Fewer than six targets at E2 → Phase 4 is reported as a **case study** on
  the covered targets, never as a general claim about quadruplex discrimination. This threshold
  is inherited from the project plan and is not moved after the count is known.
- **E3 (confound).** If A3 had shown hit rate tracking %G or length, the quadruplex label would
  have been partly a G-richness label and the fold task would have been partly a composition
  task. It does not (`results.md` §3), so that objection is closed by measurement rather than by
  assertion.
- **E4 (orthogonal).** We expect **few or no** ROBIN quadruplex hits to have published affinity
  or competition data, because Phase 1b already found no validated quadruplex ligand in the
  library above the 0.4 Tanimoto applicability threshold. A near-empty A4 table is the expected
  result and is reported as a limit on external validation, not hidden.

Both directions of each outcome get the same write-up.

---

## 4. What the mechanism arm may compute once a target clears the gate

This is the specification the later phases inherit; nothing here runs in Phase 4x.

**Region partition.** DSSR (`x3dna-dssr --json`) plus ElTetrado assign every target residue to
one of: terminal tetrad face, internal tetrad, propeller loop, lateral loop, diagonal loop,
groove, backbone. No residue is assigned by hand.

**Hydrogen-bond counting and the other mechanistic descriptors.** Per ligand–target complex,
computed with ProLIF over the retained poses:

| Descriptor | Definition |
|---|---|
| H-bonds by region | donor–H···acceptor pairs with distance ≤ 3.5 Å and angle ≥ 130°, counted separately against each region above, and against base, ribose-2′-OH and phosphate acceptors |
| 2′-OH contacts | H-bonds specifically to ribose 2′-OH — the one chemical difference between an RNA and a DNA quadruplex, so this is the backbone-selectivity term |
| π-stacking overlap | overlap area of the ligand's aromatic system with the terminal tetrad plane |
| cation–π and π–cation | as ProLIF defines them, with the K⁺ channel axis distance reported alongside |
| heavy-atom contacts | ligand heavy atoms within 4.0 Å of each region, and the same count divided by ligand heavy-atom count |
| buried SASA by region | ligand SASA buried against each region |

Three rules that come with them, because a raw hydrogen-bond count is not evidence on its own:

1. **Pose dependence.** Report every descriptor over the retained poses (mean and range), not
   for the top pose alone, and over at least two deposited structures per target where two exist.
2. **What the number is.** On a docked pose, an H-bond count is the docking program's geometry,
   not a measured contact; on a deposited complex it is the depositor's model. Figures say which.
3. **The null.** The region labels are permuted and every descriptor recomputed. A descriptor
   that survives region permutation is a contact-count effect, not a region effect, and the
   core-versus-loop hypothesis gains nothing from it.

---

## 5. Effect on the rest of the project

- Phase 3 reads the A2 table instead of searching the PDB afresh, and docks only E1-or-better
  targets.
- Phase 4, 4b and 4c inherit the grade per target and print it on every per-target figure.
- Phase 5b's external set is whatever A4 finds, with the applicability-domain gate applied
  before any prediction is reported.
- Phase 7's failure-mode panel gets the A1 result as its first entry: the project's labels come
  from an assay with no site resolution, over constructs that in seven cases of fifteen cannot
  fold the structure they are named for.
