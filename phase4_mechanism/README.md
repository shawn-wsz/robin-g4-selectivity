# Phase 4 — Mechanism

**Status: run 2026-12-22. The core-versus-loop mechanism claim does not survive.**
Results in [`results.md`](results.md); the one-page version, covering Phase 4b too, is in
[`brief_notes.md`](brief_notes.md).

**Question.** What interactions distinguish a binder of one quadruplex from a binder of another?

**Answer, in one line.** Not the region a ligand's contacts land in: no structural feature block
separates from a ligand-only block on any of five docked cells, and fitting the same terms to
randomly reassigned region labels scores as well or better.

**What ran.** Five cells (KRAS/7X8M, TERRA/3IBK, CKIT/2O3M, CKIT/4WO2, and 1CSL as the
non-quadruplex control), 10 seeds, Murcko-scaffold GroupKFold(5), rankers only, no docked-pose
score anywhere. The region partition comes from ElTetrado 1.12.4, declared in the prereg as the
substitute for licence-gated DSSR and validated against 11 published tetrad counts before use.
Phase 3's own region tables were reproduced exactly (236/236, 248/248, 218/218, 218/218,
248/248) as the prereg's stop condition before any new descriptor was allowed to matter.

**Gate dependency.** Phase 3's gate failed, so this phase used contact geometry as a hypothesis
generator and no docked-pose scores at all, as that failure pre-registered. Phase 4x's evidence
grade travels with every per-target claim.

**Blocked on Phase 4x as well as Phase 3 (2026-12-16).** Every per-target claim carries that
target's Phase 4x evidence grade on the figure. The interaction descriptors, including
hydrogen-bond counting by region, are specified in
[`../phase4x_binding_site_verification/prereg.md`](../phase4x_binding_site_verification/prereg.md) §4.

**Headline decision, 2026-12-16.** The project owner chose to keep the mechanism as the
headline, as a declared case study on the targets whose structures are solved. Two things follow
and they are not optional: the primary dependent variable here is **fold selectivity** (AUPRC
2.78× base rate), not within-fold preference (1.08×), because explaining the weaker axis would
breach the standing rule against attributing an absent effect; and within-fold preference is
still tested on the solved targets, with the pair count stated, and reported whichever way it
falls.

**Gene set (Amendment 2, 2026-12-16).** KRAS and MYC appear by name in this phase's primary
table or figure, whatever the numbers do. KRAS is carried in both backbones — ROBIN's promoter
DNA quadruplex and the external 5′ UTR RNA quadruplexes — and MYC by its promoter DNA
quadruplex, there being no known MYC RNA quadruplex. Where a gene's contact profile is weak or
null, the figure shows that rather than omitting the gene.

## Phase 4x gate, settled 2026-12-21

Audit A2 is run. **8 of 20 graded rows reach E2 or better**, against a threshold of six, so
Phase 4 may be written as a panel study rather than a case study. The panel is:
**CKIT (E3), TERRA, NRAS, VEGF, KRAS, BCL2, MYC_Pu22, MYB** (all E2).

Four constraints come with it and are not optional:

1. **The panel is 6 DNA quadruplexes and 2 RNA ones.** Amendment 1's primary stratum is the
   RNA set, and only NRAS and TERRA reach E2 there. Any fold-axis number from a DNA target
   carries the backbone confound in its caption: all 21 non-quadruplex ROBIN targets are RNA.
2. **MYC_Pu22 and MYB are graded on structures that are not their gene's** — MYC_Pu22 on a
   generic parallel 17-mer, the CHL1 intron and Neisseria pil-E; MYB on a (GGA)4 repeat.
   Every per-target figure prints the grade, and these two also print that.
3. **ROBIN's MYC_Pu22 construct is not the deposited Pu22 sequence** (10 of 18 nt shared with
   the nearest MYC entry). Do not describe this target as "the MYC Pu22 quadruplex".
4. **MYCN's published ligand binds at the base of a hairpin, not a tetrad face** (Nucleic
   Acids Res 49:7856, 2021). MYCN is E1 and not in the panel, but that finding is evidence
   against a core-contact account and belongs in the mechanism section whichever way the
   panel falls.

## Phase 3 gate, settled 2026-12-21 — docked-pose SCORES are out

Phase 3 ran and **the gate failed on every scored cell** (TERRA under both scoring functions and
both structures, CKIT at E3, KRAS on the one receptor where redocking succeeded). See
[`../phase3_structures_docking/results.md`](../phase3_structures_docking/results.md). What that
fixes for this phase, per `../phase3_structures_docking/prereg.md` §4, written before the run:

1. **No docked-pose score may enter Phase 4, 4b or 4c** — not as a feature, not as a ranking, not
   as a filter. On the primary cell the score ranks ROBIN's hits *below* non-hits; on CKIT
   heavy-atom count reproduces its AUROC to four decimals; on all three targets a trivial
   property out-ranks it.
2. **Contact geometry may be used, as a hypothesis generator and never as evidence.** 47 of 48
   redocked poses land on the deposited ligand's own region, and on KRAS's 7X8M `vina` reproduces
   the deposited pose to 0.6 Å — so a pose can be a reasonable guess at *where* a ligand sits
   while its score says nothing about *which* ligands bind.
3. **Which structure of a target you dock into decides where the poses land.** Top-pose region on
   CKIT's 2O3M is 74% loop; on TERRA's 3IBK it is 68% terminal tetrad. Any contact profile in
   this phase states its receptor, and a target with two structures is run against both.
4. **Region labels do not come from Phase 3.** Its geometric tetrad finder matched only 7 of 10
   published tetrad counts, so Phase 3's region analysis is reported as failed and **Phase 4b
   must run DSSR or ElTetrado itself**, not inherit those labels.

### Re-run of 2026-12-21 — three amendments to the list above

Full account in `../phase3_structures_docking/results.md` §9–§11, one page in that folder's
`brief_notes.md`.

5. **Point 1 now covers two scoring-function families, and it has one exception.** rDock —
   whose intermolecular function was parameterised for nucleic acids, with an explicit stacking
   term — fails the same unchanged gate on four of five gate cells. **The fifth passes**: KRAS on
   6T2G, the G25T mutant conformer, AUROC 0.613, lift 1.37×, permutation p = 0.006. The
   pre-registered branch for that case is open, so **Phase 4 may not state "docking cannot rank
   these labels" without naming this cell**. What goes with it: preferring smaller molecules
   alone gives 0.583 and ligand efficiency 0.619 on the same ligands, the same receptor fails
   under `vinardo` (0.509), 6T2G's tetrad count disagrees with its publication so it carries no
   region claim, and it is one gate cell of five with no multiplicity correction. Pointing the
   other way: it is the one rDock pair whose quadruplex clearly beats its non-quadruplex decoy
   (0.613 vs 0.518), where in three of five pairs the decoy wins. The ban on
   docked-pose **scores** in Phases 4, 4b and 4c therefore stands as the working rule, with this
   cell named as the single place a re-test would start. A second seed on that cell passes too
   (0.587, rank correlation 0.85 with the first), so the pass is not a seed artifact — but on
   that seed size alone (0.583) matches the docking score, and removing size leaves 0.479. The
   two programs' rankings share at most a fifth of their variance and on CKIT lean in opposite
   directions.
6. **Point 3 is now measured, and it is stronger than stated.** Two structures of the same target
   agree on 67% of ligands' region tags — against a shuffled baseline of 68%. **Per-ligand
   placement carries no information across structures.** So a geometry hypothesis must name the
   single structure it came from and must never be stated as a property of the target. Point 2
   stands: that claim was about redocking a deposited ligand into its own structure, which is a
   different thing.
7. **Region tags do not separate binders from non-binders**, on any validated receptor: the
   largest gap is 10.4 percentage points (TERRA 3IBK flank), which marginally exceeds the
   10-point bound the re-run pre-registered and is reported as exceeded, and on KRAS the two
   classes match to 0.2 points. The one lead worth carrying into Phase 4b is that TERRA's only non-trivial gap is
   at the **flank**, not a tetrad face — the opposite of a stacking-driven expectation. Point 4
   is unchanged: run DSSR or ElTetrado, do not inherit Phase 3's labels. 7X8M did pass the
   finder's published-count check and so is the one KRAS receptor these tags exist for.
