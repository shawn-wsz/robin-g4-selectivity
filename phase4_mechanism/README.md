# Phase 4 — Mechanism

**Status: not started.**

**Question.** What interactions distinguish a binder of one quadruplex from a binder of another?

Blocked on the Phase 3 gate.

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
