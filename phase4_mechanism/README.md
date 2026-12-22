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
