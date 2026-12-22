# Phase 4b — Physics-term interaction model

**Status: run 2026-12-22. They do not.** Results in [`results.md`](results.md); the one-page
version is in [`../phase4_mechanism/brief_notes.md`](../phase4_mechanism/brief_notes.md).

**Question.** Do physics-based interaction terms predict discrimination better than, or on top
of, the learned model?

**Answer, in one line.** A frozen ligand fingerprint that never sees the target scores 1.40×
base rate against the 45 named physics terms' 1.069×, the named terms score no better than the
same terms with their region labels scrambled, and a model given nothing but which receptor a
row came from recovers almost all of the pooled result.

**What ran.** Rungs P1–P4 on 702 pooled (ligand, target) rows from three targets,
leave-one-target-out, thin versus thick, and the pre-registered 2′-OH ablation on four cells
(950 rows). Same protocol as Phase 2 and Phase 4. Uni-Mol's weight hosts are off this
environment's allowlist, so rung P3 uses the fallback the prereg declared — frozen ECFP4 — and
every row names the substitution.

**Consequence for Phase 4c, binding.** §5 of the prereg says that if P2 matches or exceeds P1
the mechanism section is rewritten accordingly and Phase 4c may not be built on terms P2 showed
to be region-independent. P2 exceeded P1 under both models, so that constraint is in force.
Phase 4c did not start in this thread.

**Descriptors are specified in [`../phase4x_binding_site_verification/prereg.md`](../phase4x_binding_site_verification/prereg.md) §4**,
including the 2′-OH hydrogen-bond term that is the one chemical difference between an RNA and a
DNA quadruplex, and the three rules that come with a hydrogen-bond count: pose dependence, what
the number actually is, and the region-permutation null.

**The 2′-OH term is also the backbone-confound test (Amendment 2, 2026-12-16).** All 21 non-G4
ROBIN targets are RNA, so any fold task with a DNA quadruplex in the positive class can be
solved by preferring DNA. The 2′-OH contact term measures how much of the model's
discrimination rides on the sugar: ablate it and report what happens to DNA-versus-RNA
discrimination and to within-RNA discrimination separately. Reported either way.
