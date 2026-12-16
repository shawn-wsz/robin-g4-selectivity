# Phase 4b — Physics-term interaction model

**Status: not started.**

**Question.** Do physics-based interaction terms predict discrimination better than, or on top of, the learned model?

Blocked on the Phase 3 gate.

**Descriptors are specified in [`../phase4x_binding_site_verification/prereg.md`](../phase4x_binding_site_verification/prereg.md) §4**,
including the 2′-OH hydrogen-bond term that is the one chemical difference between an RNA and a
DNA quadruplex, and the three rules that come with a hydrogen-bond count: pose dependence, what
the number actually is, and the region-permutation null.

**The 2′-OH term is also the backbone-confound test (Amendment 2, 2026-12-16).** All 21 non-G4
ROBIN targets are RNA, so any fold task with a DNA quadruplex in the positive class can be
solved by preferring DNA. The 2′-OH contact term measures how much of the model's
discrimination rides on the sugar: ablate it and report what happens to DNA-versus-RNA
discrimination and to within-RNA discrimination separately. Reported either way.
