# Phase A — Published-method comparison

**Status: not started.**

**Question.** How do published G4-ligand prediction methods do on this same task and these same splits?

Needs Phase 2's splits first. Keep each external method's environment notes next to its script.

**The external KRAS targets enter here (Amendment 2, 2026-12-16).** The three KRAS 5′ UTR
quadruplexes are RNA, so they are **in domain** for the RNA-specific comparators — SMRTnet,
GerNA-Bind, SMARTBind — in a way that ROBIN's KRAS *promoter DNA* quadruplex is not. A published
RNA–ligand method run on a DNA target is a category error and is not scored; run on the KRAS
rG4s it is a fair comparison, which is most of the reason the external set exists this early.

Two limits, fixed before anything runs:

- **No external target gets an AUROC, AUPRC or enrichment number.** There are no labels for
  them. On the external targets a comparator is compared by rank agreement with this project's
  model and by the wild-type / G4-disrupted mutant contrast, not by a performance metric.
- **Report each gene by name.** KRAS and MYC appear in this phase's primary table whatever the
  numbers do, including where a method is out of domain or declines to run.

Specification of the external set, with its evidence grades:
[`../phase5b_external_validation/prereg.md`](../phase5b_external_validation/prereg.md).
Scope rule: [`../phase2_ligand_only_baselines/prereg.md`](../phase2_ligand_only_baselines/prereg.md)
Amendment 2.
