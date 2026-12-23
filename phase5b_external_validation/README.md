# Phase 5b — External validation

**Status: part 1 run 2026-12-21** — see [`results.md`](results.md). The two tests `prereg.md`
ranks strongest are specified as scoring compounds with Phase 4b's contact terms, and Phase 4b
does not exist yet, so what has run is the half that needs no target-aware model: the
ROBIN-side transfer prediction, an audit of the mutant control, and the published-ligand test
in full. What was deferred, and why, is in
[`prereg_addendum_2026-12-21.md`](prereg_addendum_2026-12-21.md) §5, committed before the run.

**Question.** Does the model hold on targets and compounds from outside ROBIN?

**The external target set is specified here and used from Phase A onward**, not only in this
phase — Phase A because the RNA-specific comparators can run on it, Phase 3 because it needs
structures, Phases 4 and 4b because the contact logic is what transfers, Phase 5b because that
is where the comparison is reported. Read
[`prereg.md`](prereg.md) before any phase that touches a target outside ROBIN's 15.

What it contains, in short:

- **KRAS** — three characterised 5′ UTR RNA quadruplexes, with CD, melting, imino-proton,
  cation and in-cell evidence, and a published **G4-disrupted mutant control**. No 3D
  structure exists, so they are **grade E1** and that is not waived. They are **two-tetrad**
  folds and do not clear Phase 4x's three-tetrad A1 filter either — stated in `prereg.md`, and
  the reason the external set is admitted on experimental evidence rather than on geometry.
- **MYC** — no RNA quadruplex is known. MYC enters as its promoter DNA quadruplex, ROBIN's
  `MYC_Pu22`. The MYC 5′ UTR's IRES is not a quadruplex and is not substituted for one.
- **What validation on an unlabelled target can be**: never an AUROC or an AUPRC. Three tests
  in descending strength — same-gene cross-backbone transfer, the wild-type / mutant contrast,
  and qualitative agreement with published ligands. The honest wording is *consistent with* or
  *contradicted by*, never *validated against*.

Choose and freeze any addition to this set **before** looking at any number it produces.
