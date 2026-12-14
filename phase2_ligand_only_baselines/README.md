# Phase 2 — Ligand-only baselines

**Status: complete (2026-12-14).**

**Question.** How far does ligand structure alone get you on within-fold discrimination — which
quadruplex a compound prefers — with no target information at all?

**Answer.** Not far, and that is the point. A ranker given only the molecule reaches
**0.672 AUROC** on whether a compound binds any quadruplex, and **0.522 median AUROC** across
the 91 quadruplex pairs on which one it prefers (15 of 91 pairs distinguishable from shuffled
labels; the pre-registered threshold of 0.60 was not met). The gap of **0.150 AUROC** is the
floor Phase 4b's target-aware model has to beat. `[VERIFIED]`

Three things anyone designing a later phase should know:

1. **The within-fold signal that does exist is backbone, not fold.** DNA–RNA pairs run at
   median 0.547, DNA–DNA pairs at **0.461** — at or below chance, 1 of 28 clearing the null
   (p = 1.1 × 10⁻⁶ for the difference). The hard case is exactly where KRAS, MYC_Pu22, BCL2 and
   VEGF sit.
2. **The per-target signal is promiscuity.** Median AUROC 0.533 over all 759 binders, **0.493**
   over the 474 that hit exactly one quadruplex.
3. **Scaffold splitting is not what holds the models back** — a random split buys only
   0.019–0.026 AUROC — and ECFP4, 207 RDKit descriptors and a small 2D GNN all agree within
   0.02, while 3D free-ligand geometry is *worse* than all of them.

Pre-registration in [`prereg.md`](prereg.md), committed before the first fit. Full numbers,
scored expectations and the contradictions in [`results.md`](results.md), which also carries a
one-paragraph summary of Phases 1, 1b and 2. Scripts in `scripts/`, raw cell-level output in
`tables/`, figures in `panels/`.
