# Phase 4b pre-registration — physics-term interaction model

Written and committed **before any Phase 4 or 4b number existed**, 2026-12-21, in the same commit
as [`../phase4_mechanism/prereg.md`](../phase4_mechanism/prereg.md), whose §1 (the shared region
partition and the ElTetrado substitution), §2 (cells, poses, features) and §3 (protocol) this
file inherits unchanged and does not restate.

---

## 0. The question, and the one design decision that matters

**Do physics-based interaction terms predict discrimination better than, or on top of, the
learned model?**

The answer is sought on **pooled (ligand, target) rows** — every docked ligand against every
docked target, labelled with whether it is a hit on that target — because that is the only
framing in which a target-side feature can do any work. 3 quadruplex cells give
218 + 236 + 248 = **702 rows at most**, of which 252 are positives. That is thin and is printed on
the figure.

**The target is represented only through region tags. That is the central design decision and it
is fixed here.** With a handful of targets, a high-dimensional target embedding is a lookup table
of base rates, which is exactly the failure the target-swapping review found in the published
state of the art (`ROBIN_session_context.md` §8). Two controls make that honest and both are
pre-registered below: leave-one-target-out, and the thin-versus-thick comparison.

**This is not a cross-attention model and no attention mechanism is fitted.** Uni-Mol appears
only as rung P3, a frozen control. That restriction is inherited from the session context and is
not revisited here.

**Grouping.** A compound can appear in more than one cell — a CKIT hit may sit in TERRA's non-hit
sample. Splits are `GroupKFold(5)` on **Murcko scaffold**, which keeps every row of one compound
in one fold, so no compound is on both sides of a split.

---

## 1. The four rungs

Fitted on the Phase 2 splits and seeds (scaffold `GroupKFold(5)`, 10 seeds), reported as AUPRC
against the pooled base rate with AUROC beside it.

| Rung | What it is |
|---|---|
| **P1** | L2 logistic regression and a small GBM on the named terms of `../phase4_mechanism/prereg.md` §2.3 |
| **P2** | the same terms with the **region labels scrambled** — features recomputed under a permuted residue→region map, not features shuffled after the fact |
| **P3** | a **frozen Uni-Mol 3D ligand embedding** as the learned-representation control. Ligand-only by construction: it sees no target |
| **P4** | the named terms **plus a learned residual** — named terms concatenated with the frozen ligand representation, same models |

**The number to report is the gap, not the level.** P1 against P4 is how much the named physics
accounts for. P1 against P2 is how much depends on *where* a ligand sits rather than on *how
much* of it touches anything.

**Declared fallback for P3, fixed before it is attempted.** `unimol_tools` needs pretrained
weights from a host this container may not reach. If the weights cannot be fetched, the
learned-representation control becomes **ECFP4 (2048 bits, radius 2)**, the representation Phase 2
found strongest, and it is reported as a declared substitution with the reason, not as Uni-Mol.
Either way P3 is a control and is never described as this project's method.

---

## 2. Leave-one-target-out

Refit P1–P4 holding out one target's rows entirely, three times, one per quadruplex target.
Reported per held-out target with its Phase 4x grade, and KRAS by name.

`[INFERRED]` **Expected outcome, stated before the run:** leave-one-target-out performance drops
to the pooled base rate, i.e. no transfer. The reason is on the record from Phase 1 — dual-
backbone binders have observed/expected 0.80 against a both-margins-preserving null, p = 0.002,
so co-binding across targets is compound promiscuity rather than shared recognition — and
Amendment 2 already carries a **pre-registered prediction of failure** for same-gene
cross-backbone transfer. A null here is the predicted result, not a disappointment, and it is
written that way.

**Three held-out folds is thin and is stated as thin.** It cannot support a claim that
transfer works; it can support the claim that it does not.

---

## 3. Thin versus thick target representation

Same rows, same splits. **Thin** = region tags only, as in §0. **Thick** = region tags plus a
target one-hot.

`[INFERRED]` **Expected, stated before the run:** thick beats thin under the scaffold split and
**collapses under leave-one-target-out**, because a target one-hot cannot be evaluated on a
target it never saw. If that is what happens, it is the in-house demonstration of the
target-swapping failure, measured on this project's own data rather than cited from someone
else's. If thick does **not** beat thin in-sample, that is reported too, and it would mean the
pooled task carries so little signal that even a base-rate lookup table gains nothing.

---

## 4. The 2′-OH ablation — the pre-registered backbone-confound test

Amendment 2's reasoning, unchanged: all 21 non-quadruplex ROBIN targets are RNA, so a fold task
with a DNA quadruplex in its positive class can be solved by preferring DNA rather than
quadruplexes. The 2′-OH contact term is the one chemical difference between an RNA and a DNA
quadruplex, so ablating it measures how much of the discrimination rides on the sugar.

**Procedure.** Drop `hb_2OH` and every other 2′-OH-derived term, refit P1, and report
**separately**: (i) DNA-versus-RNA discrimination and (ii) within-RNA discrimination. Reported
either way.

**A limit of this experiment, stated before it runs rather than after.** Among the cells with a
region claim there are **two DNA quadruplexes and one RNA quadruplex**. A DNA quadruplex has no
2′-OH at all, so `hb_2OH` is **identically zero on two of the three cells** and is therefore a
one-bit indicator of which target a row belongs to. Read naively, ablating it would look like
removing a mechanism when it in fact removes a target label.

Two things are done about that, both fixed now:

1. **Cell 4 (`terra_1csl_vina_s1`, the non-quadruplex RNA target 1CSL) is in the plan for exactly
   this reason.** With it, 2′-OH contacts are present in both an RNA quadruplex and an RNA
   non-quadruplex, so the term is no longer collinear with "is this the quadruplex target".
2. **If cell 4 is not run, the ablation is reported as confounded with target identity** and the
   number is given with that sentence attached, not as a backbone mechanism. Under no outcome is
   this phase allowed to report the 2′-OH ablation as evidence of a sugar-contact mechanism on
   quadruplex cells alone.

`[INFERRED]` **Expected:** removing `hb_2OH` changes pooled discrimination by less than the seed
spread, because the preceding experiments are expected to find little discrimination to remove.
If instead it collapses pooled performance while leaving within-RNA performance intact, that is
Amendment 2's confound **quantified** rather than merely admitted, and it is reported as the
better of the two outcomes for the project — but only with cell 4 present.

---

## 5. What gets written either way

- The rung gaps are reported as gaps with the seed spread on both sides, and a gap smaller than
  the spread is reported as no gap.
- If P2 matches P1, the region partition is not carrying the result, **the mechanism section is
  rewritten**, and Phase 4c does not start on terms that P2 showed to be region-independent.
- If P3 beats P1, a frozen ligand-only embedding has beaten the named physics, and that is
  written plainly as what it is.
- No claim is stated for a receptor barred under `../phase4_mechanism/prereg.md` §1.
- Phase 4c is downstream of the terms this phase fits and **does not start in this thread**.
