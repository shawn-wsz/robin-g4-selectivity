# Re-run plan for Phases 2, 3 and 4 — written 2026-12-22

**Status: a plan, nothing run.** No measurement in this folder is new. Every number is carried from
a committed phase with its provenance tag, and the four files are pre-registration text waiting to
be moved into the phase folders they belong to.

## Why it exists

Phase 4 and 4b (PR 10) found that the planned mechanism story does not survive: naming the parts of
a quadruplex and counting what a docked ligand touches in each does not predict which compounds
bind, scrambling the region labels costs the model nothing, a frozen ligand fingerprint that never
sees the target beats the 45 named physics terms at 1.401 against 1.069, and receptor identity
alone recovers 1.2817 of the full model's 1.394. Section 8b of
[`../phase4_mechanism/results.md`](../phase4_mechanism/results.md) measured why, and this plan is
built on those measurements rather than on the disappointment.

## The four files

| file | what it holds |
|---|---|
| [`diagnosis_and_plan.md`](diagnosis_and_plan.md) | the three diagnosed causes, the revised Phase 2, 3 and 4 designs, each change's threshold and failure branch, and §6 on where the ROBIN labels bound the result |
| [`model_and_prior_art.md`](model_and_prior_art.md) | the proposed model in three layers, and what can be adapted from protein–ligand scoring, nucleic-acid potentials, RNA graph models and interpretable model classes |
| [`chemistry_workstream.md`](chemistry_workstream.md) | the per-compound arm: strata declared by rule, the four published anchors, and what a per-compound examination of ROBIN hits can and cannot establish |
| [`local_run.md`](local_run.md) | hardware, software and versions, the job list in priority order with runtimes, and what each tier of compute buys |

## The two constraints it is written under

**Phase 4b prereg §5 is in force.** P2 matched and exceeded P1, so Phase 4c may not be built on the
named region terms. This plan removes the region partition rather than refining it.

**It is not a search for a configuration that passes the gate.** Each change names the measured
cause it addresses, and §6 of `diagnosis_and_plan.md` names the two changes that would raise a
number without addressing a cause and are therefore left out.

## The shortest version

The 45 named terms failed because they were extensive quantities — so they encoded molecule size,
which the ligand-only baseline already had — pooled into four buckets whose split is a property of
the receptor rather than of the compound. The fix is intensive, atom-pair-resolved, region-free
features standardised within receptor, on poses from receptor ensembles rather than single rigid
structures, fitted with a model class that yields one readable curve per term, with the decisive
threshold set under leave-one-target-out rather than cross-validation.

The aromaticity and planarity question belongs in **Phase 2**, not Phase 4, because it is a ligand
property and the fold axis is the only axis with an effect. It is specified so that size is the
floor it has to clear, and the prediction recorded in advance is that ROBIN's quadruplex binders
come out **smaller and more flexible rather than flatter and more aromatic**, which would mean the
compounds this screen calls quadruplex binders are chemically unlike the published G-quadruplex
ligand class.

The mechanism headline is kept and its subject moves from *where on the target* to *what kind of
molecule*, because the labels have no site resolution and never will.

## Where this goes when it runs

Each file's pre-registration text is copied into the phase folder it governs, as a dated amendment
below the untouched original, following the practice shawnwang confirmed on 2026-12-21 for Phase 3's
section C.2.4. Nothing here edits an existing `prereg.md`.
