# Phase 2 pre-registration — ligand-only baselines

Written before any model was fitted. Committed before the first execution of any script in
`scripts/`. Timestamp of writing: 2026-12-14.

## What this phase settles

Phase 1 established that quadruplexes discriminate and that there are enough discriminating
compounds to model (`[VERIFIED]`, `../phase1_discrimination_gate/results.md`). Phase 2 asks how
much of that discrimination is recoverable **from the ligand alone**, with no information about
which quadruplex is which. The number this phase produces is the floor Phase 4b's target-aware
model has to beat. Phase 2 stops at the ligand: no target features, no structures, no docking.

## Data, fixed before running

- Raw `SMM_Target_Hits.csv` from `github.com/ky66/ROBIN`, cloned fresh. No derived file.
- **14-target primary** (MYCN dropped — screened on 5,756 compounds against 21k–24.5k for the
  rest, `[VERIFIED]` in Phase 1). DNA (8): BCL2, CKIT, KRAS, MTOR, MYB, MYC_Pu22, RB1, VEGF.
  RNA (6): AKTIP, EWSR1, NRAS, TERRA, Zika3PrimeUTR, Zika_NS5.
- Complete-case set: compounds with a non-null call on all 14. Phase 1 reports 19,190 compounds,
  759 with ≥1 G4 hit (`[VERIFIED]`). Both counts are re-confirmed here before use; a mismatch is
  reported rather than worked around.
- Every compound modelled is a library member, so standing rule 4 (applicability domain,
  Tanimoto ≥ 0.4) has nothing to exclude in this phase. It is reported as non-binding here and
  becomes live again in Phase 5b.

## Tasks — three, all rankers

Nothing acts on a yes/no label; a slice of a sorted list gets screened. Reported metrics are
AUROC, AUPRC against the task's own base rate, enrichment factor in the top-ranked 10%, and
compounds-to-screen to recover 10 actives. Never accuracy, never F1.

| id | task | rows | label |
|---|---|---|---|
| **F** | **Fold selectivity (reference).** Does this compound bind any quadruplex? | 19,190 complete-case compounds | 1 = hits ≥1 of the 14 |
| **W-target** | **Within-fold, per target.** Given that a compound binds some quadruplex, does it bind *this* one? | the G4 binders only, 14 tasks | 1 = hits target T |
| **W-pair** | **Within-fold, per pair.** Of two quadruplexes, which does this compound prefer? | per pair, the XOR compounds only, 91 tasks | 1 = hits A not B, 0 = hits B not A |

Task F is the reference, not a result of interest: ligand-only features are built for exactly
this question and it exists to show that the features and the protocol work on a task they
should work on. **The quantity this phase is about is the gap between F and W.** Restricting
W-target and W-pair to compounds that already bind a quadruplex is what makes them within-fold:
the fold-level signal is held constant by construction, so anything left is between-quadruplex.

W-pair is run per pair rather than pooled because all 91 pairs cleared Phase 1's 50-compound
floor with ≥25 in each direction, so pooling is not needed for power. A pooled variant with
pair identity one-hot appended is run as a secondary, reported separately and explicitly as a
model that is handed target identity — the shortcut arXiv 2512.15645 found in GerNA-Bind
(`[VERIFIED]` in §8 of the session context). It is a diagnostic, not a baseline to beat.

## Representations — four

1. **ECFP4** — desalted with `rdMolStandardize.LargestFragmentChooser`, Morgan radius 2,
   2048 bits (standing rule 2).
2. **2D descriptors** — the full RDKit descriptor set on the desalted molecule.
3. **3D ligand geometry** — one ETKDG conformer, MMFF-minimised, RDKit `Descriptors3D`
   (asphericity, eccentricity, inertial shape factor, NPR1/2, PMI1–3, radius of gyration,
   spherocity, plane-of-best-fit) plus heavy-atom count. This is the §1 "3D ligand geometry"
   leg. Feasibility is a budget judgement made in this session; if conformer generation does
   not fit, the leg is cut and the cut is reported, not quietly dropped.
4. **2D GNN** — a graph isomorphism network (PyTorch Geometric) on the molecular graph, under
   100k parameters, same folds and seeds.

The GNN and the 3D leg are **ceiling probes on the same information**, not attempts to win.
Session-context §3 forbids scaling ligand-only models on the same molecular graph and predicts
they tie; representations 1–4 all see that graph, so a tie is the pre-stated expectation and a
win by any of them would falsify that rule. This is the reason to run them once, here, rather
than later.

## Protocol — fixed, applies to every task × representation cell

- `HistGradientBoostingClassifier(early_stopping=True, random_state=s)`, s = 0…9. Mean and
  full range over the 10 seeds; no number from a single fit (standing rule 1). The GNN uses the
  same 10 seeds for initialisation and batch order.
- `GroupKFold(n_splits=5)` grouped on Bemis–Murcko scaffold (standing rule 3). Out-of-fold
  predictions are pooled before the metric is computed, so each metric is over every row once.
- A task cell is **skipped and reported as skipped** if any fold has fewer than 3 positives.
- `OMP_NUM_THREADS` set before sklearn is imported; `n_jobs=1`.

## Controls — reported whichever way they fall

- **Label permutation null.** Labels shuffled within task, protocol otherwise identical,
  10 seeds. Expected AUROC 0.50. A null above 0.55 means the split leaks and the headline
  numbers are void.
- **Scaffold versus random split on Task F.** The difference measures how much of the apparent
  ligand-only performance is scaffold memorisation rather than transferable chemistry. This is
  the experiment on this phase most likely to embarrass us.
- **Promiscuity confound on W-target.** Phase 1 found the pairwise overlap enrichment is
  compound-level promiscuity (`[VERIFIED]`, median O/E 0.93 against a both-margins-preserving
  null). A model could score well on W-target purely by ranking promiscuous compounds high,
  since a compound hitting 10 of 14 hits T by construction. So W-target is also run on the
  **monogamous subset** — binders hitting exactly one quadruplex — where that route is closed.
  If W-target performance collapses on the monogamous subset, the ligand-only signal is
  promiscuity, not preference, and must be reported as such.

## Pre-stated expectations

**E1 — Task F, ECFP4, scaffold split: AUROC 0.70–0.85.** Distinguishing a quadruplex binder
from a non-binder is a fold-level question and core stacking is a ligand property, so the
ligand should carry most of it. Below 0.65 would mean either the features or the protocol is
broken and no W number from this phase would be interpretable. Above 0.90 under a scaffold
split would be surprising and would prompt a leak check before anything is reported.

**E2 — Task W-pair, median AUROC across the 91 pairs: 0.50–0.60.** The session context's
mechanism (§2) says within-fold preference comes from where contacts land on the target, which
the ligand alone cannot express. Near-chance is the expected result.

**E3 — Task W-target, mean AUROC across the 14 targets: 0.55–0.65**, enrichment in the top 10%
below 2×. Higher than W-pair is expected even under the mechanism, because per-target hit sets
differ in promiscuity and in chemotype abundance — which is what the monogamous-subset control
is for.

**E4 — the gap. F − W-pair ≥ 0.15 AUROC, F − W-target ≥ 0.10.** This is the phase's primary
statistic. A gap this size says ligand structure answers the fold question and not the
within-fold question, which is the premise Phase 4b exists to test.

**E5 — representations tie, within 0.03 AUROC of each other on each task.** They see the same
molecular graph. A GNN or 3D-geometry advantage above 0.05 falsifies §3's "no larger ligand-only
models" rule and would have to be reported as such.

## Decision threshold, stated before running

Ligand-only within-fold discrimination is called **present** if the median W-pair AUROC is
**≥ 0.60** and the permutation null is cleared (seed-range minimum above the null's seed-range
maximum) for a **majority** of the 91 pairs. Otherwise it is called **absent or negligible**.

## What each outcome means

- **Absent or negligible (E2–E4 hold).** Ligand structure says whether a compound binds
  quadruplexes and not which quadruplex it prefers. Phase 1's discrimination is therefore not a
  property of the compounds alone, and a model that predicts it has to be told something about
  the target. That is the floor Phase 4b must beat and the justification for building it. It
  does **not** show that contacts outside the core are the mechanism; it only shows that the
  ligand alone is not enough.
- **Present (W-pair ≥ 0.60).** Each quadruplex's binders are a chemically recognisable family,
  so within-fold preference is partly readable off the ligand without knowing the target. This
  weakens the case for a target-aware model — Phase 4b would have a high floor and a narrow
  margin — and the write-up has to say so rather than report the number as a success. It would
  also be the better news for the secondary claim in §2, that library composition decides which
  folds look druggable.
- **Either way, if the scaffold/random-split gap on Task F is large**, the ligand-only
  literature on ROBIN (including the published comparators in §8) is partly measuring scaffold
  memorisation, and every later comparison has to be run on scaffold splits for the same reason.

Both outcomes get the same write-up. No threshold in this file is moved after a result is seen.

---

## Amendment 1 — scope (2026-12-16)

Added after Phase 2 was run and before Phase 3 begins. Nothing above this line is edited; the
original scope declaration stands as the one Phase 2 was run under.

**Decided by the project owner on 2026-12-16**, on the analysis in
[`scope_decision.md`](scope_decision.md).

### What changes

The pre-registered Phase 2 treated all 14 powered quadruplexes as one primary set. Its own
results show the within-fold effect is confined to the RNA subset: **RNA–RNA median pairwise
AUROC 0.567 against DNA–DNA 0.461, Mann–Whitney p = 5.3 × 10⁻⁴**, and RNA–RNA against DNA–RNA
**p = 0.75** — not distinguishable, so the effect is not the model reading the sugar backbone.

From **Phase 3 onward**:

- The **primary set is the 6 RNA quadruplexes**: AKTIP, EWSR1, NRAS, TERRA, Zika3PrimeUTR,
  Zika_NS5. Pillars 1 and 2 are tested there and every headline number comes from there.
- The **8 DNA quadruplexes** (BCL2, CKIT, KRAS, MTOR, MYB, MYC_Pu22, RB1, VEGF) are a
  **secondary stratum**, pre-registered as a generalisation test and as a reported negative
  result. They are never pooled into a headline figure.
- No statistic is reported as a median over backbone-mixed pairs. Any pooled number over the 91
  pairs averages a real effect against a null one; where one is shown it carries both strata
  beside it.

### Task F, re-specified for the primary set

Positives are compounds binding ≥1 RNA quadruplex; negatives are compounds binding none. Both
are drawn from the complete-case set over the 21 non-G4 RNA targets plus the 6 RNA G4s — a
**backbone-matched** fold axis.

This fixes a confound that no earlier prereg declared: **all 21 non-G4 ROBIN targets are RNA**,
so the 14-target Task F runs a backbone-mixed positive class against an all-RNA negative class,
and a compound can score as fold-selective by preferring DNA rather than by preferring
quadruplexes. The 14-target Task F is retained as the secondary.

### What this amendment does not do

- **No published number is withdrawn, recomputed or reinterpreted to suit the new scope.** Every
  Phase 1 and Phase 2 result stands as run, on the set declared at the time.
- **The change is not backdated.** It earns pre-registered status for Phase 3 onward only.
- **The backbone split that motivates it was post hoc.** This file contained no backbone
  stratification before this amendment; `results.md` §3.5 is labelled post hoc, and the
  RNA–RNA/DNA–RNA comparison added on 2026-12-16 carries the same label.
- **The §2 claim is unchanged.** "Discrimination between quadruplexes is governed by contacts
  outside the conserved core" is a claim about the G4 fold, not about RNA. This narrows where it
  is tested, not what it says. §2's lay opening keeps KRAS and MYC, which remain the motivation
  and are now also the sharpest negative result in the work.
