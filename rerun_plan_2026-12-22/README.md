# The tool to build, and the three weeks to build it

> **Superseded on scope and ordering by [`plan_v5.md`](plan_v5.md)**, supplied by shawnwang on
> 2026-12-22 once background compute stopped being a constraint. Plan v5 orders the work by what
> blocks what rather than by calendar, restores the items that had been cut for cost, and keeps
> only the items cut for *validity* as dead. **Where this page and plan v5 differ, v5 governs.**
> Three corrections to v5, established here and carried into the run:
> its §8 asks whether the "1.04 within the RNA quadruplex" figure is a lift — it is, an AUPRC lift
> over a 0.3952 base rate on n = 248, not an AUROC [VERIFIED,
> `../phase4b_physics_interaction_model/results.md`]; its §4 treats G4LDB as unverified, when
> G4-QuadScreen was built from it over hTel, cMYC, KRAS, cKIT1 and cKIT2, so the dataset exists and
> the live risk is instead that its endpoint is stabilisation by FRET or melting rather than the
> SMM binding readout, making §4 cross-assay as well as cross-dataset; and its §7 attributes the
> atom-pair cut to an inverted signal, when the inversion was TERRA's docking *score* and the
> contact features failed for the separate measured reasons in §1 of
> [`diagnosis_and_plan.md`](diagnosis_and_plan.md).

Revised 2026-12-22 after review. The earlier version of this plan was too long and put the
receptor arm on the critical path. This is the decision, and the four files below are the detail
behind it.

---

## 1. The fact that decides what to build

It is already in a committed table, and it had not been read as a result.

On the backbone-matched primary fold task, **207 named RDKit descriptors match ECFP4**:
AUROC 0.6653 over seeds 0.6358–0.6837 against 0.6744 over 0.6595–0.6896, a difference of 0.009
inside overlapping seed ranges [VERIFIED, `../phase2_ligand_only_baselines/tables/phase2_fold_primary_cells.csv`].
On the larger declared variant the fingerprint is genuinely ahead, at lift 3.486 against 2.607
[VERIFIED], and both are reported.

**On the axis this project leads with, interpretability costs nothing.** That is the licence to
build a named-term model rather than a black box, and it is a direct answer to a field whose
published methods — GerNA-Bind, SMRTnet, 3DICE — all rest on learned representations. No new
compute was needed to establish it.

## 2. The tool

**An interpretable model of G-quadruplex *fold* selectivity, built from named physical terms, and
shipped with the target-identity audit the field does not run.**

It answers three things in order.

**Mechanism.** Which physical property of a compound decides whether it binds a quadruplex rather
than another structured RNA, reported as one curve per property rather than one coefficient or an
attribution bar. Fitted as an explainable boosting machine, which is an additive model of per-term
shape functions and is interpretable by construction.

**Honesty.** The same model under target swapping and leave-one-target-out, printed beside the
published state of the art's collapse on this screen: GerNA-Bind reports AUROC 0.967 on ROBIN and
0.728 ± 0.037 once targets are swapped between compound pairs, with ROBIN AuPRC falling from 0.232
to 0.105 ± 0.003 [INHERITED, arXiv 2512.15645].

**Bound.** Within-fold discrimination is not recoverable from this screen — 0.522 median across 91
pairs, 0.493 over monogamous binders, 1.04 within the RNA quadruplex alone [VERIFIED] — measured
against a promiscuity-controlled null, with the label reason stated: one threshold, no site
resolution, and three published G4 ligands in the library called non-hits.

### Why fold selectivity is the valuable axis, not a consolation

The problem that killed quadruplex ligands in the clinic was that they bound everything. Telling
"binds a quadruplex" from "binds any structured RNA" is that problem, and it is the one this
screen can answer. Telling one quadruplex from another is the second-order problem, and the
measured answer is that this assay cannot see it. Reporting the second as a bounded negative,
with the null that shows it, is a contribution rather than a shortfall, because the field's own
papers claim specificity prediction without ever measuring that bound.

### Why the ROBIN labels are the asset and not the handicap

GerNA-Bind, SMRTnet, NucleoDock and RNAmigos2's in-vitro validation all run on ROBIN. It is the
field's shared substrate, not this project's bad luck. What this project has measured about it,
and none of those papers report: three published G4 ligands in the library called non-hits on
every quadruplex they were screened against, no site resolution in the assay, and a
target-identity leak worth 1.2817 of a 1.394 pooled result [VERIFIED].

So the framing is not that the accuracy is higher despite a poor dataset. It is that **the state of
the art reports 0.967 on this screen and 0.728 once target identity is taken away, and this model
reports a number that does not move.** A model at 0.65 that survives the swap stands above one at
0.967 that does not.

## 3. What the docking result was, and where it goes

It was not a compute failure, and the committed numbers say so. Ten times the search moved CKIT
from AUROC 0.4501 to 0.4862 against a bar of 0.6286 [VERIFIED], so search depth accounts for about
0.036 of a gap near 0.18. Three results are not search depth at all: TERRA ranked hits *below*
non-hits at p = 0.0010 over 2,000 shuffles, heavy-atom count reproduced CKIT's docking AUROC to
four decimal places, and the non-quadruplex decoy receptor beat the real one on three of five
rDock pairs [VERIFIED]. More cores do not flip a sign or beat a decoy.

One part of that criticism does land. The receptor was modelled rigid, which is a modelling choice
rather than a compute limit, and it is the one receptor-side item worth any of the remaining month
— as a single overnight re-dock on the one cell that passed, and only if week 1 leaves room.

The docking and region-partition work stays on the board as the failure-modes panel and in the
report, where a well-validated negative with five independent checks is worth more than another
positive number. It comes off the critical path.

## 3b. On data limitation, augmentation, and the label the project never used

Raised 2026-12-22, after a mentor suggested data augmentation.

**Sample size is not the cap.** The complete-case set is 19,190 compounds with 759 quadruplex
hits, and the sign that volume is not the constraint is that ECFP4, 207 named descriptors and a
31.8k-parameter graph network all land within 0.02 AUROC of one another [VERIFIED, Phase 2]. If
rows were the limit, the high-capacity model would be the one hurt and the low-capacity one would
lead; they tie instead, which is a signal ceiling. Augmentation also has no purchase here
specifically, because SMILES enumeration helps sequence models and none of these is one, and there
is no unlabelled pool to exploit since ROBIN screened the whole library.

**Label resolution is the cap, and part of it was self-inflicted.** ROBIN ships a continuous
Z-score for every compound against every target, in `SMM_full_results/SMM_Zscore_CV.csv`: 36
`<target>_Z_final` columns over 24,572 rows, all 15 quadruplex targets present, 337,458 quadruplex
measurements with 13,000 to 15,600 distinct values per target [VERIFIED, `scope_zscore_check.py`].
Every phase so far trained on a binary threshold applied to that. Using the Z directly is not
augmentation and invents nothing — it is the measurement the screen actually reported.

It matters most on the axis that has been stuck. Within-fold discrimination is currently a
discordant-pair *binary*, which throws away every compound that is a non-hit on both targets and
leaves 94 to 222 usable compounds per RNA–RNA pair [VERIFIED, Phase 2]. On the Z scale the target
becomes ΔZ for every compound screened against both, which is thousands per pair. Whether that
signal survives the assay's noise is unknown and is the pre-registered question, not an assumption.

**The first thing de-thresholding bought was a negative, and it is worth a panel.** The obvious
objection to Phase 5b — that the three published G4 ligands were threshold casualties — is false.
Against a pooled quadruplex median of −0.034 and a 99th percentile of 2.54, berberine's best target
is Z = 0.32 (84th percentile) and its KRAS value is the library median; CX-5461's best is 1.30
(97th) with everything else at or below the 70th; and mitoxantrone sits in the **bottom decile on
ten of its eleven targets**, four of them in the bottom 1 % [VERIFIED, `scope_zscore_anchors.csv`].
These are not near misses. On the continuous measurement the published ligands are unremarkable,
which closes that objection with a number rather than an argument. Mitoxantrone reading as
depleted almost everywhere is also flagged as a probable assay artefact in a deeply coloured
compound, and goes in the limitations.

**The counterfactual probe** is the other half of the question, and it is a probe of the model
rather than evidence about reality. Matched variants of real hits that break planarity while
holding heavy-atom count constant, scored by the fitted model to test whether its planarity curve
responds in the direction the mechanism claims. Three constraints: every variant is checked against
the project's 0.4 Tanimoto applicability gate before its prediction is read, the probe runs in both
directions rather than only breaking hits, and the write-up says it produces predictions and not
measurements, for which published ligand series with measured affinities are the only source.

## 4. Three weeks, three items

**Week 1 — the model. The only part that must happen.**
Refit the existing descriptor block as an explainable boosting machine so the per-term curves
exist, fitting on the 19,035-row variant and checking on the 438-row backbone-matched primary.
Add intensive shape and planarity terms with heavy-atom count as the floor they must clear. Run
the four controls: target swap, leave-one-target-out, receptor one-hot, and size-only. One
optional bet, pre-registered with its own threshold: GFN2-xTB electronic descriptors for the
quantities that govern π-stacking, which is an overnight job locally. The bet is declared a bet
because the existing 12-term 3D geometry block already underperformed the 2D descriptors at 0.597
against 0.6653 [VERIFIED], so 3D is not assumed to help.

Two items from §3b join the same week, both cheap. **Refit on the continuous Z** rather than the
binary hit, as a ranking target on the fold axis and as ΔZ on the within-fold axis, with the
binary fit kept beside it so the comparison is visible; the threshold is that Z must beat the
binary by more than the seed spread, and the failure branch is that the thresholding was costing
nothing and the binary stands. And the **counterfactual planarity probe**, run after the model is
fitted and reported as a probe of the model.

**Week 2 — the comparison.** GerNA-Bind and SMRTnet on the same compounds and the same scaffold
splits, each turned from a binding predictor into a preference predictor by scoring both members
of a pair and taking the difference, with both methods reported under target swap. Go or no-go on
day 7: if GerNA-Bind will not install in time, fall back to its published numbers and the published
swap re-benchmark, which costs no days and is citable.

**Week 3 — the board and the report.** Three negatives written as what they are.

**Cut:** receptor ensembles beyond the single overnight re-dock, molecular dynamics, further
docking cells, Phase 4c, and the atom-pair interaction model. Each was defensible and none of them
fits in a month.

## 5. The detail behind this

| file | holds |
|---|---|
| [`diagnosis_and_plan.md`](diagnosis_and_plan.md) | why the 45 terms failed, the three measured causes, and §6 on where the labels bound every claim |
| [`model_and_prior_art.md`](model_and_prior_art.md) | what transfers from RNAmigos2, the scoring-function critique literature and the G4 tools, and G4-QuadScreen's endpoint |
| [`chemistry_workstream.md`](chemistry_workstream.md) | the per-compound arm, strata declared by rule before labels are read |
| [`local_run.md`](local_run.md) | hardware, software and versions, runtimes, compute tiers |

Those four describe a larger programme than three weeks allows. Read them for the reasoning and
the pre-registered thresholds; take the scope from this page.
