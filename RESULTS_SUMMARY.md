# Results across every phase

Written 2026-12-24, after the plan v5 overnight run landed on `main`. This file collects what the
project has established, phase by phase, and states the negative results and the lost bets at the
same weight as the wins.

**How the numbers in this file were checked.** Every figure quoted here was read back out of the
committed table or JSON file named beside it, and the derived ones — means, paired differences,
win counts, Wilson and bootstrap intervals, Mann–Whitney tests, counts of rows meeting a
condition — were recomputed from those committed tables on 2026-12-24 rather than copied from the
prose of an earlier summary. That matters because several earlier write-ups had drifted: §13 lists
five places where a committed table and the prose above it disagree, and in each case the number
here is the table's. A figure taken from a publication is tagged `[INHERITED]` and a figure
reasoned to rather than computed is tagged `[INFERRED]`, per README rule 1.

**Two items in this file are not finished work and are marked as such**: the structure-generation
item needs a person at a browser (§8.5), and the applicability-domain derivation in the top-level
README cites no literature source for its rules (§14).

---

## 1. Where the project stands

The project has a measured, reproducible, interpretable model of **fold selectivity** — whether a
compound binds a G-quadruplex rather than another RNA structure — and a set of controls showing
that the same approach does **not** recover which quadruplex a compound prefers, that docking
scores do not rank these labels, and that naming the parts of a quadruplex and counting contacts
in each carries no predictive information.

The strongest single number is **AUROC 0.6969 ± 0.0105 over 30 scaffold partitions** on the
backbone-matched primary fold cell, from a feature block chosen inside the cross-validation loop
rather than after the fact `[VERIFIED` — `rerun_2026-12-23/tables/j1_block_selection.csv]`. The
price of that selection is measured rather than assumed, at 0.0067 AUROC (§8.2). The model behind
it is an explainable boosting machine over 207 named RDKit descriptors plus 17 size-normalised
shape terms, so the result comes with readable single-feature curves rather than only a score.

The honest frame is that the project's accuracy numbers are modest and its contribution is the
audit around them. Fold selectivity sits near 0.70 AUROC, within-fold discrimination sits at
chance, and the three published G-quadruplex ligands that are in the screening library are called
non-hits by the labels every model here trains on. What the project has that the field's published
models do not is a target-identity control, a decoy-receptor benchmark, a measured selection
penalty, and a set of pre-registered predictions that were allowed to fail and did.

---

## 2. The data, and what the labels can carry

The ROBIN small-molecule microarray screen is public, MIT-licensed and cited to Yazdani et al.
2022 `[INHERITED]`, and nothing derived from it is committed to `data/`.

MYCN was screened on only **5,756** compounds against 21,000 to 24,500 for the other targets, so it
alone caps the complete-case set; dropping it leaves **19,190 compounds and 759 G-quadruplex
binders** `[VERIFIED` — `phase1_discrimination_gate/tables/phase1_summary_noMYCN.json]`. The
14-target run is therefore the powered primary analysis, and the full library holds 24,572
compounds.

Three facts bound every claim that treats a ROBIN call as ground truth.

- **Three published G-quadruplex ligands are in the library and the screen calls all three
  non-hits on every quadruplex it tested them against**: berberine (NCGC00016526-11), mitoxantrone
  (NCGC00015693-08) and CX-5461 (NCGC00346627-01), each screened on 11 of the 15 G-quadruplex
  targets with 0 hits, KRAS and MYC_Pu22 explicitly included `[VERIFIED` —
  `phase5b_external_validation/results.md` §4, reproduced from the committed ligand table`]`. A
  non-hit in a single-threshold microarray format is not evidence of non-binding, although the
  labels the models train on do not recover these three.
- **The continuous measurement the labels threshold has a data-quality floor**: 607 of the 2,621
  measurements with `Z_final ≥ 3` (**23.2 %**) are single-replicate artefacts at a coefficient of
  variation above 130 `[VERIFIED` — recorded at `rerun_2026-12-23/prereg_s0_deltaZ.md` line 33`]`.
- **8 of the 15 declared quadruplex constructs clear an intramolecular four-tract, G≥3 minimum**
  (AKTIP, BCL2, CKIT, KRAS, MTOR, MYC_Pu22, NRAS, VEGF), and 7 do not, with MYB and Zika_NS5 also
  falling below the G4Hunter threshold of 1.2 `[VERIFIED` —
  `phase4x_binding_site_verification/tables/phase4x_summary.json]`. Four non-quadruplex targets
  (BCL_XL, BCL_XL_SS, Glutamine_RS, HBV) carry four G≥2 tracts, while the highest G4Hunter score
  among the non-quadruplex set is 0.444, so the negative class is not accidentally full of
  quadruplexes.

---

## 3. Phase 1 and 1b — the discrimination gate

**The gate passed.** All 91 target pairs clear the pre-registered floor of 50 discriminating
compounds with at least 25 in each direction; the median smaller direction is 55 and the minimum is
25 `[VERIFIED` — `phase1_summary_noMYCN.json]`.

**The apparent co-binding enrichment is compound-level promiscuity rather than shared
recognition.** Median pairwise observed-over-expected overlap is **32.62** against marginal
independence and **0.93197** against a curveball null that preserves both margins, with 54 of 91
pairs at q < 0.05 `[VERIFIED` — `phase1_summary_noMYCN.json`,
`phase1_curveball_summary_noMYCN.json]`. The median pairwise Jaccard index is 0.10656 and a binder
hits 1.947 targets on average. The 32.62 figure never appears in this project without 0.93 beside
it.

**The DNA/RNA backbone separates binders more than any target pair does.** Dual-backbone binders
come out at 163 observed against a null mean of 203.75, O/E **0.80**, p = 0.001998 `[VERIFIED` —
`phase1_backbone_summary_noMYCN.json]`. Fold-level structure survives with the backbone held
fixed: **17 of 43** within-backbone pairs reach q < 0.05 under a block-restricted curveball null
(13 DNA–DNA, 4 RNA–RNA), at a median O/E of 1.0430 across the range 0.3577 to 3.2066. Those 17
pairs are the one residual signal the project has never explained.

**Off-target binding is 13× rarer than quadruplex binding and selectivity is the rule.** Across 996
binders the mean off-target rate is 0.04834 against 0.003671, 62.35 % have zero non-quadruplex
hits, the median fold-selectivity margin is +0.0714 and is positive for 90.16 % of binders, and the
Gini coefficient over targets is 0.6905 against 0.6215 `[VERIFIED` —
`phase1b_cross_fold_offtargets/tables/phase1b_summary.json]`. Promiscuity and off-target rate
correlate at Spearman −0.26298, so a compound that hits many quadruplexes is not thereby a
nonspecific binder.

---

## 4. Phase 2 — how far ligand structure alone gets you

Protocol throughout: `GroupKFold(5)` on Bemis–Murcko scaffold, out-of-fold pooled predictions, and
four ligand-only representations given no target information.

**Ligand structure answers the fold question and not the within-fold one.** On the secondary,
backbone-mixed fold task, ECFP4 reaches AUROC **0.6723** with AUPRC 0.1101 against a 0.0396 base
rate, a lift of **2.7847** and 3.1292× top-decile enrichment, against a permuted control at 0.5010
`[VERIFIED` — `phase2_ligand_only_baselines/tables/phase2_task_summary.csv]`. The median within-fold
pairwise AUROC over the 91 pairs is **0.5220** and the median per-target AUROC is 0.5328, so the gap
between the two axes is **0.1503** (pairwise) and 0.1395 (per target).

**The within-fold signal that exists is promiscuity rather than preference.** Per-target AUROC falls
from 0.5328 across all 759 binders to **0.4927** across the 474 monogamous ones `[VERIFIED` —
`phase2_target_auroc.csv]`, and only **15 of 91** pairs clear their own permuted null (1 DNA–DNA, 5
RNA–RNA, 9 DNA–RNA), while 35 of 91 (38 %) sit below 0.5 outright, across a range of 0.3297 to
0.7086 `[VERIFIED` — `phase2_pair_auroc.csv]`. Because the permuted series has a median lift of
1.012, being above a lift of 1.0 is not evidence, and the count that matters stays 15 of 91.

**What within-fold signal the ligand carries sits among the RNA quadruplexes.** Stratum medians are
RNA–RNA 0.5674, DNA–RNA 0.5466 and DNA–DNA **0.4607**, with DNA–DNA against the rest at
Mann–Whitney U = 330, one-sided p = 1.056 × 10⁻⁶, and RNA–RNA against DNA–DNA at two-sided
p = 5.288 × 10⁻⁴ `[VERIFIED` — recomputed from `phase2_pair_auroc.csv]`. RNA–RNA and DNA–RNA do not
separate from each other (p = 0.753), and RNA–RNA sits 0.0715 above its own permuted median.
RNA–RNA pairs share a backbone, so this is not backbone detection. Phase 2's original prereg
contains no backbone stratification, so every DNA/RNA comparison in Phase 2 is post hoc and is
labelled that way.

**The backbone-matched primary fold cell has the same power and a much higher base rate.** On n = 438
with 143 positives and a base rate of 0.3265, ECFP4 gives AUROC **0.6744** with AUPRC 0.4739, a lift
of **1.4514** and top-decile precision 0.5204 `[VERIFIED` — `phase2_fold_primary_cells.csv]`. The
2.78× and the 1.45× are the same model on two different base rates, which is why this project never
quotes an AUPRC without its base rate.

**Four representations agree, so the ceiling is the data rather than the model.** ECFP4 0.6723, 207
RDKit descriptors 0.6610, a 31.8k-parameter GINE graph network 0.6673 and a 12-term 3D free-ligand
geometry block 0.5554 `[VERIFIED` — `phase2_task_summary.csv]`. The scaffold split costs 0.0192 to
0.0263 AUROC against a random split, so the low numbers are not a split artefact. Both
pre-registered expectations on this phase — fold AUROC 0.70 to 0.85, and a within-fold median at or
above 0.60 — **failed low**, and are reported as failures.

---

## 5. Phase 4x — the binding-site evidence gate

Phase 4x grades, per target, the independent evidence that the construct folds and that the ligand
class engages the tetrad, because a docking program returns a quadruplex pose for nearly anything.

**8 of 20 graded rows reach E2 or better** (CKIT at E3; TERRA, NRAS, VEGF, KRAS, BCL2, MYC_Pu22 and
MYB at E2), which is 2 of the 6 RNA primary targets and 6 of the 9 DNA secondary targets, while all
five external KRAS rows sit at E1 and MTOR, RB1 and AKTIP sit at E0 `[VERIFIED` —
`phase4x_binding_site_verification/tables/phase4x_a2_grades.csv]`. The structural arm is therefore
not forced to be a single-target case study.

The targets do not share compositional idiosyncrasies that could leak: the maximum pairwise 6-mer
Jaccard between constructs is 0.2857 (EWSR1 and MTOR) at a median of 0.0294, hit-rate medians are
0.497 % for quadruplex targets against 0.450 % for non-quadruplex ones, and every correlation in
audit A3 is |ρ| < 0.25 and non-significant `[VERIFIED` — `phase4x_summary.json]`. Audit A4 has never
been run (§14).

---

## 6. Phase 3 — docking

**The pre-registered docking gate failed.** On the AutoDock Vina arm all 8 scored cells fail, and on
the TERRA cells the docking score ranks the screen's hits **below** its non-hits, at AUROC 0.3337 to
0.3900 with a two-sided permutation p = 0.0010 (0.0040 on 3IBK) `[VERIFIED` —
`phase3_structures_docking/tables/phase3_gate.csv`, `phase3_score_validation.csv]`. On CKIT/2O3M the
docking AUROC is 0.5407 and heavy-atom count alone is **also 0.5407**, identical to four decimal
places `[VERIFIED` — `phase3_property_baselines.csv]`, and on TERRA a rotatable-bond count reaches
0.5566 where every docking score sits below 0.40.

**One of five distinct cells passes on the rDock arm, and it is the KRAS mutant.** The rDock gate
table holds 10 rows, 7 gate cells and 3 decoy controls, and `gate = PASS` appears only on the two
KRAS/6T2G seeds, at AUROC 0.6125 (bootstrap CI 0.5374 to 0.6879) and 0.5867, across a lift range of
0.9601 to 1.3670 `[VERIFIED` — `phase3_rdock_gate.csv]`. The real-versus-decoy gap on that cell is
0.0948 (6T2G 0.6125 against 1CSL 0.5177), and
`gap_exceeds_both_ci_widths` reads **no** on all five rows `[VERIFIED` — `phase3_rdock_decoy.csv]`,
so even the passing cell does not separate from its own control by more than the controls' noise.
The two scoring arms agree only weakly, at a maximum ρ(rDock, Vina) of 0.4718 and negative on CKIT
(−0.1718) `[VERIFIED` — `phase3_rdock_agreement.csv]`.

**Pose geometry partly survives, which is what licensed Phase 4 to use contact geometry and barred
it from using docked scores.** Redocking places 47 of 48 poses in the same region as the deposited
ligand and 12 of 48 under 2 Å, and on 7X8M the berberine pose comes back at roughly 0.6 Å on 5 of 6
runs `[VERIFIED` — `phase3_redock_rmsd.csv]`. Pose stability on CKIT nonetheless agrees with its own
null (0.6743 against a null median of 0.6789, p = 0.788) `[VERIFIED` — `phase3_pose_stability.csv]`.

**The physical reason the scores fail is measured, not assumed.** A blind cavity probe finds **no
cavity at all** on 2M18, 3IBK, 7X8M, 2QWY, 3Q50 and 4PLX, while the non-quadruplex control 1CSL has
a 1031.25 Å³ cavity, larger than five of the six docked quadruplex receptors `[VERIFIED` —
`phase3_rdock_cavity_probe.csv]`. Vina-family functions reward burial, so with no pocket the score
collapses toward a size term.

---

## 7. Phase 4 and 4b — the mechanism arm

**Naming the parts of a quadruplex and counting what a docked ligand touches in each does not
predict which compounds bind, and scrambling those names costs the model nothing.** Averaged over
cells, the region-label permutation control scores **at or above the observed model on 4 of the 5
structural feature blocks**, the exception being core-only `[VERIFIED` — recomputed from
`phase4_mechanism/tables/phase4_cells.csv`, 324 rows]`. The worst case is CKIT/2O3M with ligand plus
structure features, where the observed lift is 1.1754 and the permuted mean is **1.4084**, so
scrambling helps. The cell that looks like the phase's best result, KRAS/7X8M `structure_all` under
logistic regression at lift 1.419 and AUROC 0.6161, has a permuted null of **1.5194**, which makes
it a contact-count effect.

Supporting measurements point the same way. Hits and non-hits occupy the same regions, with the
largest gap at +10.3 pp (3IBK flank, 0.3367 against 0.2333) and the 7X8M terminal tetrad at 94.19 %
for hits against 94.00 % for non-hits, a difference of 0.19 pp `[VERIFIED` —
`phase4_occupancy.csv]`. Loop-contact fraction against the measured Z-score gives |ρ| ≤ 0.0217 on
all four cells `[VERIFIED` — `phase4_loopfrac_vs_z.csv]`.

**Phase 4b's rungs put the ligand side ahead of the physics side.** On 702 pooled rows with 252
positives at a base rate of 0.3590: 45 named physics terms give lift 1.0695 and AUROC 0.5362, the
same terms with regions scrambled give **1.1285 / 0.5662**, a frozen ECFP4 fingerprint that never
sees the target gives **1.4005 / 0.6505**, named terms plus a learned residual give 1.3593 / 0.6426,
and adding a target one-hot to the named terms gives 1.0704 / 0.5368 `[VERIFIED` —
`phase4b_physics_interaction_model/tables/phase4b_rungs.csv]`.

**The control that reframes the whole pooled result: receptor identity alone, as a one-hot, gives
lift 1.2817 and AUROC 0.6520 against 1.3942 and 0.6611 for all 45 named terms** on 950 rows with 262
positives at a base rate of 0.2758 `[VERIFIED` — `phase4b_rungs.csv]`. Most of the pooled signal is
a base-rate lookup over receptors.

Two pre-registered predictions were scored. Leave-one-target-out transfer of the named terms
**failed as predicted** (1.0 to 1.1 across folds) while the target-blind fingerprint transferred
*better* than it cross-validated (1.68 to 1.93). The prediction that adding a target one-hot would
help was **contradicted**: thick equals thin to four decimal places on all three held-out folds,
because with the held-out target's one-hot held constant the tree never splits on it. The 2′-OH
ablation moved nothing, including a backbone read-out at AUROC 1.000 with and without the ribose
terms, which the prereg had named in advance as a collinearity limit.

Phase 4b's prereg §5, written before the run, states that if the scrambled rung matches or beats the
named rung then Phase 4c may not be built on those terms. It did, so that constraint is in force and
Phase 4c has not been built.

---

## 8. Plan v5 — the overnight re-run of 2026-12-23

82 files in `rerun_2026-12-23/`, all on `main` since 2026-12-24.

### 8.1 Item §0 — de-thresholding the label

**The bet that the continuous Z-score would open up the label was declared in advance and lost.**
Replacing the binary label with a fold-axis ΔZ ranker loses **0.0940 AUROC (sd 0.0312)** on the
primary cell and 0.0896, 0.1763 and 0.1532 on the other three fold-axis arms `[VERIFIED` —
`rerun_2026-12-23/tables/s0_deltaZ_cells.csv`, 729 cells]`. Sensitivity arms lose less and still
lose: a mean-difference target loses 0.0182, a ranked target 0.0250 and a raw-Z target 0.0889. On
the within-fold axis the ΔZ formulation is ahead in direction on all three strata (RNA–RNA +0.0202,
DNA–RNA +0.0476, DNA–DNA +0.0458) and **none clears its own bar** (0.0576, 0.0898, 0.1083), while
ΔZ leads on 61 of 91 pairs. The reason is that `max` is an extreme-value statistic: its standard
deviation among label-negatives is 1.682 against 0.352 for the mean difference.

**One number from this item needs a caveat wherever it appears.** The ΔZ ranker scored directly
against the binary label reaches AUROC **0.9004**, and that label is itself defined as
`Z_final ≥ 3 AND CV_treated ≤ 130` on the same measurement, so the figure largely restates how the
label was built rather than measuring predictive skill. It sits roughly 25 points above everything
else in the run for that reason, and it is not presented as performance. The 0.9004 and 0.8157
figures, and the 1.682 and 0.352 standard deviations, appear only in the prose of
`rerun_2026-12-23/README.md` and `results_s0_deltaZ.md`; no committed cell carries them, so they
are `[INHERITED]` from that run's own logs rather than `[VERIFIED]` here.

### 8.2 Item §1 — the spine, and the project's central claim

**207 named RDKit descriptors beat 2048 ECFP4 fingerprint bits on the primary fold cell, with the
model held fixed, by +0.0420 on 30 of 30 partitions**, and beat the 17 intensive shape terms by
+0.0636, also 30 of 30 `[INHERITED` — `rerun_2026-12-23/README.md`, recorded from the split-out run;
the committed spine table carries the block means below`]`. The block effect is −0.042 and the model
effect +0.018, so the two were originally confounded: `s1_spine.py` line 117 reads
`model = "ebm" if block not in ("ecfp",) else "hgb"`, which fits the fingerprint block with the
boosting machine and everything else with the explainable one. Splitting them is what made the
interpretability claim defensible, because interpretability then costs nothing on this task.

Block means over 10 partitions, population sd, reproduce exactly `[VERIFIED` —
`s1_spine_cells.csv`, 110 rows]`:

| block | F-RNA-primary | F-RNA-vs-silent |
|---|---|---|
| intensive (17 shape terms) | 0.7014 ± 0.0081 | 0.6281 ± 0.0050 |
| desc207 + intensive | 0.6890 ± 0.0127 | **0.7073 ± 0.0054** |
| desc207 | 0.6782 ± 0.0129 | 0.7062 ± 0.0060 |
| ecfp (HistGradientBoosting) | 0.6558 ± 0.0122 | 0.6973 ± 0.0053 |
| size_only | 0.4161 ± 0.0315 | 0.5249 ± 0.0127 |
| permuted control | 0.4732 | 0.4832 |

Paired per-partition differences matter more than the error bars: desc207 + intensive beats desc207
by +0.0108 (sd 0.0027) leading 10 of 10 on the primary cell and by +0.0011 leading 7 of 10 on the
variant, and both beat a size-only block by +0.2730 and +0.1824 at 10 of 10.

**The selection penalty is measured rather than assumed.** Nesting the choice of feature block
inside the cross-validation loop gives **0.6969 ± 0.0105** against 0.7037 for the hindsight-best
block and 0.7040 for a per-partition oracle, so **selection is worth 0.0067**, and the nested
choice still beats the pre-specified desc207 block by +0.0148 on 27 of 30 partitions `[VERIFIED` —
`j1_block_selection.csv`, 150 rows]`. The penalty is small because the inner loop picks one of the
two shape-bearing blocks in **147 of 150** folds (intensive 108, desc207 + intensive 39). 0.6969 is
the number this project leads with, because it needs no footnote about how many blocks were tried.

**Planarity is a readable curve rather than a coefficient.** The plane-of-best-fit term `pbf` ranks
**5 of 224** by EBM importance at 0.08413, its shape function is monotone at Spearman −0.923 over
1,022 points spanning 0.000 to 1.597 Å, non-increasing across 85 % of its range, and it crosses zero
at **0.758 Å** — flatter than that raises the predicted probability, by +0.0897 at zero, and more
three-dimensional lowers it, by −0.0481 at the top `[VERIFIED` — `s1_ebm_term_importance.csv`,
`s1_ebm_curves.csv]`. **7 of the 17 intensive terms land in the top 50 of 224 against 3.8 expected
by chance**, and one of them, `rotb_per_heavy`, disagrees with the planarity story and is reported
as disagreeing.

**Receptor identity beats compound structure on the pooled task, again.** On 114,192 rows
(19,032 compounds × 6 targets) with 884 positives at a base rate of 0.0077, ECFP4 plus a receptor
one-hot gives AUROC 0.7026 ± 0.0050, ECFP4 alone 0.6914 ± 0.0051 and the one-hot alone
0.5791 ± 0.0027, with every paired comparison at 5 of 5 partitions `[VERIFIED` —
`s1_receptor_onehot_cells.csv]`. Leave-one-target-out holds up across six held-out targets, from
TERRA at 0.6913 down to NRAS at 0.5928 `[VERIFIED` — `s1_loto.csv]`.

### 8.3 Item §2 — xTB electronic descriptors

**One pre-registered bar passed and the one that mattered failed.** GFN2-xTB electronic descriptors
beat the 3D geometry block by **+0.0602 (sd 0.0126, 10 of 10)** on the variant cell and +0.0477
(sd 0.0293, 9 of 10) on the primary cell, and added on top of the 207 2D descriptors they give
**−0.0021 (5 of 10)** and −0.0079 (2 of 10) `[VERIFIED` — `s2_xtb_cells.csv`, 120 rows]`. The
headline number must not be priced in xTB compute, because xTB contributed nothing to it.

### 8.4 Item E — replication, nested hyperparameters, and what tuning is worth

Fifty independent scaffold partitions on the primary cell put ECFP4 at 0.6525 ± 0.0136, desc207 at
0.6392 ± 0.0180 and desc207 + intensive at 0.6377 ± 0.0180, with ECFP4 ahead of desc207 by +0.0133
(sd 0.0220, se 0.0031) leading **36 of 50** `[VERIFIED` — `e1_replication_cells.csv]`. That ordering
is the opposite of §1's on the same cell, which is the clearest illustration in the project of why a
single partition cannot settle a model comparison.

**Nesting hyperparameter selection is not a leak and is not free either.** On the 19k fingerprint
cell, nesting gives **+0.0343 (sd 0.0096, 10 of 10)**, lifting a flat 0.6775 to 0.7119 — the largest
single gain anywhere in the run, and it comes from a tuning loop rather than from any descriptor.
Its shuffled-label control passes at **−0.0098 (0 of 3)** `[VERIFIED` — `e2_nested_cells.csv`,
`e2_perm_control_variant_ecfp.csv]`. On the primary cell the same nesting *costs* 0.0085 (3 of 10).

**The methods point, and the most defensible thing in the run:** whether selection overfits depends
on whether the inner loop can see what the outer fold sees. It can see the feature block, so nesting
that choice costs 0.0067, and it cannot see the learning rate, so nesting that choice lost 0.0085 on
the small cell and gained 0.0343 on the large one.

### 8.5 Item F — generated structures (open, needs a person at a browser)

Loop-length rules call **7 of the 15 constructs not buildable** (EWSR1, MYB, MYCN, RB1, TERRA,
Zika3PrimeUTR, Zika_NS5) and 4 unassigned (BCL2, CKIT, KRAS, MTOR), leaving 4 assignable as parallel
(AKTIP, MYC_Pu22, NRAS, VEGF), of which three already have deposited receptors `[VERIFIED` —
`rerun_2026-12-23/structure_generation/f1_expected_topology.csv]`. **Generated structures would add
exactly one target, AKTIP.** Three acceptance gates are pre-registered, the scorer is verified two
ways, and a reference set of 399 pulled entries, 392 downloaded, 361 classified by topology (161
parallel, 118 hybrid, 82 antiparallel, 31 no quadruplex) and **271 non-redundant by sequence** is
assembled, with a 24-entry validation sample balanced 8/8/8 across parallel, hybrid and antiparallel
so that the validation can fail `[VERIFIED` — `f2_reference_topologies.csv`, `f3_gate_sample.csv`,
`prereg_f_structure_generation.md` line 241]`. **Nothing was built**, because both builders
(3D-NuS-Qplex and G4Composer) are web services with no API and the command-line alternative needs a
CYANA 2.1 licence. The sequences are ready to paste at
`rerun_2026-12-23/structure_generation/f3_sequences_to_submit.md`.

### 8.6 Item G — external predictors

Settled by one verified 2026 review that benchmarks the leading models on ROBIN itself; see §10.

---

## 9. The decoy-receptor benchmark

Seven real quadruplex receptors docked against five non-quadruplex RNA receptors, scored as a win
rate across many real-versus-decoy pairs rather than as a handful of sign flips.

**The benchmark returns a clean negative.** The primary stratum gives 14 decoy wins out of 25
comparisons, a win rate of **0.5600 with a Wilson interval of 0.3707 to 0.7333**; the secondary
stratum gives 0.350, the pooled rate 0.4667, the mode-matched strata 0.4545 and 0.5714 and the
construct-exact stratum 0.5250 `[VERIFIED` — `rerun_2026-12-23/tables/benchmark_winrate.csv`, 18
strata]`. **`n_gaps_exceeding_both_ci_widths` is 0 in every stratum**, so no real-versus-decoy gap
anywhere in the benchmark exceeds the width of its own cells' confidence intervals.

Cell by cell, **39 of the 44 distinct comparison cells have a bootstrap CI containing 0.5**
`[VERIFIED` — recomputed from `benchmark_comparisons.csv`, 45 rows, 9 real and 35 decoy receptor
cells]`. The five exceptions are KRAS/6T2G at 0.6125 (real, above chance), VEGF against 1CSL at
0.5754 (decoy, above chance) and three decoys below chance (BCL2/1CSL 0.3901, BCL2/2QWY 0.4214,
NRAS/2QWY 0.4169). **Four real receptor cells anti-rank the hits** — CKIT/2O3M 0.4501, CKIT/4WO2
0.4661, TERRA/3IBK 0.4595 and BCL2/6ZX6 0.4351. Swapping the receptor does move the ranking, at
ρ mean 0.294 and median 0.315 with nothing above 0.7, so the docking response is receptor-specific
and carries no information about binding.

**Phase 4's embarrassment does not recur here.** Heavy-atom count alone averages AUROC 0.4415 across
46 cells against docking's 0.5035, at a mean absolute difference of 0.0919, and only 2 of 46 cells
are within 0.01 of their size baseline `[VERIFIED` — `benchmark_size_control.csv]`.

---

## 10. Against the state of the art

A 2026 benchmark in *J. Chem. Inf. Model.* (Karroucha et al., 66(14), 7840–7861,
doi:10.1021/acs.jcim.6c01094) evaluates leading RNA–ligand models on ROBIN itself, which settles the
comparison without this project having to re-run anyone else's model `[INHERITED]`.

- **Boltz-2 scores 0.530 on ROBIN** `[INHERITED]`, against this project's 0.6969 ± 0.0105 nested on
  the backbone-matched primary fold cell and 0.7062 ± 0.0060 on the variant `[VERIFIED` —
  `j1_block_selection.csv`, `s1_spine_cells.csv]`. The cells are not identical, so the comparison is
  a reference point rather than a head-to-head.
- **The review states in print that GerNA-Bind's released weights were trained on the test set**
  `[INHERITED]`, so GerNA-Bind is the nearest methodological neighbour and can never be a
  performance baseline here. Its entry in the comparison table is a declared void rather than a
  number.
- **The review's own "target swapping" control is this project's decoy-receptor benchmark, arrived
  at independently** `[INHERITED` for the review's control, `VERIFIED` for this project's`]`. That
  convergence is the strongest external support the methodology has.

---

## 11. The corrections

Three corrections touch numbers published earlier in this project, and each is recorded in the file
it corrects rather than only here.

**The published seed error bars measured nothing.** With early stopping off the fit is
deterministic, so seed-to-seed spread is exactly **0.0000** on both cells, while
`HistGradientBoostingClassifier` draws an internal validation split from `random_state` when early
stopping is on, and that split was the entire published error bar; on 438 rows early stopping also
*costs* 0.6340 − 0.6258 = **0.0082** AUROC `[VERIFIED` — `h1_error_bar_axes.json]`. The axis that
matters is the **scaffold partition**, at sd 0.0156 and spread **0.0728** on the primary cell, which
follows from 190 of 246 scaffold groups being singletons. The convention now in force is a mean ± sd
over N partitions with N stated, and every model-versus-model claim as a paired per-partition
difference with a win count. A later sweep withdrew the claim that 50 partitions is where variance
stops moving as wrong in principle, since the standard error falls as 1/√N and never stops: it falls
from 0.0053 at N = 5 to 0.0019 at N = 75 on the primary cell, and at N = 50 it is 0.0022 against a
smallest claimed effect of 0.0108 `[VERIFIED` — `j3_partition_sweep.csv]`. The replacement rule is
whether N is large enough against the smallest difference being claimed.

**The central comparison was confounding feature block with model**, as §8.2 describes. Its own
prereg had deferred that split, and splitting it changed the conclusion's attribution without
changing its direction.

**The selection penalty was unpriced.** Before item J1 the project quoted a hindsight-best block;
the number it quotes now is the nested one, 0.6969, with the 0.0067 price stated beside it.

---

## 12. Declared bets and predictions, scored

| prediction, declared before the run | outcome |
|---|---|
| Phase 2: fold AUROC 0.70 to 0.85 | **failed low** at 0.6723 |
| Phase 2: within-fold median ≥ 0.60 | **failed low** at 0.5220 |
| Phase 3: docking ranks ROBIN's hits | **failed** on all 8 Vina cells, 1 of 5 rDock cells passes |
| Phase 4: region-partitioned contacts beat ligand-only features | **failed**, and scrambling the labels is free |
| Phase 4b: a target one-hot added to the named terms helps | **contradicted**, identical to 4 dp |
| Phase 4b: named terms do not transfer across targets | **held** |
| Phase 5b: cross-backbone transfer is negative | **not borne out** — at chance, O/E 1.08, p = 0.32 |
| Plan v5 §0: the continuous Z-score opens up the label | **lost**, −0.0940 on the primary fold axis |
| Plan v5 §2: xTB adds on top of 2D descriptors | **lost**, −0.0021 |
| Plan v5 E2: nested tuning is a leak | **not a leak**; its shuffled-label control passes at −0.0098 |
| Plan v5 benchmark: real receptors beat decoys | **negative**, win rate 0.5600, CI 0.3707 to 0.7333 |

Phase 5b's part 1 is the one entry needing a sentence of its own. KRAS promoter binders (86 of the
19,190 complete-case compounds) against a curveball null give cross-backbone pooled O/E **1.0833 at
p = 0.3158** and within-backbone pooled O/E **1.4366 at p = 0.0010** `[VERIFIED` —
`phase5b_external_validation/tables/phase5b_transfer_label_summary.json]`, so Phase 1's aggregate
0.80 does not reproduce gene-specifically and the going-forward wording is *consistent with no
transfer* rather than *negative transfer*. The RNA arm is strongly heterogeneous, so the pooled
number never appears alone.

---

## 13. Where a committed table and an earlier write-up disagree

Found while checking this file. In each case the number above is the table's.

1. **`rerun_2026-12-23/results_decoy_benchmark.md` says "one of the ten real quadruplex receptors
   scores above chance"; the committed table holds nine distinct real receptor cells** (2M27, 2O3M,
   3IBK, 4WO2, 6T2G, 6YY4, 6ZX6, 7SXP, 7X8M).
2. **The same file says three real receptors score below chance; the table holds four**, the fourth
   and lowest being BCL2/6ZX6 at 0.4351. That file also still carries "the 87 % figure" and "the
   34-of-39 figure" beside the correct 39 of 44 and 89 %.
3. **`results_s1_spine.md` says 17 of the top 30 EBM terms are surface-area-partitioned descriptors;
   the committed table gives 16** (4 VSA_EState, 3 EState_VSA, 5 PEOE_VSA, 2 SMR_VSA, 2 SlogP_VSA).
4. **The receptor one-hot AUPRC lifts published as 3.19, 2.80 and 1.30 are partition 0's values**
   (3.1884, 2.8026, 1.2976); the means over the five partitions are 3.005, 2.818 and 1.277, so that
   table mixes a mean AUROC with a single-partition lift.
5. **`phase3_structures_docking/brief_notes.md` says the non-quadruplex control has a bigger cavity
   than four of the six docked quadruplex receptors; the cavity table gives five of six** (2M18,
   3IBK and 7X8M at zero, 6T2G at 275.63 Å³ and 2O3M at 585.25 Å³ all below 1CSL's 1031.25 Å³, with
   only 4WO2 above it).
6. **The §E hyperparameter selection counts for the variant cell were a partial-state snapshot** of
   80 selections where the completed run has 100 (learning rate 0.03 in 97, max_leaf_nodes 15 in 70,
   l2 at 1.0 in 96). The primary cell's published counts of 100 reproduce exactly.

---

## 14. What is outstanding

- **Item F, generated structures.** The AKTIP sequence and the 24-entry validation set need a person
  at a browser, because both builders are web services with no API
  (`rerun_2026-12-23/structure_generation/f3_sequences_to_submit.md`). Nothing downstream of it has
  been run.
- **The applicability-domain derivation in the top-level README cites nothing.** The 0.4 Tanimoto
  floor is now derived from this library's own nearest-neighbour distribution and compared against
  APD and percentile rules, and those rule families are attributed to the literature in general
  terms without a single reference. The **citation check for that section is outstanding**, and
  until it is done the comparison table's rule definitions are `[INFERRED]` as to provenance even
  though the numbers computed from them are `[VERIFIED]`.
- **Phase 4x audit A4** has never been run.
- **Plan v5 §4 (the G4LDB arm) and §7 (validity cuts)** were not started.
- **Phase 5b's model-based half** is still blocked, as its own addendum §5 deferral table records.
- **MBD and anthrathiophenedione** remain unresolved reference ligands, and neither is a database
  problem: MBD has no public entry under that name and anthrathiophenedione is a class with no
  representative named in the prereg.
- **The 17 of 43 within-backbone pairs that clear Phase 1's null** are the project's one unexplained
  residual signal.
