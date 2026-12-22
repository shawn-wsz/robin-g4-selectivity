# Phase 4 — Mechanism: results

Run 2026-12-22 on branch `claude/project-thread-keqkfa`. Pre-registered in
[`prereg.md`](prereg.md), committed before anything in this file existed.

Provenance tags: **[VERIFIED]** computed in this session from data in this repository or
regenerated here; **[INHERITED]** taken from an earlier phase's committed table;
**[INFERRED]** a judgement, not a measurement.

**The one-line verdict.** Partitioning a docked pose into core and loop contacts does not
separate ROBIN's hits from its non-hits on any of the five cells, and on three of the five the
same model fitted to *scrambled* region labels scores as well or better. The ordering the frame
plan predicted (core carries more than loop) does hold in direction on all three quadruplex
targets, but the whole structural block sits inside the spread of its own permutation null.

---

## 1. What ran

Five docked cells, in the prereg's priority order. Poses were regenerated in this session
rather than copied, so that every number here traces to a file in this branch.

| cell | target | receptor | scoring fn | n ligands | hits | base rate |
|---|---|---|---|---|---|---|
| 1 | KRAS | 7X8M | vina | 236 | 86 | 0.3644 |
| 2 | TERRA | 3IBK | vinardo | 248 | 98 | 0.3952 |
| 3 | CKIT | 2O3M | vinardo | 218 | 68 | 0.3119 |
| 4 | TERRA (non-quadruplex control) | 1CSL | vina | 248 | 10 | 0.0403 |
| 5 | CKIT | 4WO2 | vinardo | 218 | 68 | 0.3119 |

All [VERIFIED]. Cell 4's labels are `RRE2B_hit`, the ROBIN label for the target whose structure
1CSL is; its base rate is an order of magnitude lower than the quadruplex cells', which is why
it is read only as a control and is not in the primary figure.

**MYC.** `MYC_Pu22` has no structure of its own construct. 6YY4 is a close sequence variant,
not the ROBIN construct, so under the prereg's §2 rule MYC keeps a **named empty slot** in the
primary figure rather than being dropped or quietly substituted — Amendment 2 requires the gene
to appear by name, and an empty slot states the reason [VERIFIED, panel a of
`phase4_panel_ablation.png`]. KRAS appears as cell 1.

**No docked-pose score is used anywhere in this phase**, as Phase 3's gate failure requires.
Affinities were regenerated only to check that the poses reproduce, and are then discarded.

## 2. The shared region partition

DSSR is licence-gated here, so the prereg declared **ElTetrado 1.12.4** (PyPI) as the
substitution, with Phase 3's ten published tetrad counts as the fixed acceptance criteria
written down before it was run.

**ElTetrado matches the published tetrad count on 10 of 11 entries** [VERIFIED,
`tables/phase4_region_validation.csv`], including **2M18 (6 tetrads) and 6T2G (3)**, the two
entries where Phase 3's own geometric finder missed. The one failure is **1MYQ**: published as
one G:G:G:G tetrad plus a G(:A):G(:A):G heptad, found as zero. ElTetrado has an
`--allow-non-g-tetrads` switch that would very likely recover it; it was deliberately not used,
because turning on an option until a validation passes is not a validation. 4WO2 returns 6 where
the publication says 3 because the crystal holds two copies in the asymmetric unit, and the
verdict rule written in the prereg accepts an exact multiple for a multi-copy entry.

2M18, 6T2G and 1MYQ stay **barred** from carrying a region claim, exactly as in Phase 3, even
though ElTetrado handles two of them. The bar was set before this result and is not reopened
because a better annotator happened to agree.

**Per-residue agreement with Phase 3's finder**, over the pooled vocabulary
[VERIFIED, `tables/phase4_region_agreement.csv`]: 7X8M **1.000** (24 residues), 3IBK **1.000**
(24), 2O3M **1.000** (22), 1CSL **1.000** (28), 4WO2 **0.818** (44), 6T2G 0.875 (32), 2M18 0.600
(40). The three disagreements are all on entries where the two tools disagree about how many
tetrads there are, which is the disagreement the validation table already records.

## 3. The reproduction check — the prereg's stop condition

§2 of the prereg made this a stop condition: the recomputed per-class region occupancy had to
equal `phase3_region_occupancy.csv` **under the Phase 3 finder's own partition** before any new
descriptor was allowed to matter.

Phase 3's committed `phase3_regions.py classify-job` was run unchanged on the regenerated poses
and diffed against PR 8's tables on all ten columns [VERIFIED]:

| cell | rows matching | rows |
|---|---|---|
| kras_7x8m | 236 | 236 |
| terra_3ibk | 248 | 248 |
| ckit_2o3m | 218 | 218 |
| ckit_4wo2 | 218 | 218 |
| terra_1csl | 248 | 248 |

All five pass exactly. Pose identity was checked separately and is also exact: all nine
affinities per ligand are byte-identical on kras_7x8m (236/236) and terra_3ibk (248/248)
[VERIFIED]. Hit labels match 236/236 on KRAS [VERIFIED].

**Two bugs were found by this check and both were silent failures**, the class of bug this
project now tracks by name:

1. `<PDB>_heavy.pdb` is the receptor *before* Open Babel re-protonation, **not** a
   hydrogen-stripped file. NMR entries deposit their own hydrogens (7X8M: 778 atoms, 508 heavy),
   and Phase 3 counted them. Reading the file as "heavy atoms" gave 0 of 64 matching counts, all
   systematically low. Fixed by keeping every deposited atom with a `heavy` mask; 236/236 after.
2. ElTetrado reports metals as `{'symbol': 'K', 'count': 2}` with **no chain and no residue
   number**, so 3IBK's two channel K⁺ ions received an *empty* region label, and the pooling
   helper returned an empty string without warning. The visible symptom was 189/248 agreement on
   TERRA while the poses themselves were byte-identical; the difference was exactly
   `flank: −59`, i.e. the 59 ligands whose top pose touches a potassium. Fixed by labelling
   metals from the receptor file, and an unlabelled receptor atom now raises instead of warning.

## 4. E4-1 — core versus loop ablation

Murcko-scaffold `GroupKFold(5)`, 10 seeds, out-of-fold pooled predictions, rankers not
classifiers. Primary model `HistGradientBoostingClassifier`; L2 logistic regression beside it.
Every structural block was also fitted to five independent **region-label permutations**, which
keep the pose and the chemistry and destroy only the question of *which residue is which*.

GBM, AUPRC ÷ base rate, mean over 10 seeds, [seed min–max], against the mean of the five
permuted draws [VERIFIED, `tables/phase4_cells.csv`]:

| cell | ligand only | core only | loop only | core + loop | all structure | ligand + structure |
|---|---|---|---|---|---|---|
| KRAS 7X8M | 1.216 [1.141–1.320] | 1.253 [1.170–1.346] *(perm 1.021)* | 1.125 *(1.102)* | **1.277** [1.196–1.367] *(perm 1.057)* | 1.175 *(1.068)* | 1.221 *(1.122)* |
| CKIT 2O3M | 1.192 [1.083–1.354] | 1.172 *(perm 1.098)* | 0.933 *(0.985)* | 1.010 *(1.061)* | 1.100 *(1.160)* | 1.175 *(perm **1.408**)* |
| CKIT 4WO2 | 1.192 | 1.032 *(1.022)* | 0.960 *(1.017)* | 0.963 *(1.033)* | 0.994 *(1.014)* | 1.216 *(1.199)* |
| TERRA 3IBK | 1.178 [1.090–1.268] | 1.011 *(1.044)* | 0.998 *(1.086)* | 0.978 *(1.099)* | 1.040 *(1.134)* | 1.053 *(1.122)* |
| 1CSL (control, base 0.0403) | 1.265 [0.930–1.518] | — | — | — | 1.313 [0.947–1.756] | 1.199 |

Four readings, in order of how much they matter.

**(a) No structure block separates from the ligand-only block beyond seed spread.** On three
cells of five a structure block does edge ahead — KRAS core+loop 1.277 against ligand-only
1.216, CKIT 4WO2 ligand+structure 1.216 against 1.192, 1CSL structure_all 1.313 against 1.265 —
and in every case the two seed ranges overlap. Nothing here is outside the noise of which seed
was drawn [VERIFIED].

**(b) Scrambling which residue is core costs nothing, and on four blocks of five it helps.**
Averaged over cells, observed against permuted: core only 1.11 vs 1.05, loop only 1.00 vs 1.03,
core + loop 1.05 vs 1.08, all structure 1.08 vs 1.13, ligand + structure 1.17 vs 1.22
[VERIFIED, panel b of `phase4_panel_ablation.png`]. The single largest permuted value in the
whole experiment is **CKIT 2O3M ligand + structure at 1.408**, above its own observed 1.175 —
scrambling the region labels on that cell *improves* the model. A descriptor set whose
performance is indifferent to the region labels is not measuring regions.

**(c) The frame plan's ordering holds in direction on all three quadruplex targets.**
`core_only > loop_only` on KRAS (1.253 vs 1.125), CKIT 2O3M (1.172 vs 0.933) and TERRA 3IBK
(1.011 vs 0.998), and also on CKIT 4WO2 (1.032 vs 0.960) [VERIFIED]. The seed ranges are
disjoint only on CKIT 2O3M. Direction 4/4 with one clean separation is worth recording and is
not worth building on, given (b).

**(d) One logistic-regression cell looked like a result and is not.** KRAS `structure_all`
under logistic regression gives lift **1.419** and AUROC 0.616, the best structural number in
the phase — and its permuted null is **1.519** [VERIFIED]. It is a contact-count effect that
survives scrambling, not a region effect. It is recorded here because it is exactly the number
that would have been quoted without the permutation arm.

## 5. E4-2 — where the top poses sit

Region occupancy of the top pose, hits against non-hits, under the ElTetrado partition
[VERIFIED, `tables/phase4_occupancy.csv`]:

| receptor | hits | non-hits |
|---|---|---|
| 7X8M | 0.942 terminal tetrad | 0.940 terminal tetrad |
| 2O3M | 0.191 terminal / 0.794 loop | 0.207 terminal / 0.720 loop |
| 3IBK | 0.663 terminal / 0.337 flank | 0.720 terminal / 0.233 flank |

**The largest hit/non-hit gap anywhere is 3IBK flank, +10 pp**; the next is 2O3M loop at +7 pp
and 3IBK terminal at −6 pp [VERIFIED, panel a of `phase4_panel_geometry.png`]. Phase 3's
Addendum C predicted a bound of 10 pp and this lands on it. Hits and non-hits land in the same
places.

**The 3IBK flank gap is not a cation effect.** Checked directly, because the flank of 3IBK is
where its two channel potassiums are: 24 of 98 hits (24.5%) and 35 of 150 non-hits (23.3%) have
any cation contact; mean cation contacts per pose 0.121 against 0.120; median
aromatic-centroid-to-K⁺ distance 10.05 Å against 9.63 Å [VERIFIED]. No difference.

## 6. E4-3 — loop-contact fraction against the measured signal

Spearman correlation between the fraction of a ligand's contacts that fall on loop residues and
its measured SMM Z-score, over every compound with a call [VERIFIED,
`tables/phase4_loopfrac_vs_z.csv`]:

| cell | n | ρ | p (two-sided) |
|---|---|---|---|
| CKIT 2O3M | 218 | −0.0138 | 0.839 |
| CKIT 4WO2 | 218 | −0.0108 | 0.874 |
| KRAS 7X8M | 236 | +0.0217 | 0.740 |
| TERRA 3IBK | 248 | +0.0030 | 0.963 |

Null on all four, as the prereg's E4-3 expected outcome stated it would be if E4-1 failed.
1CSL is excluded by name: it has no core/loop vocabulary at all, so its loop fraction is
constant and the correlation is undefined.

## 7. E4-4 — the size confound

Heavy-atom count alone, as a ranker [VERIFIED, `tables/phase4_size_confound.csv`]: CKIT
**0.5407** (which reproduces Phase 3's 0.5407 to four decimal places [INHERITED]), KRAS 0.4174,
TERRA 0.4054, 1CSL 0.4456.

The best single structural term on each cell, with its rank correlation to heavy-atom count:

| cell | best term | AUROC | ρ with size |
|---|---|---|---|
| KRAS 7X8M | `buried_fraction_mean` | 0.610 | −0.608 |
| CKIT 2O3M | `sasa_free_A2_mean` | 0.585 | +0.883 |
| CKIT 4WO2 | `sasa_free_A2_mean` | 0.581 | +0.881 |
| TERRA 3IBK | `n_contact_atoms_mean` | 0.381 (inverted) | +0.323 |

CKIT's best term correlates 0.88 with heavy-atom count, so on CKIT the best structural term
**is** ligand size wearing a geometric name. KRAS's best term is the one that is not: buried
*fraction* is size-normalised by construction and correlates −0.61, and at AUROC 0.610 it is the
single most informative structural quantity in the phase [VERIFIED]. It is one term on one cell,
picked after looking at 140 of them, and is reported as a hypothesis, not a finding.

## 8. The two recorded predictions, and what happened to them

The prereg recorded two predictions that disagree with each other, both written before the run.

- The frame plan's pre-Phase-3 expectation, **"core-only carries most of it"** [INHERITED]:
  **contradicted as a claim about magnitude, supported as a claim about ordering.** Core beats
  loop on all four quadruplex cells; neither beats the ligand-only block or its own permuted
  null.
- This session's revision, **"every structure block sits at or below the ligand-only block"**
  [INFERRED]: **contradicted in the strict form.** Three cells of five have a structure block
  nominally ahead. The weaker form — no structure block separates beyond seed spread — survives.

Reporting both: a prediction written after Phase 3's failure and still wrong in its strict form
is worth more on the record than a prediction quietly rewritten to match.

## 8b. Why it failed — a post-hoc decomposition

Added 2026-12-22, **after** the result was in view, and labelled post hoc wherever it is
quoted. It is not pre-registered, it re-decides nothing, and it exists because the ablation's
failure invites an obvious question about mechanism. Script `phase4_decomposition.py`, table
`phase4_region_decomposition.csv` [VERIFIED].

**The receptor fixes the region mix, so the contact partition is close to a constant split of a
varying total.** The share of a ligand's contacts falling in each region is a property of the
structure, not of the compound:

| receptor | terminal tetrad | loop | flank | groove / backbone |
|---|---|---|---|---|
| 7X8M | 0.440 | 0.108 | 0.265 | 0.164 |
| 3IBK | 0.229 | 0.053 | 0.561 | 0.148 |
| 2O3M | 0.137 | 0.571 | 0.200 | 0.089 |
| 4WO2 | 0.023 | 0.783 | 0.004 | 0.184 |

Those shares differ by a factor of thirty between receptors and, from §5, by at most ten
percentage points between hits and non-hits on the same receptor.

**The total that the split is applied to is about a third ligand size.** The rank correlation
between the total number of region-partitioned contacts and heavy-atom count is +0.567 on 7X8M,
+0.546 on 3IBK, +0.613 on 2O3M, +0.571 on 4WO2 and +0.850 on 1CSL [VERIFIED].

Those two measurements together give the mechanism the ablation result implies. Each region
column is approximately a receptor-fixed fraction of a total whose largest single driver is how
big the molecule is, so permuting the region labels produces a different fixed fraction of the
same total and therefore carries the same information, which is why scrambling is free. The
free surface area term, at ρ = 0.88 to 0.93 with heavy-atom count on every cell, is the same
quantity with the partition removed.

Three structural reasons are consistent with this and are stated as interpretation rather than
measurement [INFERRED]:

- A quadruplex presents a flat face rather than a pocket. Phase 3's blind cavity probe found
  **zero** detectable cavities on 3IBK and 7X8M at rDock's defaults, and the non-quadruplex
  1CSL's cavity is larger than four of the six quadruplexes' [INHERITED]. Binding to a flat
  aromatic surface is dominated by how much aromatic surface the ligand brings, which is a
  ligand property.
- The terminal tetrad is the same four guanines in every parallel quadruplex, so the feature
  that docking reproduces most reliably (47 of 48 top poses landed on the deposited ligand's own
  region in Phase 3 [INHERITED]) is also the feature that discriminates least between targets.
- What does differ between targets is the loops and flanks, and those are flexible, often poorly
  resolved, and modelled here as rigid with no water and no ion dynamics, so the discriminating
  part of the structure is the part this method represents worst.

A fourth reason sits in the labels rather than the structures and bounds every mechanism claim
in the project: the SMM assay has no site resolution and reports one threshold, and Phase 5b
found that three published G4 ligands present in the ROBIN library are called non-hits on every
quadruplex they were screened against [INHERITED]. A site preference the assay cannot observe
cannot be recovered by any descriptor computed from a pose.

## 9. What this does not establish

- Four quadruplex cells on three genes. Nothing here says what happens on the five E2+ targets
  that still have no docked cell [INHERITED limitation from Phase 3 §7].
- Every descriptor is computed on **one** docked pose per ligand, and Phase 3's E-C4 showed that
  per-ligand pose placement does not reproduce between two structures of the same target
  (agreement 0.674 against a shuffled null of 0.679) [INHERITED]. CKIT is carried on two
  structures here for that reason, and they disagree: core_only 1.172 on 2O3M against 1.032 on
  4WO2.
- The region partition is ElTetrado's, not DSSR's. It agrees with Phase 3's finder exactly on
  the four cells that carry claims, and that is the extent of the cross-check.
- 1CSL has 10 hits. Any number from that cell has a seed range wide enough to cover most
  hypotheses, and it is read as a control only.

## 10. Files

Tables in `tables/`, figures in `panels/`, scripts in `scripts/`.

| file | what it holds |
|---|---|
| `phase4_region_validation.csv` | ElTetrado against the published tetrad counts, 11 entries |
| `phase4_region_agreement.csv` | per-residue agreement with Phase 3's finder |
| `phase4_region_partition.csv` | the region label of every residue of every receptor |
| `phase4_terms_<cell>.csv` | the named interaction terms, per ligand per pose |
| `phase4_terms_<cell>_perm<k>.csv` | the same under region-label permutation k |
| `phase4_cells.csv` | E4-1, every block × model × partition |
| `phase4_occupancy.csv` | E4-2 |
| `phase4_loopfrac_vs_z.csv` | E4-3 |
| `phase4_size_confound.csv` | E4-4, every term against heavy-atom count |
| `phase4_region_decomposition.csv` | §8b, the post-hoc decomposition of why the partition fails |
| `phase4_panel_ablation.png` | the primary figure |
| `phase4_panel_geometry.png` | occupancy and the size confound |

Scripts take their paths as arguments:
`phase4_regions.py {validate,partition} <phase3_dir> <phase4_dir> …`,
`phase4_features.py <phase3_dir> <phase4_dir> <job_id> <TARGET> <PDB> [--permute SEED]`,
`phase4_models.py <phase3_dir> <phase4_dir> <robin_repo_dir> <out_dir>`,
`phase4_panels.py <tables_dir> <phase4b_tables_dir> <panels_dir>`.

## 11. Substitutions declared

| asked for | used | why |
|---|---|---|
| DSSR | ElTetrado 1.12.4 | DSSR is licence-gated in this container; declared in prereg §1 before running |
| ProLIF | direct geometry on the deposited heavy-atom file | ProLIF renames residues through its reader; the two hydrogen-bond directions are never pooled silently, and `rec_hbond_mode` records whether the entry deposits hydrogens |
