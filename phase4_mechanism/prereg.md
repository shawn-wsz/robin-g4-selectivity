# Phase 4 pre-registration — mechanism

Written and committed **before any Phase 4 number existed**, 2026-12-21. Phase 4b's rungs,
leave-one-target-out and the 2′-OH ablation are pre-registered separately in
[`../phase4b_physics_interaction_model/prereg.md`](../phase4b_physics_interaction_model/prereg.md),
which inherits §1–§3 of this file unchanged. Both phases share one region partition and it is
derived once, here.

Inherited gates, read before anything below: `../phase3_structures_docking/prereg.md` §4 and §6
and its Addendum C; `../phase4x_binding_site_verification/prereg.md` §4 (the descriptor
specification this phase implements); `../phase2_ligand_only_baselines/prereg.md` Amendments 1
and 2.

---

## 0. What this phase can and cannot establish

Phase 3's gate **failed**: the docking score cannot rank ROBIN's quadruplex hits, and on TERRA it
ranks them below non-hits. The pre-registered branch now in force is therefore the restrictive
one, and it is restated here as a binding constraint rather than a preference:

1. **No docked-pose score appears anywhere in Phase 4 or 4b** — not as a feature, not as a
   filter, not as a tie-break, not in a figure. The one rDock cell that passed the gate
   (KRAS on 6T2G) does not relax this: 6T2G is the KRAS32R G25T point mutant, its tetrad count
   disagrees with its own publication, and it carries no region claim.
2. **Pose geometry is a hypothesis generator only.** Every contact number in this phase is a
   property of a pose produced by a search program, not a measured contact. Figures say so.
3. Phase 3 found that the two validated structures of one target put the poses in different
   places (CKIT: 19.7 % terminal-tetrad on 2O3M against 68.1 % on 3IBK for TERRA, and region
   agreement between 2O3M and 4WO2 of 0.674 against a null median of 0.679, p = 0.79). So a
   region-partitioned feature is **not** a stable property of a target. This phase can ask
   whether such features carry discrimination; it cannot claim that the answer describes the
   target rather than the chosen structure.

What the phase therefore tests is narrow and worth stating in one line: **given poses that the
score cannot rank, do region-partitioned contact features discriminate this target's binders at
all, and does where a ligand sits matter beyond how much of it touches anything?**

---

## 1. The shared region partition — derived once, independently of Phase 3

`../phase3_structures_docking/results.md` §6 requires that **Phase 4b run an independent
annotator rather than inherit the Phase 3 geometric tetrad finder**, which failed its own
validation on 3 of 10 entries.

**Declared substitution.** `../phase4x_binding_site_verification/prereg.md` §4 names DSSR
(`x3dna-dssr --json`). **DSSR is licence-gated and cannot be obtained in this container.**
ElTetrado (Zok et al., `eltetrado` 1.12.4 from PyPI) is substituted. ElTetrado is the second
annotator the frame plan already names, it is independent of the Phase 3 finder, and it carries
its own tetrad and ONZ classification. The substitution is declared here, before use, and is
reported as a substitution in results.md — not as DSSR.

**Validation criteria, fixed before ElTetrado is run on anything.** The same ten entries with
independently published tetrad counts that Phase 3 used, with the same published counts, taken
from `../phase3_structures_docking/results.md` §6 and not re-derived:

| Entry | Published tetrads | Phase 3 finder | Phase 3 verdict |
|---|---|---|---|
| 1CSL | 0 | 0 | OK (negative control) |
| 2M27 | 3 | 3 | OK |
| 2O3M | 3 | 3 | OK |
| 3IBK | 3 | 3 | OK |
| 3MIJ_asm1 | 3 | 3 | OK |
| 4WO2 | 3 per chain | 6 (= 3 × 2) | OK |
| 7SXP | 3 | 3 | OK |
| 7X8M | 3 | 3 | OK |
| 1MYQ | 1 | 0 | MISMATCH |
| 2M18 | 6 | 5 | MISMATCH |
| 6T2G | 3 | 2 | MISMATCH |

Rules, fixed now:

- **A receptor carries a region claim in Phase 4/4b only if ElTetrado's tetrad count matches the
  published count for that entry.** 2M18, 6T2G and 1MYQ are barred by Phase 3 and stay barred
  whatever ElTetrado returns; if ElTetrado matches where the Phase 3 finder failed, that is
  reported as a fact about the two annotators and does **not** unbar the receptor in this phase.
- **If ElTetrado disagrees with the published count on a receptor this phase docks into, that
  receptor loses its region claim** and the phase is reported with the shortfall, exactly as
  Phase 3 reported §6 as failed. The criteria are not tuned until they agree.
- **If the two annotators disagree with each other on a receptor where both match the
  publication, the analysis is run under both partitions and both are reported.** Agreement is
  reported as a number (per-residue region agreement), never assumed.
- No residue is assigned to a region by hand.

**Region vocabulary**, mapped from ElTetrado's output and fixed here: `terminal_tetrad`,
`internal_tetrad`, `loop` (propeller, lateral and diagonal, kept separate where ElTetrado
distinguishes them and pooled for the core/loop contrast), `flank` (unpaired residues outside
the quadruplex), `groove_backbone`, `non_quadruplex` (every residue of a receptor with no
tetrad). **Core = terminal_tetrad + internal_tetrad.** Loop, flank and groove_backbone are not
core. This definition of core is the one both phases use and it is not changed after any number
is seen.

---

## 2. Cells, poses and features

### 2.1 Poses — regenerated, not re-searched

Phase 4 does not run a new docking experiment. The poses are the **same poses Phase 3 already
analysed**, regenerated by re-running Phase 3's committed `phase3_dock.py` with the same smina
build (Oct 15 2019, AutoDock Vina 1.1.2 lineage), the same receptor, scoring function, seed, box
and exhaustiveness. smina with a fixed seed is deterministic, so this is a reproduction, and it
is checked as one:

**Reproduction check, stated as a pass/fail before it runs:** recomputed per-class region
occupancy must equal `../phase3_structures_docking/tables/phase3_region_occupancy.csv` for every
regenerated cell, to the 4 decimal places that file carries, under the Phase 3 finder's
partition. **If it does not, Phase 4 stops and reports the discrepancy** rather than proceeding
on poses that are not the ones Phase 3 described.

Pose files are needed because the hydrogen-bond, stacking-overlap and buried-surface descriptors
of `../phase4x_binding_site_verification/prereg.md` §4 cannot be computed from the committed
tables, which hold contact counts for the top pose only.

### 2.2 Cells, in priority order

Order is priority, not convenience, and is fixed before the first job so that a run cut short
leaves the most interpretable result standing. Measured Phase 3 cost is ≈ 58 min per cell on this
box.

| # | Cell | Target | Backbone | Receptor | Why it is at this rank |
|---|---|---|---|---|---|
| 1 | `kras_7x8m_vina_s1` | KRAS | DNA | 7X8M | Amendment 2 names KRAS; the one receptor here where redocking reproduced the deposited pose (0.44 Å best of 12 runs), so contacts are least likely to be artefacts |
| 2 | `terra_3ibk_vinardo_s1` | TERRA | **RNA** | 3IBK | the only RNA quadruplex with a region claim; without it the 2′-OH term has no positive case at all |
| 3 | `ckit_2o3m_vinardo_s1` | CKIT | DNA | 2O3M | the only E3 target, and the third target leave-one-target-out needs |
| 4 | `terra_1csl_vina_s1` | — | RNA, **no quadruplex** | 1CSL | separates "RNA" from "quadruplex" in the 2′-OH term; without it that term is a one-bit target label |
| 5 | `ckit_4wo2_vinardo_s1` | CKIT | DNA | 4WO2 | `phase4x` §4 rule 1 asks for ≥ 2 structures per target; CKIT is the only target that has two with a region claim |

**Cells 1–3 are the phase.** 4 and 5 are run if the clock allows, and a shortfall is written into
results.md as a stated limitation, not left to be noticed.

**MYC.** Amendment 2 requires KRAS and MYC by name in the primary table or figure. MYC_Pu22's
only structure, 6YY4, **is a close variant by sequence and is not a MYC construct**, so there is
no MYC complex to take contacts from. MYC appears in the primary figure as a named row with an
empty contact profile and that reason printed on it. This is recorded, not quietly dropped, and
it is the same decision Phase 3 made.

### 2.3 Features — named terms, each of which is a sentence

Computed with ProLIF over **all nine retained poses** of every ligand, reported as mean and range
per `phase4x` §4 rule 1, never the top pose alone.

**Region-partitioned contact block.** Heavy atoms within 4.0 Å of each region; the same count
divided by ligand heavy-atom count; the fraction of all contacts that are core; buried ligand
SASA against core and against loop; aromatic-overlap area with the terminal tetrad plane; and
the binary tetrad-face stacking flag.

**Hydrogen-bond block.** Donor–H···acceptor ≤ 3.5 Å and ≥ 130°, counted separately by region
(core, loop, flank) **and** by acceptor chemistry (base, ribose 2′-OH, phosphate). `hb_2OH` is
the 2′-OH term.

**Cation block.** Cation–π as ProLIF defines it, with distance to the K⁺ channel axis.
**Computable only where K⁺ is modelled in the deposited file:** 3IBK (2 cation atoms) and 4WO2
(6). 7X8M and 2O3M have none, so this block is structurally absent on two of the three primary
cells and the figure says so rather than printing a zero.

**Ligand-only comparator block, no structure in it.** Heavy atoms, molecular weight, cLogP,
TPSA, H-bond donors and acceptors, rotatable bonds, aromatic rings, fraction sp³, formal charge,
and the size of the largest aromatic ring system. This block exists because Phase 3 found that on
every docked target some napkin-countable property out-ranks the docking score. **It is the bar
the structure features have to clear, and it is a hard bar, not a courtesy.**

---

## 3. Protocol — inherited from Phase 2 without modification

- Murcko-scaffold `GroupKFold(5)`, **10 seeds**, out-of-fold predictions pooled per seed.
- **Rankers, not classifiers.** AUROC and AUPRC only. No accuracy, no F1, no threshold, nothing
  acting on a yes/no label.
- **AUPRC is always reported with its base rate, or as a lift over it, with AUROC beside it.**
  Never AUROC alone, never AUPRC without its base rate (`panels_v2_spec.md` §6).
- Models: L2 logistic regression and a small `HistGradientBoostingClassifier`, the same two
  Phase 2 used. **No larger model is fitted in this phase.**
- Every number carries `[VERIFIED]`, `[INHERITED]` or `[INFERRED]`.
- Each per-target figure carries that target's Phase 4x evidence grade.

---

## 4. Experiments, with outcomes stated before the run

### E4-1 (primary) — the core-versus-loop ablation

Per cell, and pooled, rank that target's hits against its sampled non-hits under six feature
sets: (a) ligand-only, (b) core contacts only, (c) loop contacts only, (d) core + loop,
(e) every structure term, (f) ligand-only + every structure term.

**Two predictions are on the record and they disagree. Both are reported.**

- `[INHERITED]` **The frame plan's prediction, written before Phase 3 ran:** "core-only carries
  most of it, loop-only little, and the ordering is the mechanism claim."
- `[INFERRED]` **This session's revision, written before any Phase 4 number existed and after
  Phase 3's gate failed:** every structure block sits **at or below** the ligand-only block (a),
  and the core-versus-loop ordering falls inside the seed spread. The reason is already in
  Phase 3's own tables: per-class region occupancy is nearly identical for hits and non-hits on
  all three receptors — 0.942 against 0.940 terminal-tetrad on KRAS/7X8M, 0.176 against 0.207 on
  CKIT/2O3M, 0.643 against 0.707 on TERRA/3IBK. A feature whose class means differ in the third
  decimal is unlikely to rank.

The revision does not replace the pre-registered prediction. **If the ordering comes out
core > loop, that is the frame plan's prediction holding and it is written as such**, and this
session's revision is written as contradicted.

### E4-2 — the control that can embarrass us

Permute the residue→region assignment on the receptor, recompute every region-partitioned
feature, refit. Pre-stated reading, fixed now: **a feature set that performs the same under
permuted regions is a contact-count effect and not a region effect, and the core-versus-loop
hypothesis gains nothing from it.** Expected: the permuted and unpermuted sets agree within the
seed spread, because what little the contact features carry is expected to be ligand size in
disguise.

### E4-3 (secondary) — loop contacts against measured preference

Spearman between loop-contact fraction and the measured SMM Z-score difference per target pair,
on the cells that have a region claim, **with the pair count printed on the figure** (it is 3 at
most). Phase 2 puts the ceiling on this axis at 1.08× base rate, so **a null is the expected
result and is written as the other half of the headline, not as a disappointment.**

### E4-4 — size, declared in advance

Report, for every structure feature, its Spearman correlation with ligand heavy-atom count.
Phase 3 found heavy-atom count reproduced a docking cell's AUROC to four decimal places. A
contact count is an extensive quantity, so this is a structural confound and not a surprise;
reporting it beside every feature is how the phase avoids re-discovering ligand size and calling
it mechanism.

---

## 5. What gets written either way

Both directions of every outcome get the same write-up. In particular:

- If the structure features beat the ligand-only block, the region-permutation null in E4-2
  decides whether that is a region effect, and the phase says which.
- If they do not, **the result is that structure-partitioned contact geometry taken from poses a
  score cannot rank does not discriminate these binders** — which is a finding about what this
  project's structural arm can support, and it is written as one, with the gate failure it
  follows from named.
- A cell that is not run is listed with its rank and the reason.
- No claim in this phase is stated for a receptor barred under §1.
