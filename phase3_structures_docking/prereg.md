# Phase 3 pre-registration — structures and docking

Written 2026-12-21, **before any structure was downloaded and before any ligand was docked**.
Numbers quoted from earlier phases carry their own provenance tags and were read from committed
tables, not recomputed here.

Phase 3 is a gate. `README.md`: *if docking does not beat Phase 2, Phases 4, 4b and 4c do not run
on docked poses and must be rescoped in writing first.* That sentence has never had a number
attached to it. §4 attaches one before the experiment runs.

---

## 0. What Phase 3 can and cannot establish

`../phase4x_binding_site_verification/prereg.md` §0 already settled the larger question and it is
not reopened: **docking cannot show that a ROBIN hit bound the quadruplex rather than a flank.**
The assay has no site resolution, the search space is whatever structure is supplied, and for
several constructs the quadruplex may not form at all.

What follows from that, and governs every sentence of `results.md`:

- A pose is **the docking program's geometry**, not a measured contact.
- **A tetrad-stacking majority among poses is not evidence for the mechanism.** The terminal
  tetrad is the largest contiguous flat surface on a quadruplex and every Vina-family shape term
  rewards burial, so a tetrad-majority result is close to a property of the box and the scoring
  function. It is reported as a description of the poses and is explicitly barred from being
  cited as support for section 2's core-contact claim.
- The informative direction is the **other** one: if most poses are *not* tetrad-contacting, the
  premise of the mechanism arm is wrong, and that is worth knowing now rather than in Phase 4b.

## 1. Targets

From Phase 4x audit A2, run immediately before this phase (`../phase4x_binding_site_verification/`).
Dock **E1 or better**; **E0 targets are not docked** — there is no structure to dock into that is
not a prediction of the thing being tested.

Under **Amendment 2**, KRAS and MYC appear by name in this phase's primary table whatever their
grades turn out to be. Where a DNA quadruplex's number appears in anything fold-related, the
backbone confound (all 21 non-G4 ROBIN targets are RNA) is named in the caption. The three
external KRAS 5′ UTR rG4s are **E1 by `prereg.md` §2 and have no deposited structure**, so they
are dockable only into a *model*; this session does not build one (no structure-prediction model
is in scope per section 3 of the session context), so they appear in the target table as E1 with
"no structure available in this session" and **no KRAS rG4 docking number is produced at all**
rather than one produced from a model and then hedged.

## 2. Preparation, fixed in advance

| Step | Rule |
|---|---|
| Receptor | Deposited coordinates. **Keep** coordinating K⁺/Na⁺/NH₄⁺ in the channel. **Remove** waters, cryoprotectants, buffer additives, and any co-crystallised ligand before docking anything other than that ligand's own redock. Where several models are deposited (NMR), model 1 is the receptor and the ensemble is used for the stability check in §5. |
| Ligand | `rdMolStandardize.LargestFragmentChooser` (standing rule 3 — desalt before anything), explicit H, ETKDG v3 embedding, MMFF94s minimisation, one conformer handed to the docking program, which searches torsions itself. |
| Protonation | pH 7.4. Phosphates deprotonated, bases neutral. Ligand protonation is the SMILES as ROBIN published it after desalting; **no tautomer or microstate enumeration** — that is a modelling choice this phase does not have the evidence to make, and it is recorded as a limitation rather than guessed. |
| Box | The whole nucleic acid plus 8 Å, so the search is **blind to the binding site**. A box drawn around the tetrad face would decide §6 before measuring it. |
| Seeds | Docking is stochastic. Every ligand is docked with **3 fixed seeds** and the best-scoring pose per seed retained, so no number in this phase comes from a single run (standing rule 1 applied to docking in place of model seeds). |

**Programs.** The frame plan asks for **rDock alongside Vina**. rDock/RxDock is distributed as
conda packages and as source needing a Meson/cppunit build; this container has **no conda and no
compiler toolchain provisioned for it**. What runs instead, declared now:

- **AutoDock Vina 1.2.5** (static binary, `vina` scoring function), and
- **smina** (static binary, Vina 1.1.2 lineage, **`vinardo`** scoring function).

That is two independent programs and two scoring functions, and it is **not** what the plan asked
for. rDock's relevance was that it was parameterised for nucleic acids, which is the one thing
neither substitute gives. **The substitution is reported as a limitation in `results.md`, not as
a satisfied requirement**, and "rDock not run" stays in the Phase 7 failure-mode table.

## 3. Redocking validation

For every retained target whose deposited entry contains a drug-like co-crystallised ligand:
strip the ligand, redock it, report **heavy-atom RMSD** of the best-scoring pose, symmetry-aware,
accepting **under 2.0 Å**.

**Expected, stated now:** fewer than half of redocked ligands below 2.0 Å. The reason is stated
in advance so that a better result cannot be claimed as a surprise and a worse one cannot be
explained away: Vina-family functions were parameterised on protein pockets, where burial in a
concave site constrains a pose from several directions; a terminal tetrad face constrains it from
one. The predicted failure mode is therefore **a slide or a rotation across the correct face**,
not a pose at the wrong site. Both parts of that prediction are checked — RMSD, and whether the
failing poses still contact the same tetrad.

## 4. Score validation — the gate, with its threshold fixed before the run

The step the plan says is usually skipped. On the retained target with the most ROBIN hits on the
19,190-compound complete-case set, dock **every hit for that target** and a **random sample of
non-hits from the same set**, then compute the AUPRC of the docking score against that target's
base rate, with AUROC beside it (standing rule 2).

**Pass/fail, fixed now.** Phase 2's own per-target cell for that target is the number to beat,
not a generic 0.5. From `../phase2_ligand_only_baselines/tables/phase2_target_auroc.csv`
`[VERIFIED, read from the committed table]`, the ligand-only ECFP4 `W-target` AUROC per target is:
AKTIP 0.571, BCL2 0.536, CKIT 0.601, EWSR1 0.563, KRAS 0.526, MTOR 0.436, MYB 0.532,
MYC_Pu22 0.453, NRAS 0.588, RB1 0.515, TERRA 0.519, VEGF 0.571, Zika3PrimeUTR 0.530,
Zika_NS5 0.534 — median **0.534**, permuted ≈ 0.49.

- **Docking "beats Phase 2" on a target** only if its docking-score AUPRC lift exceeds that
  target's Phase 2 `W-target` cell converted to the same base rate **and** its AUROC exceeds that
  cell's seed maximum, not its mean. A ligand-only model that already sits at 0.53 is a low bar,
  and a docking score that merely matches it has added structure and bought nothing.
- **Two controls run on the identical split, pre-registered as the thing that could embarrass
  this phase:**
  1. **Heavy-atom count alone** as the score. Vina-family scores scale with ligand size. If
     heavy-atom count ranks hits as well as the docking score does, the docking contributed
     nothing, and that sentence goes in the abstract of `results.md`.
  2. **Score against a decoy receptor** — the same ligands docked into a *non-quadruplex* ROBIN
     RNA target's structure, or failing that into a sequence-scrambled quadruplex. A score that
     ranks hits equally well against the wrong receptor is a ligand property, not recognition.

**Expected, stated now: the gate fails.** Prediction, with its reasons, so both outcomes read the
same way:

- Docking-score AUPRC lift **1.0× to 1.3×** the target's base rate; AUROC **0.50–0.57**.
- **Heavy-atom count is expected to match or beat the docking score.**
- Grounds: Phase 4x §0 (the label has no site resolution, so some hits did not touch the
  quadruplex); Phase 1 (the apparent co-binding is compound-level promiscuity, O/E 0.93 against a
  both-margins null); Phase 2 (per-target ligand-only ranking sits at 0.534 — there is little
  target-specific signal in this screen to recover).
- **If the gate fails**, the consequence is already written: Phases 4, 4b and 4c do not run on
  docked-pose *scores*. Contact geometry may still be used, because geometry and score are
  separate claims — a pose can be a reasonable guess at where a ligand sits while its score is
  useless for ranking. That distinction is pre-registered here so it cannot be invented
  afterwards as an escape, and it comes with its own limit: geometry from a scoring function that
  cannot rank is **a hypothesis generator for Phase 4b, never evidence**.
- **If the gate passes**, the decoy-receptor and heavy-atom controls decide whether it passed for
  the right reason. A pass with the decoy receptor scoring equally well is reported as a failure.

## 5. Multi-structure stability

Where two or more structures of one target are retained, every ligand is scored against all of
them and the Spearman correlation between per-ligand scores is reported, per structure pair.

**Expected: ρ ≈ 0.6–0.85.** That looks reassuring and is not: most of it is the shared
ligand-size term, so the correlation is reported **next to the same correlation computed against
the decoy receptor**. Only the gap between them says anything about the target.

## 6. Pose region classification

Every retained pose is assigned to the region its heavy atoms contact most within 4.0 Å:
**terminal tetrad face, internal tetrad, loop, groove, 5′/3′ flank**.

DSSR and ElTetrado (the tools `../phase4x_binding_site_verification/prereg.md` §4 names for
Phase 4b) are **not available in this container** — x3dna-dssr is licence-gated. Region labels
here therefore come from a geometric tetrad finder written for this phase and committed with it:
guanine base planes from ring atoms, a tetrad accepted as four mutually coplanar guanines
(normals within 25°, centroids within 1.0 Å of a common plane) forming a closed N7···N2 /
O6···N1 Hoogsteen cycle, tetrads stacked into a core by inter-plane distance, terminal =
one stacked neighbour. **This is a substitute for DSSR, is coarser than DSSR, and Phase 4b must
still run DSSR rather than inherit these labels.** The finder is validated before use on entries
whose tetrad count is independently known from their own publications; if it disagrees with any
of them, the region analysis is reported as failed rather than patched until it agrees.

**Expected: a tetrad-face majority**, for the reason in §0 — and therefore reported as a
description of what the docking did, never as support for the mechanism.

## 7. What gets written either way

Both directions of every prediction above get the same treatment. `results.md` states, for each
number: what was computed, by which program and scoring function, over how many ligands and
seeds, with the base rate where a ranking metric appears, and the A2 grade of the target it came
from. No "proves", no "first", no claim about a target graded E0.

---

# Addendum C — the rDock arm, pose stability across structures, and Phase 4b region tags

Written and committed **2026-12-21, before any rDock receptor was prepared and before any number
below existed**. Nothing in §0–§7 above is changed: the gate threshold, the controls and the
"report it either way" rule all stand as written.

## C.1 Why this addendum exists

`ROBIN_session_context.md` §5b pre-specifies **two** scoring functions, "rDock and Vina, both
reported". The 2026-12-21 run used only the Vina family (smina `vinardo`, smina `vina`,
AutoDock Vina 1.2.5), because `/topics/robin-g4-docking-gate.md` recorded rDock as unbuildable in
this container. That record was **wrong**: the network allowlist reaches `conda.anaconda.org`,
and RxDock 0.1.0 (bioconda, the rDock 2013.1.1 lineage) installs and runs here. So the gate
verdict as it stands is a claim about **Vina-family scores**, not about docking. This addendum
runs the missing arm.

rDock matters here for one specific reason: its intermolecular scoring function was parameterised
for **nucleic-acid** targets (Morley & Afshar 2004; Ruiz-Carmona et al. 2014), including an
explicit aromatic-stacking term, which is the interaction the mechanism arm is about. If any
scoring function were going to rank these labels, it is this one.

## C.2 What will run, fixed before the first job

- **Program**: RxDock 0.1.0, `rxcmd dock`, protocol `dock.json` (the shipped three-stage genetic
  algorithm), **`-n 50` runs per ligand — the tool's own default**, seed 1, no score filter, no
  early termination. The same settings for every cell. Ranking score: the total
  **`rxdock.score`**, best (most negative) over the 50 runs, declared here before any output is
  read; `rxdock.score.inter` is recorded alongside but is not the ranking variable.
- **Ligands**: the same three prepared sets as the Vina arm, unchanged
  (TERRA 248, CKIT 218, KRAS 236), same conformers, same labels.
- **Search space**: rDock requires a cavity; it cannot be handed a box. The closest blind
  equivalent to §2's whole-molecule Vina box is `SphereSiteMapper` centred on the receptor's
  heavy-atom centroid with radius = (maximum heavy-atom distance from that centroid) + 5 Å, at
  rDock's documented two-sphere defaults (1.5 Å / 4.0 Å) and 0.5 Å grid, **every** cavity kept.
  **Declared difference, not a tuning choice**: rDock's cavity detection can exclude surface
  that the Vina box included, so the two arms do not search identical volumes. The cavity volume
  found per receptor is reported.
- **Cells, in priority order**: `terra_2m18` (the pre-registered primary), `ckit_2o3m` (the one
  E3 target), `kras_7x8m` (Amendment 2, and the one receptor where redocking succeeded),
  `kras_7x8m` with a **reference-ligand cavity** (`LigandSiteMapper` on the deposited berberine),
  then `terra_1csl` / `ckit_1csl` / `kras_1csl` decoys. Cells that do not run are listed as a
  shortfall, as in §7.
- **The reference-ligand cell is a site-placement control**, included to separate "rDock cannot
  rank these ligands" from "rDock searched the wrong part of the molecule". It is scored against
  the same gate as every other cell.
- **A blind-cavity hit test, reported either way**: 7X8M is the only scored receptor with a
  cognate ligand, so for it the deposited berberine centroid is checked against the blind
  cavity's own volume. If the blind cavity misses the known site, every blind rDock cell is
  reported with that caveat attached.

## C.3 Expected outcomes, stated before the run

- **E-C1 (the gate): it fails again on every cell.** Point prediction AUROC **0.45–0.60**, lift
  **0.9–1.2×**, on each of the four scored cells. Reason: §4's controls already showed that
  trivial size and shape descriptors out-rank the Vina-family score on every target, and
  `rxdock.score` is size-extensive in the same way.
- **E-C2**: if rDock **does** clear the gate on any cell, the Phase 3 verdict narrows from
  "docking cannot rank these labels" to "Vina-family scoring cannot", the mechanism arm's
  pre-registered branch is re-opened for that cell only, and the result is reported as the
  finding it would be. This branch is written here, before the run, so that neither outcome is a
  rescue.
- **E-C3**: rDock and the Vina family will **agree with each other less than either agrees with
  heavy-atom count**. Prediction: Spearman ρ(rDock, vinardo) **< 0.6** on the same cell.

## C.4 Pose-geometry stability across a target's structures

§5 compared the *score ranking* between two structures of one target and found the gap over the
decoy baseline to be 0.007. This addendum asks the separate question §3 left open, now about
**where the poses land** rather than how they are ranked.

- For each target with two prepared receptors scored under the **same** scoring function, every
  ligand's top pose is region-tagged in both, and the **agreement rate** between the two
  structures is compared with the agreement rate between a structure and the **decoy** receptor.
- `ckit_4wo2_vinardo_s1` is run to completion for this — it is already in `phase3_dock.py`'s job
  list and gives CKIT a same-scoring-function structure pair, matching TERRA's 2M18/3IBK pair.
- **E-C4: region agreement separates same-target structures from the decoy even though score
  correlation did not.** Prediction: within-target agreement ≥ 0.60, decoy agreement ≤ 0.45.
  This is the falsifiable form of the "pose geometry partly survives" claim.
- 7X8M is added to the tetrad finder's `REFERENCE_COUNTS` at its **published** three-tetrad
  parallel fold. §6's rule is unchanged: if the finder disagrees with that published count, no
  region claim is made for 7X8M, exactly as none is made for 2M18.

## C.5 Phase 4b region tags — hypothesis generator only

Run under §4's pre-registered failure branch: **contact geometry may be used as a hypothesis
generator for Phase 4b and docked-pose scores may not be used at all.** The output is a region
occupancy table for ROBIN hits and non-hits on the validated receptors only.

- **This is not evidence and is labelled so in every place it appears**, because the pose being
  tagged was chosen by the same score the gate just failed on.
- **E-C5: region occupancy does not separate hits from non-hits.** Prediction: no region's
  occupancy differs between the two classes by more than 10 percentage points, and any test
  reported carries the hypothesis-generating label whatever its p-value.
- The deliverable is the list of regions worth testing with real tools in Phase 4b, not a result.

### C.2.1 Cavity-detection outcome, recorded before any rDock score existed

The blind sphere mapper was run first on every candidate receptor at the documented defaults
above. **Three of the six quadruplex receptors return no cavity at all**, so rDock cannot be
given a site on them by cavity detection:

| receptor | target | cavities | total volume |
|---|---|---|---|
| 2M18 | TERRA | **0** | — |
| 3IBK | TERRA | **0** | — |
| 7X8M | KRAS | **0** | — |
| 6T2G | KRAS | 1 | 276 Å³ |
| 2O3M | CKIT | 4 | 585 Å³ |
| 4WO2 | CKIT | 8 | 1695 Å³ |
| 1CSL | decoy (non-G4 RNA) | 1 | **1031 Å³** |

Raising `large-sphere-radius` through 5.0, 6.0 and 8.0 Å leaves 2M18 at zero, so this is not a
threshold that can be nudged: the two-sphere method finds no enclosed volume on a convex
quadruplex rod. The numbers above are cavity geometry only — **no ligand had been docked and no
rDock score of any kind existed when this subsection was written.**

Consequences, fixed here before the run:

1. Cells whose receptor has a cavity run **blind**, as pre-registered: `ckit_2o3m`, `ckit_4wo2`,
   `kras_6t2g`, and the `1csl` decoys.
2. Cells whose receptor has none run with a **declared site-placement cavity**
   (`LigandSiteMapper`, 10 Å, every other parameter unchanged), and are labelled that way in
   every table and figure. The reference molecule is chosen without reference to any score:
   `kras_7x8m` uses the **deposited berberine**; `terra_3ibk` uses the four guanine centroids of
   its **terminal tetrad**, from the committed finder, which matched 3IBK's published count.
3. **`terra_2m18`, the pre-registered primary receptor, is reported as unscorable under rDock.**
   It has no cavity, and §6 forbids deriving a site from its tetrads because the finder
   disagreed with its published count. TERRA's rDock cell therefore runs on 3IBK, whose
   `vinardo` cell already exists, so the two arms are compared on the same receptor.
4. A blind and a site-placed cell are **not** interchangeable; cross-cell comparisons state which
   is which.

**E-C6, stated now:** that the only non-quadruplex receptor in the set has the largest detected
cavity of all is consistent with these surfaces not being pockets, and is reported as a cavity
observation, not as evidence about binding.

### C.2.2 Site-placement cavity recipe, fixed before the first docked ligand

The two site-placement cells use **rDock's own documented reference-ligand recipe**
(`LigandSiteMapper`, `region-radius` 5.0 Å, `small-sphere-radius` 1.0 Å,
`minimum-cavity-volume` 100 Å³, one cavity, 0.5 Å grid), not a radius of this project's
choosing. The reference molecule is the deposited berberine for `kras_7x8m` and the four
guanine residues of the terminal tetrad for `terra_3ibk`. Resulting docking-site volumes,
recorded before any ligand was docked: 3IBK 3,015 Å³, 7X8M 1,445 Å³, against 276–1,695 Å³ for
the blind cells and 1,031 Å³ for the decoy. The site-placed cells therefore search a **larger**
volume than the blind ones, which if anything works against them, and that direction is stated
here rather than after the fact.

### C.2.3 Number of GA runs cut to 5, on measured run time alone

C.2 fixed `-n 50`, rDock's interactive default. Measured on the TERRA/3IBK cell, that is
**12.5 minutes per ligand** on this container: 13 hours for one cell and about four days for the
eight. The run was stopped and restarted at **`-n 5`, which is rDock's own documented setting
for large-scale virtual screening**, applied to **every** cell. The Vina arm likewise ran at
smina's own screening default (exhaustiveness 8), so both arms now sit at their programs'
documented screening settings.

**This change was made on run time alone. No rDock score of any kind had been written when it
was made** — the first run was stopped before it produced a single cell's CSV, and the partial
pose files were deleted.

Because cutting the search could by itself cost ranking power, one extra cell is added as a
**convergence check**: `ckit_2o3m_rdock_blind_n50_s1` repeats the CKIT cell at the original 50
runs, and the Spearman correlation between the two rankings is reported with the gate. If the
two disagree, every rDock number is reported as search-limited rather than score-limited, and
said to be so.

### C.2.4 Two analyses added AFTER the first result was seen — not a pre-registration

**This subsection is not pre-registered and does not claim to be.** It was written after the
rDock gate had been scored and after `kras_6t2g_rdock_blind_s1` had cleared it, and it is here so
that this file itself records which parts of Addendum C were fixed before the data and which were
not. Appended on the user's explicit instruction, 2026-12-21.

Two analyses were added once the pass was in view:

1. **A second seed, on that one cell only** (`kras_6t2g_rdock_blind_s2`). Queued the moment the
   cell cleared the gate, on the precedent §3 set for the Vina gate cell, and reported whichever
   way it fell. It is a replication check, **not a second gate**: the gate verdict for this cell
   is seed 1's, decided by §4's unchanged threshold. It passed as well (results.md §9.3).
2. **A post-hoc size control on every rDock cell**: §4's same two thresholds re-applied to
   `rxdock.score` after removing its linear dependence on heavy-atom count. It is carried in
   `tables/phase3_rdock_gate.csv` under column names that begin `post_hoc_`, and is labelled
   post hoc wherever it appears in prose.

**Neither re-decides the gate, and neither is allowed to.** A pre-registered threshold is not
raised once a cell has cleared it. The pre-registered verdict is the `gate` column of that CSV,
and for `kras_6t2g_rdock_blind_s1` it reads **PASS** — reported as a pass in results.md §0, §8
and §9.3, in this folder's `README.md`, in `brief_notes.md` and in
`../phase4_mechanism/README.md`.

**Why that matters enough to write down.** An analysis chosen after seeing a result can be chosen
to produce a wanted answer. In this phase the convenient answer was a clean sweep of failures,
and both additions happen to cut against the one cell that broke it. So the risk here runs
towards *suppressing* a positive result, not manufacturing one. Recording the two additions as
post hoc, and keeping the pass as the headline verdict in every document, is how that risk is
handled rather than denied. A reader who discounts the size control entirely still reads the
same gate decision.

The two decoy cells and the convergence cell completed after the pass appeared as well, but they
were in `phase3_rdock.py`'s job list before any score existed (C.2, C.2.3) and are
pre-registered; only the two analyses above are not.
