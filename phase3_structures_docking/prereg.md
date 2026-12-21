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
