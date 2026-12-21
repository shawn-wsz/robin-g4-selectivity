# Phase 3 results — structures and docking

Run 2026-12-21. Pre-registered in `prereg.md`, which was committed before anything ran
(commit `c5975b4`, before the first structure was fetched). Every number below carries a
provenance tag: `[VERIFIED]` computed in this phase, `[INHERITED]` taken from an earlier phase or
a publication, `[INFERRED]` reasoned rather than measured.

**Status: the pre-registered gate FAILED on every cell of the Vina arm (§1–§8), and on four of
the five gate cells of the rDock arm added in the re-run (§9). The fifth, KRAS on the mutant
6T2G structure, PASSED, and is reported as a pass in §9.3 with its controls beside it.**

In the words `prereg.md` §4 required in advance if the control came out this way: **heavy-atom
count ranks the hits as well as the docking score does — on CKIT, to the fourth decimal place —
so the docking contributed nothing.** On the primary cell the score is worse than that: it ranks
ROBIN's TERRA hits *below* non-hits, below the permutation null at two-sided p = 0.0010. In the
**Vina family**, swapping the receptor for a non-quadruplex RNA changes the ranking less than
swapping one scoring function for the other does — under rDock the same swap changes the ranking
a great deal and it still fails (§9.5), so that sentence is about Vina, not about docking.
Phases 4, 4b and 4c do not run on docked-pose scores.

**Pose geometry is a separate claim, and it partly survives.** 47 of 48 redocked poses land on
the deposited ligand's own region, and on one receptor — the KRAS NMR complex 7X8M — `vina`
reproduces the deposited pose to 0.6 Å while its score on that same receptor still cannot rank
that target's hits. Both consequences were written into `prereg.md` §4 before the run, not chosen
afterwards: geometry may serve Phase 4b **as a hypothesis generator, never as evidence**, and
scores may not serve it at all.

---

## 0. What this phase had to settle, and what had to happen first

> **Re-run, 2026-12-21.** §§1–8 are the original run and are unchanged. §9–§11 add the three
> pieces that were missing or newly asked for: the **rDock arm** the session context always
> specified (§9), **pose geometry across a target's structures** (§10), and the **Phase 4b
> region tags** under the pre-registered failure branch (§11). The gate verdict now covers two
> scoring-function families instead of one, and it is **no longer a clean sweep**: one rDock
> cell clears the unchanged threshold (§9.3). Most of the re-run's own predictions did not
> survive it either — **E-C1 contradicted** (§9.3), **E-C3 contradicted on two cells of three**
> (§9.4), **E-C4 falsified** (§10), **E-C5 marginally exceeded** (§11), **E-C6's wording wrong
> against its own table and corrected** (§9.2) — and one claim from §4 is narrowed to the Vina
> family (§9.5). Every one is reported as it fell. `brief_notes.md` is the plain-language
> version.
>
> **One subsection of Addendum C, C.2.4, was written *after* the first rDock result was seen**,
> and says so in its own first line: it records the two analyses added once the pass appeared —
> a second seed on that cell, and a post-hoc size control — neither of which re-decides the
> gate. Everything else in Addendum C was committed before anything ran.

Phase 3 as written in `README.md` reads the Phase 4x audit A2 table — per-target structural
evidence grades E0–E3 — and docks only E1-or-better targets. **Audit A2 had never been run.**
Project memory and `../phase4x_binding_site_verification/README.md` both record A2 as the open
item that sets how large any structural arm can be. Rather than stop, A2 was run first, under an
addendum (`../phase4x_binding_site_verification/prereg_a2_a4_addendum.md`) committed before the
first query. Its result is in `../phase4x_binding_site_verification/results.md` §A2 and
`../phase4x_binding_site_verification/tables/phase4x_a2_grades.csv`.

**A2 outcome, the gate for this phase** `[VERIFIED, this session]`: 8 of 20 graded rows reach E2
or better — CKIT at E3, and TERRA, NRAS, VEGF, KRAS, BCL2, MYC_Pu22 and MYB at E2. The addendum
pre-stated 6–7, so the count came in one above the top of the stated range, the extra being MYB,
which the addendum had named as genuinely uncertain. That is recorded as a slightly low
prediction, not as a met one. Three targets are E0 (MTOR, RB1, AKTIP) and are not docked.

---

## 1. What was docked

**Receptors** `[VERIFIED]` — 21 prepared, `tables/phase3_receptors.csv`. Per `prereg.md` §2: the
nucleic acid and any channel cation kept, waters and buffer additives dropped, the co-crystallised
ligand written out separately for redocking, model 1 for NMR ensembles, protonated at pH 7.4 —
the pH ROBIN states for its own screening buffer `[VERIFIED, read from the ROBIN repository's
README]`. Each receptor is written twice: `<PDB>_heavy.pdb`, the deposited lines unchanged, and
`<PDB>.pdb`, protonated for docking. They share a coordinate frame because adding hydrogens does
not move heavy atoms, so a pose docked against one can be measured on the other.

**Ligands** `[VERIFIED]` — drawn from the 19,190-compound complete-case set every earlier phase
used, derived in-script rather than hard-coded, and reproducing Phase 2's per-target hit counts
exactly. For each scored target: every ROBIN hit plus a seeded random sample of 150 non-hits.
Desalted with `LargestFragmentChooser`, one ETKDGv3 conformer, MMFF94s-minimised.

| Target | A2 grade | Receptor(s) with a scored cell | Ligands | Hits | Base rate in the docked set | Screen's own base rate |
|---|---|---|---|---|---|---|
| TERRA | E2 | **2M18** (NMR, exact 10-mer) and **3IBK** (X-ray, close variant) | 248 | 98 | 0.3952 | 98/19,190 = 0.0051 |
| CKIT | E3 | **2O3M** (NMR, exact construct) | 218 | 68 | 0.3119 | 68/19,190 = 0.0035 |
| KRAS | E2 | **7X8M** (NMR, the receptor redocking validated) and **6T2G** (NMR, K⁺ modelled) | 236 | 86 | 0.3644 | 86/19,190 = 0.0045 |
| RRE2B (decoy) | — | **1CSL** (X-ray, a **non**-quadruplex ROBIN RNA target) | the same three sets | — | — | — |

**The two base-rate columns are both printed everywhere a ranking metric appears.** By
construction every hit was docked and only a sample of non-hits, so the docked set's base rate is
roughly 80× the screen's. Neither number may be quoted for the other.

KRAS carries a scored cell of its own because of scope Amendment 2 (the gene is the unit of scope;
KRAS and MYC appear by name in the primary table or figure of every phase). MYC enters this phase
through the structure and A2 tables only: its single structural match, 6YY4, is a close variant
by sequence that **is not a MYC construct**, so MYC is reported, not docked — recorded here
rather than quietly dropped.

**Programs** `[VERIFIED]` — smina (Oct 15 2019 build, AutoDock Vina 1.1.2 lineage), scoring
functions `vinardo` and `vina`, exhaustiveness 8, 9 modes, box = the whole nucleic acid + 8 Å
(`--autobox_ligand <receptor> --autobox_add 8`), i.e. **blind to the binding site**. Redocking ran
three fixed seeds per complex per scoring function; each scored cell ran one (see §7). AutoDock
Vina 1.2.5 is also installed and was not needed.

**Declared method deviations, both limitations and not satisfied requirements:**

- `[VERIFIED]` **rDock/RxDock could not be built in this container** (no conda, no toolchain), so
  the plan's "rDock alongside Vina, both reported" is met with **two scoring functions inside one
  program's search**, which is a weaker check: it varies the score while holding the search
  engine fixed. This is a limitation of the run, not a substitution that satisfies the plan.
- `[VERIFIED]` **DSSR and ElTetrado are not available** (x3dna-dssr is licence-gated), so region
  labels come from a geometric tetrad finder written for this phase and committed with it. See §6
  — it did not pass its own validation, and the region analysis is reported as failed.

---

## 2. Redocking validation — can the program reproduce a known pose?

`prereg.md` §3 asked for heavy-atom RMSD of each redocked co-crystallised ligand against its
deposited pose, accepting under 2.0 Å, and **pre-stated that fewer than half would clear it**,
with a slide or rotation across the correct face as the predicted failure mode.

Two corrections were made to this test after it first ran, both before any number was read as a
result, and both recorded because each moved the test in the direction of being fairer to the
method:

1. `[VERIFIED]` **RDKit's `removeHs=True` does not remove hydrogens when `sanitize=False`**, so
   the first RMSDs were hydrogen-weighted. Hydrogens are now stripped explicitly.
2. `[VERIFIED]` **RMSD is now taken against the nearest deposited copy.** Three of the five
   redockable complexes hold two symmetry-related copies of the ligand in two symmetry-related
   sites; measuring against one copy charged the program ≈11 Å for choosing the equivalent site
   at the other end of the quadruplex. Which copy matched is recorded in the table.

A third structure was replaced outright: `[VERIFIED]` **3MIJ's deposited file holds one 12-nt
strand of a bimolecular quadruplex** — the tetrad finder returns zero tetrads in it and the
acridine R14 sits at an interface that file does not contain. The same entry's **first biological
assembly** (both strands, 4 K⁺, both copies of R14) was fetched and prepared as `3MIJ_asm1`; the
finder returns the published 3 tetrads in it. The asymmetric unit is kept in the receptor table,
marked, and is not docked.

`[VERIFIED]` **48 redocking runs: 5 complexes × their deposited copies × 2 scoring functions ×
3 seeds.** `tables/phase3_redock_rmsd.csv`.

| Entry | Ligand | Heavy atoms | Runs | Top-pose RMSD (Å), min–max (median) | Best of 9 poses, min | Same region label |
|---|---|---|---|---|---|---|
| 7X8M (KRAS) | berberine | 25 | 12 | 0.44–8.07 (1.79) | 0.44 | 12/12 |
| 7X8O (KRAS) | coptisine | 24 | 12 | 0.24–8.79 (3.92) | 0.24 | 12/12 |
| 6JWD (RET) | berberine | 25 | 6 | 6.21–7.61 (6.93) | 6.21 | 6/6 |
| 6JWE (RET) | colchicine | 29 | 6 | 4.61–17.50 (11.11) | 4.06 | 6/6 |
| 3MIJ_asm1 (TERRA) | acridine R14 | 56 | 12 | 10.31–19.00 (12.22) | 5.68 | 11/12 |
| **All** | | | **48** | **median 7.17** | | **47/48** |

**`[VERIFIED]` 12 of 48 runs cleared 2.0 Å — fewer than half, as pre-stated.** The prediction
held in direction and was not generous: the 12 are concentrated in two of the five complexes, both
of them the same KRAS NMR system.

Three readings that the table supports and that matter for Phase 4:

- `[VERIFIED]` **The region label survives where the RMSD does not. 47 of 48 top poses land on the
  same region as the deposited ligand** — a terminal tetrad face in every case. This is the
  pre-registered failure mode, "a slide or rotation across the correct face", confirmed.
- `[VERIFIED]` **The failures are displacements, not rotations in place.** The top pose's centroid
  sits a median ≈7 Å from the nearest deposited copy's centroid
  (`tables/phase3_redock_pose_shift.csv`). The one near-miss of the kind docking is usually
  forgiven is 6JWD's berberine: centroid within 2.5 Å while RMSD is 6.2 Å, i.e. the right site
  with the wrong orientation.
- `[VERIFIED]` **The search is reproducible; the placement is simply wrong.** 6JWD gives
  6.21/6.21/6.24 Å across three seeds and 7.59–7.61 Å across the other scoring function's three.
  This is not a sampling failure that more exhaustiveness would fix.

`[VERIFIED]` **The two scoring functions are not equivalent, and the difference is large:**

| Scoring function | Runs under 2.0 Å | Median top-pose RMSD |
|---|---|---|
| `vina` | **10 / 24** | 4.70 Å |
| `vinardo` | 2 / 24 | 8.05 Å |

**This changed what was run next, and the change is recorded here because it was made before any
`vina` ranking number existed.** The gate had been set to run on `vinardo`. Leaving `vina` to the
end of the queue would have rested the phase's verdict on the scoring function that reproduces
poses worse by a factor of five. The job order was changed so that the gate cell and its decoy
also run under `vina`, each scored cell paired with a decoy in the same scoring function. Both
functions were named in `prereg.md` §2, so this is a reordering inside the registered protocol,
not an addition to it.

---

## 3. Score validation — the gate

`prereg.md` §4 fixed the threshold before the run: docking beats Phase 2 on a target only if its
AUPRC lift exceeds that target's Phase 2 `W-target` ECFP4 cell **converted to this set's base
rate** *and* its AUROC exceeds that cell's **seed maximum**, not its mean.

`[VERIFIED]` **All seven scored cells fail the gate.** `tables/phase3_gate.csv`,
`tables/phase3_score_validation.csv`.

| Cell | A2 | Receptor | Score fn | n | Base rate | AUROC [95% CI] | vs permuted null | AUPRC | Lift | Top 10% | Phase 2 AUROC seed max | Phase 2 lift converted | Gate |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **TERRA (primary)** | E2 | 2M18 | vinardo | 248 | 0.3952 | **0.3563** [0.284, 0.428] | **below**, p=0.0010 | 0.3347 | **0.847×** | 20.0% | 0.5396 | 1.082× | **FAIL** |
| TERRA, seed 2 | E2 | 2M18 | vinardo | 248 | 0.3952 | **0.3566** [0.287, 0.425] | **below**, p=0.0010 | 0.3117 | **0.789×** | 12.0% | 0.5396 | 1.082× | **FAIL** |
| TERRA | E2 | 2M18 | vina | 248 | 0.3952 | **0.3428** [0.271, 0.413] | **below**, p=0.0010 | 0.3123 | **0.790×** | 20.0% | 0.5396 | 1.082× | **FAIL** |
| TERRA | E2 | 3IBK | vinardo | 248 | 0.3952 | **0.3900** [0.318, 0.464] | **below**, p=0.0040 | 0.3376 | **0.854×** | 24.0% | 0.5396 | 1.082× | **FAIL** |
| CKIT | E3 | 2O3M | vinardo | 218 | 0.3119 | 0.5407 [0.454, 0.623] | inside, p=0.32 | 0.3320 | 1.064× | 31.8% | 0.6286 | 1.365× | **FAIL** |
| KRAS | E2 | 7X8M | vina | 236 | 0.3644 | 0.4575 [0.378, 0.540] | inside, p=0.28 | 0.3883 | 1.065× | 37.5% | 0.5448 | 1.099× | **FAIL** |
| KRAS | E2 | 6T2G | vinardo | 236 | 0.3644 | 0.5088 [0.426, 0.589] | inside, p=0.82 | 0.3953 | 1.085× | 45.8% | 0.5448 | 1.099× | **FAIL** |

95% CIs are 2,000-sample bootstraps over ligands; nulls are 2,000 label permutations, reported
two-sided because an AUROC *below* the null is a real result here and the pre-registered
one-sided test in docking's favour would have reported it as p = 1.

`[VERIFIED]` **The KRAS cell is the one that separates pose accuracy from ranking, and it was
placed there on purpose.** 7X8M is the receptor on which redocking *succeeded* — `vina`
reproduced the deposited berberine pose to 0.59–0.62 Å on five of six runs (§2) — so the search
and the placement are demonstrably right on this system. The same program's score on the same
receptor still cannot rank ROBIN's 86 KRAS hits: AUROC 0.4575, inside the permutation null, lift
1.065×, against Phase 2's ligand-only 0.5448 with no structure at all. **Getting the pose right
does not make the score informative.** KRAS carries a scored cell because scope Amendment 2 makes
the gene the unit of scope; it earned its place in the argument as well. KRAS's second structure,
6T2G — the one with K⁺ modelled, whose tetrad count the finder got wrong — gives 0.5088, squarely
inside its null (p = 0.82), and fails the same way.

Read in order:

- `[VERIFIED]` **On the pre-registered primary cell the score is inverted, not merely
  uninformative.** AUROC 0.3563 sits *below* the permutation null, whose central 90% runs
  0.438–0.563; the two-sided permutation p is 0.0010 over 2,000 label shuffles. An AUROC of 0.36
  is not noise around 0.5 — the compounds ROBIN calls TERRA binders score **worse** than the
  sampled non-binders, by 0.46 kcal/mol on the mean (−5.45 against −5.91).
- `[VERIFIED]` **The direction has a plain explanation and it is not about quadruplexes.** The
  TERRA hits are *smaller* than the sampled non-hits — 22.2 against 23.4 heavy atoms, MW 313
  against 329 — and Vina-family affinity grows with ligand size. Removing the linear size term
  from the score leaves AUROC 0.3819, still below 0.5, so size is part of the story and not all of
  it.
- `[VERIFIED]` **CKIT, the one E3 target with the exact construct solved, is not inverted — it is
  simply uninformative.** AUROC 0.5407 lies inside the null's 0.430–0.568, p = 0.32. It is the
  best cell in the phase and it still fails: Phase 2's ligand-only ECFP4 on the same target
  reaches 0.6286 at its seed maximum **using no structure at all**.
- `[VERIFIED]` **Changing the scoring function does not rescue it.** `vina`, which reproduces
  deposited poses five times better than `vinardo` (§2), ranks very slightly *worse*: 0.3428
  against 0.3563.
- `[VERIFIED, prediction scored]` `prereg.md` §4 pre-stated **lift 1.0–1.3× and AUROC 0.50–0.57**.
  Observed over the seven cells: lift 0.789–1.085× — **below the bottom of the stated range on all
  four TERRA cells**, inside it on CKIT and both KRAS cells; AUROC 0.343–0.541 — **below the stated
  range on five of the seven**, with only CKIT's 0.5407 and KRAS/6T2G's 0.5088 inside it. The
  prediction was right about the direction of the verdict and **too generous about its size**; it
  is recorded as such, not as met.

---

## 4. Controls

Both controls were named in `prereg.md` §4 as "the thing that could embarrass this phase", with
the consequence written out: *"If heavy-atom count ranks hits as well as the docking score does,
the docking contributed nothing, and that sentence goes in the abstract of `results.md`."*
`[VERIFIED]` **It does, and the sentence is in §0.**

### Control 1 — ligand size alone, on the identical split

`tables/phase3_controls.csv`, `tables/phase3_property_baselines.csv`.

| Cell | Docking score AUROC | Heavy-atom count AUROC | Docking score, size term removed | ρ(score, heavy atoms) |
|---|---|---|---|---|
| TERRA 2M18 vinardo | 0.3563 | 0.4054 | 0.3819 | 0.379 |
| TERRA 2M18 vina | 0.3428 | 0.4054 | 0.3683 | 0.565 |
| TERRA 3IBK vinardo | 0.3900 | 0.4054 | 0.4181 | 0.412 |
| CKIT 2O3M vinardo | 0.5407 | **0.5407** | 0.5301 | 0.368 |
| KRAS 7X8M vina | 0.4575 | 0.4174 | 0.4959 | 0.396 |
| KRAS 6T2G vinardo | 0.5088 | 0.4174 | 0.5283 | 0.235 |

`[VERIFIED]` **On CKIT, counting the ligand's heavy atoms ranks the hits exactly as well as
docking them does: AUROC 0.540686 either way.** The two are not the same ranking — they correlate
only ρ = 0.368 — so this is one rank sum reached twice (Mann–Whitney U = 5,515 for both), a
coincidence rather than a duplicated column, and it was checked as such at full precision. On
TERRA, heavy-atom count is *better* than the docking score (0.4054 against 0.3563 and 0.3428),
though both are below 0.5.

`[VERIFIED, declared post hoc]` Because the size control came back below 0.5 — the hits are
*smaller* than the sampled non-hits, which was not anticipated — three further trivial properties
were scored on the identical split: molecular weight, rotatable-bond count, and ligand efficiency
(−affinity per heavy atom). `tables/phase3_property_baselines.csv`, where they carry a `post_hoc`
column. They are not part of the gate and do not change it.

**`[VERIFIED]` On all three targets, some property a chemist could count on a napkin out-ranks the
docking score:**

| Target | Docking score AUROC | Best trivial property | Its AUROC |
|---|---|---|---|
| TERRA | 0.3563 / 0.3428 / 0.3900 | rotatable-bond count | **0.5566** |
| CKIT | 0.5407 | molecular weight | **0.5690** |
| KRAS | 0.4575 / 0.5088 | ligand efficiency | **0.5704 / 0.5765** |

On TERRA, rotatable-bond count out-ranks the docking score by 0.20 AUROC and is the **only** score
in the whole phase that puts TERRA hits above chance at all. None of these three properties is
impressive in absolute terms — 0.55–0.57 — and that is the point: the docking score does not
reach even that.

### Control 2 — the decoy receptor

The same ligands docked into **1CSL, the Rev-response-element high-affinity site — one of ROBIN's
own 21 non-quadruplex RNA targets**, so these compounds were screened against it too.

| Comparison | AUROC, quadruplex | AUROC, decoy | Gap | ρ between the two score sets |
|---|---|---|---|---|
| TERRA, **vinardo**, 2M18 vs 1CSL | 0.3563 | 0.3518 | **0.0045** | **0.721** |
| TERRA, **vina**, 2M18 vs 1CSL | 0.3428 | 0.3337 | **0.0091** | **0.858** |
| TERRA, **vinardo**, 3IBK vs 1CSL | 0.3900 | 0.3518 | **0.0382** | **0.684** |
| CKIT, **vinardo**, 2O3M vs 1CSL | 0.5407 | 0.5077 | **0.0330** | **0.657** |
| KRAS, **vina**, 7X8M vs 1CSL | 0.4575 | 0.4087 | **0.0488** | **0.655** |
| *for comparison:* vinardo vs vina, **both into 2M18** | 0.3563 | 0.3428 | 0.0135 | **0.562** |

`[VERIFIED]` **The sharpest single result in this phase.** Change one thing at a time on the
TERRA cell and rank-correlate the score with the original — the hierarchy is unambiguous:

| What changes | ρ with the original ranking |
|---|---|
| the random seed, nothing else | **0.880** |
| the **receptor**, quadruplex → non-quadruplex RNA (`vinardo`) | 0.721 |
| the **receptor**, quadruplex → non-quadruplex RNA (`vina`) | 0.858 |
| the **scoring function**, same receptor | **0.562** |

**Changing what you dock into perturbs the ranking less than changing the scoring function you
score it with.** A score that moves more when you swap `vinardo` for `vina` than when you swap a
G-quadruplex for something that is not one is a property of the ligands, not a recognition event.

> **Scope correction, 2026-12-21 re-run.** Everything in this control is the **Vina family**.
> The re-run ran the same decoy control under rDock and got ρ = −0.03 to 0.30 for the same
> receptor swap, against 0.655–0.858 here: rDock's ranking **is** receptor-dependent. The
> sentence above holds where it was measured and **does not generalise to docking as such**.
> See §9.5.
The AUROC gap between target and decoy is
0.0045–0.0488 across the five pairs — inside or barely outside any reasonable noise band, each one
smaller than the bootstrap CI on either cell it compares, and in every pair the decoy sits inside or
below the null as well. KRAS shows the largest gap (0.0488) and CKIT the one case where the decoy
is nearest to chance (0.5077 against the quadruplex's 0.5407).

A second reading of the same two tables, worth keeping separate: `[VERIFIED]` **the docking score's
dependence on ligand size varies more between receptors than its ranking does.** ρ(score, heavy
atoms) is 0.379 for TERRA into 2M18 but 0.715 for the same ligands and scoring function into
1CSL; for KRAS, 0.396 into 7X8M and 0.711 into 1CSL. The receptor changes *how much of the score
is size*, and still does not change *which compounds come out on top*.

---

## 5. Multi-structure stability

`prereg.md` §5 asked for the Spearman correlation between per-ligand scores across two structures
of the same target, **reported next to the same correlation against the decoy receptor**, because
"only the gap between them says anything about the target". It pre-stated ρ ≈ 0.6–0.85 and warned
that the number would look reassuring and would not be.

`[VERIFIED]` TERRA's 248 ligands, `vinardo`, scored against both retained TERRA structures:

| Pair | What differs | ρ |
|---|---|---|
| 2M18 vs **3IBK** | two structures of the **same target** | **0.728** |
| 2M18 vs **1CSL** | quadruplex vs a **non-quadruplex RNA** | **0.721** |
| | **gap** | **0.007** |

`[VERIFIED, prediction scored]` **ρ = 0.728 falls inside the pre-stated 0.6–0.85, and the gap
against the decoy is 0.007.** Two different experimental structures of the same quadruplex agree
with each other no better than one of them agrees with a non-quadruplex RNA duplex. The warning
written into `prereg.md` before the run was the right one: the correlation is carried by what the
ligands are, not by what they are docked into.

`[VERIFIED]` 3IBK's own gate cell is in §3: AUROC 0.3900, below the null (p = 0.0040), lift
0.854×. The second structure neither rescues the target nor contradicts the first.

`[VERIFIED]` KRAS also has two structures, and its pair says the same thing with the confound
named: 7X8M vs 6T2G gives ρ = 0.490, but **the scoring function differs there as well as the
structure** (`vina` and `vinardo` respectively), so that number mixes the two effects and is not a
clean structure-pair figure. What is clean on KRAS is the decoy comparison at fixed scoring
function: 7X8M vs 1CSL, both `vina`, ρ = 0.655 — *higher* than the cross-structure 0.490.

---

## 6. Pose region classification — reported as FAILED

> **Added in the re-run:** 7X8M was put to the same test and **passed** — Wang et al. 2022
> (Nat Commun 13:6016, doi:10.1038/s41467-022-33761-4) describe each berberine stacking over one
> of "the two external G-tetrads", i.e. a three-layer fold, and the finder returns 3. 7X8M
> therefore joins the validated set, which is what lets KRAS carry a region claim at all
> (§10, §11). 2M18, 6T2G and 1MYQ still disagree and stay barred, with no region claim made for
> any of them. The criteria were not touched.

`prereg.md` §6 fixed this in advance: the geometric tetrad finder is validated against entries
whose tetrad count is independently known from their own publications, and **"if it disagrees
with any of them, the region analysis is reported as failed rather than patched until it
agrees."**

`[VERIFIED]` It disagrees with three of ten. `python3 -I scripts/phase3_regions.py validate
receptors/`:

| Entry | Found | Published | Verdict | Source for the published count |
|---|---|---|---|---|
| 1CSL | 0 | 0 | OK | RRE high-affinity site, an RNA duplex — the negative control |
| 2M27 | 3 | 3 | OK | Nucleic Acids Res 41:10584 (2013) |
| 2O3M | 3 | 3 | OK | J Am Chem Soc 129:4386 (2007) |
| 3IBK | 3 | 3 | OK | Nucleic Acids Res 38:5569 (2010) |
| 3MIJ_asm1 | 3 | 3 | OK | J Am Chem Soc 133:2721 (2011) |
| 4WO2 | 6 (= 3 × 2 chains) | 3 per chain | OK | c-kit1 native crystal |
| 7SXP | 3 | 3 | OK | Cell Chem Biol 30:643 (2023) |
| **1MYQ** | **0** | **1** | **MISMATCH** | J Mol Biol 313:255 (2001) |
| **2M18** | **5** | **6** | **MISMATCH** | Biochemistry 52:2176 (2013), doi:10.1021/bi301606u |
| **6T2G** | **2** | **3** | **MISMATCH** | Nucleic Acids Res 48:9336 (2020) |

`[INFERRED]` The three failures share a pattern: each is an entry in which a layer takes part in a
**non-canonical pairing** — 1MYQ's G(:A):G(:A):G heptad, 2M18's A·(G·G·G·G)·A hexads at the
5′-end layer of each block, 6T2G's bulged snapback. The finder recovers canonical stacked
three-layer cores and misses layers that are not purely G:G:G:G. That is a description of the
failure, not a repair: the criteria were fixed before use and **were not tuned to make these
agree**.

**Consequence, applied:** `2M18 is the gate receptor and is one of the three failures`, and the
layers it misses are precisely the terminal ones a region analysis depends on. **No region claim
is made for the gate cell.** Labels were computed where the finder matched its reference
(2O3M, 4WO2, 3IBK, 3MIJ_asm1, and 1CSL's zero) and are in `tables/` for Phase 4b to check against
DSSR, but **no finding in this phase rests on them**, and Phase 4b must run DSSR rather than
inherit them.

`[VERIFIED]` For the record, and for Phase 4b to check against DSSR, the labels that were computed
on the two validated receptors that carry a full docking job
(`tables/phase3_pose_regions_*.csv`, top pose of each ligand):

| Job | Receptor | Terminal tetrad | Loop | Flank | Groove | Tetrad-face stacked |
|---|---|---|---|---|---|---|
| CKIT, 2O3M | c-kit1 NMR | 19.7% | **73.9%** | 4.6% | 1.8% | 33.0% |
| TERRA, 3IBK | bimolecular crystal | **68.1%** | 1.6% | 29.4% | 0.8% | 83.5% |

`prereg.md` §6 expected "a tetrad-face majority". `[VERIFIED]` **It holds on one receptor and not
on the other** — 83.5% stacked on 3IBK against 33.0% on 2O3M, where the top pose lands in the loop
region for three ligands in four. **Nothing is concluded from either column.** `prereg.md` §0 bars
a tetrad-stacking majority in advance from being cited as support for the mechanism, the finder
failed its own validation above, and these two receptors disagree with each other by 48
percentage points — which is itself the caution Phase 4b needs: *which* structure of a target you
dock into decides where the poses land.

One fault found in the finder's wiring, fixed, and worth carrying forward:
`[VERIFIED]` **`cmd_validate` was reading `<PDB>.pdb`, Open Babel's protonated output, instead of
`<PDB>_heavy.pdb`.** Open Babel's PDB writer renames residues — 7SXP's whole chain became `UNL`,
4WO2's and 6T2G's `UNK` — so the guanine lookup matched nothing and the finder appeared to be
broken on four entries that it in fact handles correctly (4WO2 6, 7SXP 3, 3IBK 3, 6T2G 2). This
is the same class of bug as Phase 1's hard-coded block boundary: **a file-naming assumption that
fails silently rather than loudly.**

---

## 7. What this phase does not establish

- `[INFERRED]` **It does not show that these compounds do not bind quadruplexes.** It shows that
  a Vina-family score computed on a blind box over a deposited structure does not rank ROBIN's
  hits. The screen's label has no site resolution (Phase 4x §0), so some fraction of the hits
  did not touch the quadruplex at all, and a scoring function cannot be blamed for failing to
  rank a label that is partly about something else.
- `[INFERRED]` **It does not test the plan's rDock arm.** Two scoring functions in one search
  engine is not two programs.
- `[VERIFIED]` **The pre-registered comparator does not share a negative class with this phase.**
  Phase 2's `W-target` negatives are the other 661 G4 binders — a hard negative set. This phase's
  negatives are random library compounds that are not hits on the target, overwhelmingly
  compounds that bind nothing. Ranking hits against random library compounds is the **easier**
  task, so the pre-registered bar was, if anything, lenient. A failure against a lenient bar is
  still a failure; a pass would have needed this weighed.
- `[INFERRED]` **One conformer per ligand** was handed to the search. Torsions are searched by the
  program; ring conformation is not. Recorded as a limitation, not hidden.
- `[VERIFIED]` **No claim here touches an E0 target.** MTOR, RB1 and AKTIP were not docked.
- `[VERIFIED]` **Three of the eight E2+ targets have no scored cell here.** NRAS, VEGF, BCL2,
  MYC_Pu22 and MYB carry prepared receptors in `tables/phase3_receptors.csv` but no docking job:
  the gate asked for the target with the most hits, and when it failed on that one, on the one E3
  target, and on KRAS, docking five more targets would have bought a longer table and no new
  verdict. Compute was spent on the controls instead, which is where the pre-registration put the
  weight. The remaining cells are in `scripts/phase3_dock.py`'s job list, in priority order, for
  anyone who wants them.
- `[VERIFIED]` **Run-to-run variation is bounded on the gate cell and only there.** A second seed
  on TERRA/2M18/`vinardo` gives AUROC 0.3566 against seed 1's 0.3563 — a difference of 0.0003 —
  with ρ = 0.880 between the two rankings. So the verdict is not a seed artifact. But **the top of
  the list is much less stable than the global metric**: top-decile precision is 0.200 on seed 1
  and 0.120 on seed 2, both far below the 0.3952 base rate. The other scored cells ran one seed
  each. The permutation null and the bootstrap CI in §3 bound the sampling error of the *metric*,
  not the program's run-to-run variation.

---

## 8. Consequences, as pre-registered

`prereg.md` §4 fixed both branches before the run. On the failing branch:

- **Phases 4, 4b and 4c do not run on docked-pose *scores*.**
- **Contact geometry may still be used**, because geometry and score are separate claims: a pose
  can be a reasonable guess at where a ligand sits while its score is useless for ranking. This
  carries its own pre-registered limit — geometry from a scoring function that cannot rank is
  **a hypothesis generator for Phase 4b, never evidence**.
- The mechanism arm's primary dependent variable stays fold selectivity, not within-fold
  preference, and the headline stays the mechanism as a declared case study (decided 2026-12-16,
  not reopened here).

**After the re-run, two of these need a word added** (§9–§11):

- The score consequence now rests on **two scoring-function families**, Vina and rDock, the
  second of them parameterised for nucleic acids. **E-C1 is contradicted and E-C2's branch is
  open**: rDock clears the unchanged gate on KRAS/6T2G (§9.3), one gate cell of five. The verdict
  therefore reads "docking as run here cannot rank these labels, with one named exception",
  not "docking cannot rank these labels". The score ban in Phases 4, 4b and 4c stands as the
  working rule, with that cell named as the single place a re-test would start — and with the
  controls beside it in §9.3, which show heavy-atom count and ligand efficiency reaching the
  same place on the same ligands.
- "Contact geometry may still be used" stands, with a measured limit it did not have before:
  per-ligand placement **does not reproduce between two structures of the same target**
  (§10). A geometry hypothesis for Phase 4b must therefore name the single structure it came
  from, and must not be stated as a property of the target.

---

## 9. The rDock arm — the second scoring function the plan always called for

Pre-registered in `prereg.md` Addendum C, committed before RxDock was installed, with C.2.1 and
C.2.3 added before any rDock score existed. **The §4 gate threshold is unchanged**: a cell passes
only if it beats Phase 2's per-target `W-target` ECFP4 AUROC **seed maximum** *and* that model's
lift converted to the docked set's base rate.

### 9.1 Why this arm exists, and the correction behind it

`ROBIN_session_context.md` §5b asks for two scoring functions, "rDock and Vina, both reported".
The 2026-12-21 run used only the Vina family, because rDock had been recorded here as
unbuildable. **That record was wrong**: the network allowlist reaches `conda.anaconda.org`, and
RxDock 0.1.0 (bioconda, the rDock 2013.1.1 lineage) installs and runs in this container. Until
now the Phase 3 verdict was a claim about Vina-family scores, not about docking. [VERIFIED]

rDock is the right second program and not an arbitrary one: its intermolecular function was
parameterised for **nucleic-acid** targets, with an explicit aromatic-stacking term — the very
interaction the mechanism arm is about (Morley & Afshar 2004; Ruiz-Carmona et al. 2014,
doi:10.1371/journal.pcbi.1003571).

### 9.2 Before any ligand was docked: rDock cannot find a cavity on half these structures

rDock needs a cavity; it cannot be handed a box. Running its blind two-sphere mapper at the
documented defaults over each whole receptor gives: [VERIFIED]

| receptor | target | cavities | total volume |
|---|---|---|---|
| 2M18 | TERRA | 0 | **none** |
| 3IBK | TERRA | 0 | **none** |
| 7X8M | KRAS | 0 | **none** |
| 6T2G | KRAS | 1 | 276 Å³ |
| 2O3M | CKIT | 4 | 585 Å³ |
| 4WO2 | CKIT | 8 | 1695 Å³ |
| 1CSL | non-G4 decoy | 1 | 1031 Å³ |

Raising `large-sphere-radius` through 5, 6 and 8 Å leaves 2M18 at zero, so this is not a
threshold to nudge: the two-sphere method finds no enclosed volume on a convex quadruplex rod.
**1CSL, the only non-quadruplex receptor in the set, has a larger detected cavity than four of
the six quadruplexes** — all three that have none at all are quadruplexes, and only CKIT's two
structures exceed it. Consistent with these quadruplex surfaces not being pockets, and reported
as a cavity observation, not as evidence about binding.

> **E-C6 as worded is false, and is corrected here rather than quietly dropped.** C.2.1 wrote
> "the only non-quadruplex receptor in the set has the **largest** detected cavity of all". The
> table it was written under already showed 4WO2 at 1,695 Å³ against 1CSL's 1,031 Å³, so the
> superlative was wrong when it was written. The claim the data support is the narrower one
> above.

Two consequences, both fixed in writing before the run (C.2.1):

- **2M18, the pre-registered primary receptor, is unscorable under rDock.** It has no cavity, and
  §6 bars deriving a site from its tetrads because the finder disagreed with its published count.
  TERRA's rDock cell runs on **3IBK** instead, whose `vinardo` cell already exists, so the two
  arms meet on the same receptor.
- Cells on a receptor with no cavity use a **declared site-placement cavity** at rDock's own
  documented reference-ligand recipe, and are labelled that way everywhere: `kras_7x8m` on the
  **deposited berberine**, `terra_3ibk` on the four guanines of its **terminal tetrad**. Those
  sites are *larger* than the blind ones (3,015 Å³ and 1,445 Å³), which if anything favours them.

### 9.3 The gate under rDock: four gate cells of five fail, and one passes

`-n 5` runs per ligand, rDock's documented virtual-screening setting (C.2.3; the cut from 50 was
made on measured run time alone, before any score existed, and carries its own convergence cell).
Ranking variable `rxdock.score`, best of the runs, declared before any output was read. [VERIFIED]

**Five gate cells**, on three targets. The three **decoy-receptor controls** are cells too and are
in the same CSV, but they are scored against a receptor that is not a quadruplex, so they are not
gate cells and are reported in §9.5. Two further rows repeat a gate cell with one thing changed.

| cell | role | cavity | n | base rate | AUROC (95% CI) | permutation null | lift | Phase 2 bar | **gate** |
|---|---|---|---|---|---|---|---|---|---|
| KRAS 6T2G | gate | blind | 236 | 0.364 | **0.6125** (0.537–0.688) | 0.432–0.565, p=0.006 | 1.367× | 0.5448 / 1.055× | **PASS** |
| KRAS 7X8M | gate | placed (deposited ligand) | 236 | 0.364 | **0.5352** (0.460–0.608) | 0.437–0.563, p=0.352 | 1.122× | 0.5448 / 1.055× | FAIL |
| CKIT 2O3M | gate | blind | 218 | 0.312 | **0.4501** (0.369–0.536) | 0.432–0.569, p=0.255 | 1.023× | 0.6286 / 1.2715× | FAIL |
| CKIT 4WO2 | gate | blind | 218 | 0.312 | **0.4661** (0.382–0.547) | 0.430–0.569, p=0.410 | 0.960× | 0.6286 / 1.2715× | FAIL |
| TERRA 3IBK | gate | placed (terminal tetrad) | 248 | 0.395 | **0.4595** (0.386–0.538) | 0.440–0.561, p=0.266 | 1.031× | 0.5396 / 1.0376× | FAIL |
| KRAS 6T2G | *repeat: 2nd seed* | blind | 236 | 0.364 | **0.5867** (0.507–0.662) | 0.434–0.562, p=0.025 | 1.354× | 0.5448 / 1.055× | **PASS** |
| CKIT 2O3M | *repeat: 50 runs/ligand* | blind | 218 | 0.312 | 0.4862 (0.409–0.569) | 0.433–0.568, p=0.761 | 1.051× | 0.6286 / 1.2715× | FAIL |

**E-C1 predicted AUROC 0.45–0.60 and lift 0.9–1.2× on every cell.** Four of the five gate cells
land inside both bands; KRAS/6T2G lands outside both, at 0.6125 and 1.367×. So E-C1 is right
about the shape of the arm and **wrong about its "every cell" claim**, and it is reported that way.

**KRAS on 6T2G clears both halves of the threshold, and E-C2's branch is therefore open.**
AUROC 0.6125 against the 0.5448 bar, lift 1.367× against 1.055×, two-sided permutation p = 0.006, and its
top decile is 54% binders against a 36.4% base rate. Addendum C.3 wrote this branch before
the run: **the Phase 3 verdict no longer reads "docking cannot rank these labels" without
naming this cell.** It is reported as a pass.

Five things belong beside it, and none of them is a re-decided gate — the threshold was fixed in
§4 and is not raised now that a cell has cleared it:

1. **It is one gate cell of five, scored with no correction for having scored five.** At five
   cells, one nominal pass at p ≈ 0.006 is suggestive and is not on its own a result.
2. **§4's pre-registered heavy-atom control nearly reproduces it.** On the same 236 ligands,
   simply preferring *smaller* ligands gives AUROC 0.5826, and ligand efficiency — `rxdock.score`
   divided by heavy-atom count — gives **0.6188, higher than the docking score itself**. This is the
   same pattern §4 reported for every Vina cell, now with the sign flipped: rDock's total score
   is anti-correlated with ligand size here (ρ = -0.6593), where Vina's was positively correlated.
3. **A post-hoc check, labelled post hoc in the table and here:** removing the linear dependence
   on heavy-atom count leaves AUROC 0.5331, which would not clear the same two thresholds. That is
   context for how much of the pass is size, not a second verdict. This analysis was **added
   after the pass was seen**, and `prereg.md` **C.2.4** records that, along with the second seed
   below — neither re-decides the gate.
4. **6T2G is not the wild-type promoter quadruplex.** It is the KRAS32R **G25T point mutant**
   conformer (Marquevielle et al., Nucleic Acids Res 48:9336, 2020,
   doi:10.1093/nar/gkaa387), chosen in that work to lock a single fold, and its tetrad count
   disagrees with its own publication under this phase's finder (2 against 3, §6), so no region
   claim is made for it anywhere.
5. **The same receptor under `vinardo` gives AUROC 0.5088 and fails.** Whatever 6T2G's cell is
   measuring, it is not a property of the structure that both programs can see.

A sixth belongs with them and points the other way: **the cell is not reproduced by its decoy**
(§9.5). Docking the same compounds into a non-quadruplex RNA gives 0.5177, 0.0948 below the real
structure — the largest such gap anywhere in the phase, though still inside the error bar the
phase set in advance.

**The second seed passes too, and it weakens point 2, not point 1.** A second seed on this cell
alone was queued the moment the pass appeared, as §3 did for the Vina gate cell, and is recorded
as added-after-the-result in C.2.4. It gives AUROC
0.5867 (0.507–0.662), lift 1.354×, two-sided p = 0.025 — **also a pass** — and the two seeds' score
vectors correlate at ρ = 0.8525, close to the 0.880 §3 measured for the Vina gate cell. **The pass
is not a seed artifact.** But on seed 2 "prefer smaller ligands" scores 0.5826 against the docking
score's 0.5867, which is no difference worth reading, and the post-hoc size-removed figure falls to
0.4789 (lift 1.002×) from seed 1's 0.5331. Across the two seeds, the reproducible part of this cell
is the part that ligand size already accounts for. [VERIFIED, `tables/phase3_rdock_replicates.csv`]

**C.2.3's promised convergence check, and what it costs to have cut the search.** The search was
cut from 50 runs per ligand to 5 on measured run time, before any score existed; C.2.3 committed
to running one cell both ways and reporting it. CKIT/2O3M at 50 runs: **AUROC 0.4862 against
0.4501 at 5 runs, rank correlation ρ = 0.776.** Ten times the search is **not** the same ranking —
it perturbs the order slightly more than changing the random seed does (ρ = 0.8525) — so `-n 5` is
a real limitation and is named as one. It does not change this cell's verdict: 0.4862 against a
0.6286 bar, lift 1.051× against 1.2715×, still inside its own null (p = 0.76). A 50-run arm would
cost about 13 hours a cell and, on the one cell measured, would buy the same answer.
[VERIFIED, `tables/phase3_rdock_replicates.csv`]

The other four gate cells:

- **KRAS/7X8M with its cavity placed on the published berberine site: AUROC 0.5352, lift 1.122×.** It
  clears the lift half of the gate and misses the AUROC half, and the gate needs both. It also
  sits inside its own permutation null (p = 0.3518). Putting the search exactly where the published
  ligand binds is the most favourable thing that can be done to a docking score here.
- CKIT fails on both of its structures, and 4WO2's lift (0.9601×) is **below** its own base rate.
- TERRA/3IBK fails at 0.4595 and is beaten by its own decoy (§9.5).
- Three of the four failing gate cells sit below their null's median and one above; none is
  significantly displaced from it (p ≥ 0.25, two-sided).

**And the sharpest number in the table is not a docking number at all.** On TERRA's 248 ligands,
"prefer smaller molecules" scores AUROC 0.5946 — above TERRA's own Phase 2 bar of 0.5396, which no
docking cell on that target reaches. The pre-registered gate is cleared by heavy-atom count.

### 9.4 E-C3 is contradicted on two cells of three

E-C3 predicted that the two programs would agree with each other **less** than either agrees with
heavy-atom count. Measured on the same ligands and the same receptor: [VERIFIED]

| receptor | ρ(rDock, Vina) | ρ(rDock, heavy atoms) | ρ(Vina, heavy atoms) | E-C3 |
|---|---|---|---|---|
| CKIT 2O3M | -0.172 | -0.619 | +0.367 | held |
| KRAS 7X8M | +0.426 | +0.144 | +0.396 | **contradicted** |
| TERRA 3IBK | +0.472 | +0.218 | +0.412 | **contradicted** |

The prediction's first half holds everywhere — ρ(rDock, Vina) is below 0.6 on every cell — but its
second half fails on KRAS and TERRA, where the two programs track each other better than either
tracks size. **Reported as a failed prediction, not softened.** What survives is narrower and
still useful: two docking programs that were built for different targets, searching sites that
differ in volume by fivefold, produce rankings that share at most a fifth of their variance
(ρ ≤ 0.47) — and on CKIT they lean in **opposite** directions (ρ = −0.17). A quantity that two
careful implementations of the same physics disagree about this much is not measuring the thing
the labels record.

### 9.5 The decoy receptor under rDock — and where §4's sharpest claim stops

§4's Control 2 docked each target's ligands into **1CSL**, one of ROBIN's own non-quadruplex RNA
targets, and found that swapping the receptor barely moved the Vina ranking. The same control,
same ligands, same program and settings, under rDock: [VERIFIED, `tables/phase3_rdock_decoy.csv`]

| pair | AUROC, quadruplex | AUROC, decoy | gap | ρ between the two score sets |
|---|---|---|---|---|
| KRAS, 6T2G vs 1CSL | **0.6125** | 0.5177 | **+0.0948** | **0.202** |
| KRAS, 7X8M vs 1CSL | 0.5352 | 0.5177 | +0.0175 | 0.252 |
| TERRA, 3IBK vs 1CSL | 0.4595 | 0.5044 | **−0.0449** | 0.102 |
| CKIT, 2O3M vs 1CSL | 0.4501 | 0.5342 | **−0.0841** | 0.302 |
| CKIT, 4WO2 vs 1CSL | 0.4661 | 0.5342 | **−0.0681** | −0.026 |
| *Vina arm, for comparison:* KRAS 7X8M vs 1CSL | 0.4575 | 0.4087 | +0.0488 | **0.655** |
| *Vina arm:* TERRA 2M18 vs 1CSL (`vina`) | 0.3428 | 0.3337 | +0.0091 | **0.858** |

**In three of the five rDock pairs the decoy wins**, by up to 0.084 — a non-quadruplex RNA ranks
these compounds better than the quadruplex they were screened against. Against that background,
two more things follow, and they point opposite ways.

**The cell that passed is not reproduced by its decoy.** KRAS/6T2G beats the non-quadruplex
receptor by 0.0948 AUROC — about twice the largest gap anywhere in the Vina arm, and the only
rDock pair where the quadruplex is clearly ahead — so whatever the pass is, docking the same
compounds into something that is not a quadruplex does not produce it. **But by the convention §4
itself used, that gap still does not clear the bar**: the bootstrap CI is 0.15 wide on each cell,
so 0.0948 is 63% of it where the Vina gaps were 3–32%. Larger, in the right direction, and still
inside the noise band the phase declared in advance. It is reported that way, not as a clean
separation.

**§4's sharpest sentence is a Vina-family property, not a property of docking.** That sentence —
*changing what you dock into perturbs the ranking less than changing the function you score with*
— rests on ρ = 0.655–0.858 between a quadruplex and a non-quadruplex receptor. Under rDock the
same swap gives **ρ = −0.03 to 0.30** over five pairs. rDock's ranking **is** strongly
receptor-dependent; it simply
still fails to track the labels. The claim stands for the Vina family, where it was measured, and
**must not be generalised to docking as such**. §4's wording is corrected to say so. [VERIFIED]

## 10. Pose geometry across a target's structures — E-C4 falsified

§5 asked whether two structures of one target give the same score *ranking*, and found the gap
over the decoy baseline to be 0.007. Addendum C.4 asked the separate question: do they put the
**same ligand in the same place**? E-C4 predicted yes — within-target region agreement ≥ 0.60
against ≤ 0.45 for a decoy — as the falsifiable form of Phase 3's "pose geometry partly
survives".

`ckit_4wo2_vinardo_s1` was run to completion for this (218 ligands, 2,553 s), giving CKIT two
structures under the same scoring function, and 7X8M was validated against its published
three-tetrad fold so that KRAS could be tagged at all. [VERIFIED]

**Where the top pose lands, per receptor** (share of each cell's ligands):

| receptor | terminal tetrad face | loop | 5′/3′ flank | groove / backbone |
|---|---|---|---|---|
| KRAS 7X8M | **94.1 %** | 3.8 % | 1.7 % | 0.4 % |
| TERRA 3IBK | **68.2 %** | 1.6 % | 29.4 % | 0.8 % |
| CKIT 2O3M | 19.7 % | **73.9 %** | 4.6 % | 1.8 % |
| CKIT 4WO2 | **0 %** | **91.7 %** | 0 % | 8.3 % |
| 1CSL (decoy) | — | — | — | — (100 % no tetrad) |

**The agreement test:**

| pair | n | observed agreement | labels shuffled (median) | p |
|---|---|---|---|---|
| CKIT 2O3M vs 4WO2 | 218 | **0.674** | **0.679** | 0.79 |

**E-C4 is falsified.** The two CKIT structures agree on 67 % of ligands, which sounds high and is
exactly what the two cells' own region mixes produce by chance: both are dominated by `loop`
(74 % and 92 %), so shuffling which ligand is which changes nothing (null median 0.679, 95th
percentile 0.693, observed 0.674). **Ligand by ligand, the placement is not reproducible between
two structures of the same target.** The decoy pairs are reported in the table for completeness
and carry nothing: 1CSL has no tetrad, so its only available tag is "no tetrad in receptor" and
agreement is 0 by construction, not by measurement.

What this does **not** overturn: §2's redocking result stands as written. Reproducing a
*deposited* ligand's own pose in its *own* structure is a different claim from reproducing a
screening library's placement across two structures, and the second now has a measured answer
where the first did not. The clean illustration is KRAS 7X8M, the one receptor where redocking
recovered the deposited berberine pose to 0.59–0.62 Å on 5 of 6 runs: **94 % of the library's top
poses land on its terminal tetrad face, and the score on that same receptor still cannot rank the
86 KRAS hits** (§3, and §9.3 under rDock). Consistent placement and useless ranking are not in
tension here; they are the phase's result.

## 11. Phase 4b region tags — the hypothesis generator, and E-C5

Run under §4's pre-registered failure branch: contact geometry may generate hypotheses for Phase
4b and docked-pose scores may not be used at all. **This is not evidence and is labelled so
wherever it appears**, because the pose being tagged was chosen by the score the gate failed on.

Top-pose region, split by ROBIN label, on validated receptors only: [VERIFIED]

| receptor | region | hits | non-hits | difference |
|---|---|---|---|---|
| CKIT 2O3M | loop | 79.4 % (n=68) | 71.3 % (n=150) | +8.1 pp |
| CKIT 2O3M | terminal tetrad face | 17.6 % | 20.7 % | −3.0 pp |
| KRAS 7X8M | terminal tetrad face | 94.2 % (n=86) | 94.0 % (n=150) | **+0.2 pp** |
| KRAS 7X8M | loop | 4.7 % | 3.3 % | +1.3 pp |
| TERRA 3IBK | terminal tetrad face | 64.3 % (n=98) | 70.7 % (n=150) | −6.4 pp |
| TERRA 3IBK | 5′/3′ flank | 35.7 % | 25.3 % | **+10.4 pp** |

**E-C5 predicted that no region would differ between the classes by more than 10 percentage
points. The largest observed difference is 10.4 pp (TERRA 3IBK, 5′/3′ flank), so the prediction
is marginally exceeded and is recorded as such** rather than rounded to "under 10". Every other
difference is ≤ 8.1 pp, and on KRAS — the receptor with the cleanest pose geometry in the phase —
the two classes are identical to 0.2 pp.

The deliverable here is the list of regions worth testing with real tools in Phase 4b (DSSR,
ElTetrado), not a result. One line is worth carrying forward: the only difference approaching a
real one is at TERRA's **flank**, not at a tetrad face, which is the opposite of what a
stacking-driven mechanism would predict and is exactly the kind of lead that needs a tool that
was not chosen by a failed score.

## 12. Files

| File | What it holds |
|---|---|
| `prereg.md` | the pre-registration, committed before anything ran |
| `scripts/phase3_prep_receptors.py` | receptor and cognate-ligand preparation |
| `scripts/phase3_prep_ligands.py` | ROBIN ligand sets, derived from the raw screen |
| `scripts/phase3_dock.py` | the checkpointing docking driver |
| `scripts/phase3_redock.py` | redocking validation, heavy-atom nearest-copy RMSD |
| `scripts/phase3_regions.py` | the geometric tetrad finder and its validation |
| `scripts/phase3_analyse.py` | score validation, controls and the gate decision |
| `scripts/phase3_rdock.py` | the rDock driver: cavities, shards, resume, cavity-probe |
| `scripts/phase3_rerun_analyse.py` | §9-§11, the re-run's gate, replicates and regions |
| `scripts/phase3_panels.py` | the three re-run panels |
| `tables/phase3_receptors.csv` | every prepared receptor, with its A2 grade |
| `tables/phase3_docking_scores.csv` | per-ligand scores, one row per (job, ligand) |
| `tables/phase3_score_validation.csv` | AUROC, AUPRC, base rate, EF, nulls, per job |
| `tables/phase3_property_baselines.csv` | trivial-property baselines on the same split |
| `tables/phase3_controls.csv` | the pre-registered controls |
| `tables/phase3_gate.csv` | the gate decision per target |
| `tables/phase3_redock_rmsd.csv` | redocking RMSDs, with the matched copy and region labels |
| `tables/phase3_redock_pose_shift.csv` | centroid shift of each redocked top pose |
| `tables/phase3_pose_regions_*.csv` | pose region labels, validated receptors only |
| `tables/phase3_rdock_gate.csv` | §9, the gate under rDock, one row per cell |
| `tables/phase3_rdock_agreement.csv` | §9.4, rDock against Vina and against ligand size |
| `tables/phase3_rdock_replicates.csv` | §9.3, the same cell run twice with one thing changed |
| `tables/phase3_pose_stability.csv` | §10, region agreement between two structures |
| `tables/phase3_region_occupancy.csv` | §10 and §11, region mix per cell and per class |
| `rdock/phase3_rdock_cavity_probe.csv` | §9.2, blind cavity detection per receptor |
| `rdock/phase3_rdock_<cell>.csv` | per-ligand `rxdock.score`, one file per cell |
| `panels/phase3_panel_rdock.png` | §9 |
| `panels/phase3_panel_pose.png` | §10 |
| `panels/phase3_panel_phase4b.png` | §11 |
| `brief_notes.md` | the one-page plain-language version of §9-§11 |

The derived structure, ligand and pose files are **not committed** — 27 MB of poses alone. Each is
regenerated by one command:

```
python3 -I scripts/phase3_prep_receptors.py <struct_cache_dir> .
python3 -I scripts/phase3_prep_ligands.py <robin_repo_dir> ligands <TARGET> 150 0
python3 -I scripts/phase3_dock.py . <path-to-smina> [job_id_substring]
python3 -I scripts/phase3_redock.py . <path-to-smina>
python3 -I scripts/phase3_regions.py validate receptors
python3 -I scripts/phase3_analyse.py . ../phase2_ligand_only_baselines/tables/phase2_cells.csv
python3 -I scripts/phase3_rdock.py . <rxdock_prefix> cavity-probe
python3 -I scripts/phase3_rdock.py . <rxdock_prefix> [job_id_substring]
python3 -I scripts/phase3_rerun_analyse.py . ../phase2_ligand_only_baselines/tables/phase2_cells.csv
python3 -I scripts/phase3_panels.py tables panels rdock
```

`<rxdock_prefix>` is a directory holding `env/` (a micromamba environment with bioconda's
`rxdock`) and `rbtroot/`, whose `data/` points at `env/share/rxdock`. RxDock needs `RBT_ROOT`
set to that second directory or it cannot read its own parameter files.
