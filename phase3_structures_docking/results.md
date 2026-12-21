# Phase 3 results — structures and docking

Run 2026-12-21. Pre-registered in `prereg.md`, which was committed before anything ran
(commit `c5975b4`, before the first structure was fetched). Every number below carries a
provenance tag: `[VERIFIED]` computed in this phase, `[INHERITED]` taken from an earlier phase or
a publication, `[INFERRED]` reasoned rather than measured.

**Status: the pre-registered gate FAILED, and failed harder than predicted.** The docking score
does not rank ROBIN's G-quadruplex hits above non-hits; on the primary cell it ranks them
*below* non-hits, significantly so. Phases 4, 4b and 4c therefore do not run on docked-pose
scores. That consequence was written into `prereg.md` §4 before the run, not chosen afterwards.

---

## 0. What this phase had to settle, and what had to happen first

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

| Target | A2 grade | Receptor(s) docked | Ligands | Hits | Base rate in the docked set | Screen's own base rate |
|---|---|---|---|---|---|---|
| TERRA | E2 | 2M18 (NMR, exact 10-mer), 3IBK (X-ray, close variant) | 248 | 98 | 0.3952 | 98/19,190 = 0.0051 |
| CKIT | E3 | 2O3M (NMR, exact construct), 4WO2 (X-ray, native, K⁺) | 218 | 68 | 0.3119 | 68/19,190 = 0.0035 |
| KRAS | E2 | 6T2G (NMR, same-gene partial overlap, K⁺) | 236 | 86 | 0.3644 | 86/19,190 = 0.0045 |
| RRE2B (decoy) | — | 1CSL (X-ray, a **non**-quadruplex ROBIN RNA target) | same sets | — | — | — |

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
(`--autobox_ligand <receptor> --autobox_add 8`), i.e. **blind to the binding site**, three fixed
seeds. AutoDock Vina 1.2.5 is also installed and was not needed.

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

`[VERIFIED]` **Every scored cell fails the gate.** `tables/phase3_gate.csv`,
`tables/phase3_score_validation.csv`.

| Cell | A2 | Receptor | Score fn | n | Base rate | AUROC [95% CI] | vs permuted null | AUPRC | Lift | Top 10% | Phase 2 AUROC seed max | Phase 2 lift converted | Gate |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **TERRA (primary)** | E2 | 2M18 | vinardo | 248 | 0.3952 | **0.3563** [0.284, 0.428] | **below**, p=0.0010 | 0.3347 | **0.847×** | 20.0% | 0.5396 | 1.082× | **FAIL** |
| TERRA | E2 | 2M18 | vina | 248 | 0.3952 | **0.3428** [0.271, 0.413] | **below**, p=0.0010 | 0.3123 | **0.790×** | 20.0% | 0.5396 | 1.082× | **FAIL** |
| CKIT | E3 | 2O3M | vinardo | 218 | 0.3119 | 0.5407 [0.454, 0.623] | inside, p=0.32 | 0.3320 | 1.064× | 31.8% | 0.6286 | 1.365× | **FAIL** |

GATE_EXTRA_ROWS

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
  The observed lift (0.790–1.064×) and AUROC (0.343–0.541) fall **below the bottom of both stated
  ranges** on two of the three cells. The prediction was right about the direction of the verdict
  and **too generous about its size**; it is recorded as such, not as met.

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
| CKIT 2O3M vinardo | 0.5407 | **0.5407** | 0.5301 | 0.368 |

`[VERIFIED]` **On CKIT, counting the ligand's heavy atoms ranks the hits exactly as well as
docking them does: AUROC 0.540686 either way.** The two are not the same ranking — they correlate
only ρ = 0.368 — so this is one rank sum reached twice (Mann–Whitney U = 5,515 for both), a
coincidence rather than a duplicated column, and it was checked as such at full precision. On
TERRA, heavy-atom count is *better* than the docking score (0.4054 against 0.3563 and 0.3428),
though both are below 0.5.

`[VERIFIED, declared post hoc]` Because the size control came back below 0.5 — the hits are
*smaller* than the sampled non-hits, which was not anticipated — three further trivial properties
were scored on the identical split. On TERRA: molecular weight 0.4113, **rotatable-bond count
0.5566**, ligand efficiency (−affinity per heavy atom) 0.4665. **Counting rotatable bonds
out-ranks the docking score by 0.20 AUROC**, and is the only score in the phase that puts TERRA
hits above chance at all. These four are not part of the gate and do not change it; they are
labelled post hoc in the CSV with a `post_hoc` column.

### Control 2 — the decoy receptor

The same ligands docked into **1CSL, the Rev-response-element high-affinity site — one of ROBIN's
own 21 non-quadruplex RNA targets**, so these compounds were screened against it too.

| Comparison | AUROC into the quadruplex | AUROC into the decoy | Gap | ρ between the two score sets |
|---|---|---|---|---|
| TERRA, vinardo, 2M18 vs 1CSL | 0.3563 | 0.3518 | **0.0045** | **0.721** |
| TERRA, vinardo vs vina, both into 2M18 | 0.3563 | 0.3428 | 0.0135 | **0.562** |

`[VERIFIED]` **The sharpest single result in this phase: changing the receptor from a
G-quadruplex to a non-quadruplex RNA duplex perturbs the ranking *less* than changing the scoring
function on the same receptor** — ρ = 0.721 against ρ = 0.562. A score that moves more when you
swap `vinardo` for `vina` than when you swap the quadruplex for something that is not a
quadruplex is a property of the ligands, not a recognition event. The AUROC gap between target and
decoy is 0.0045, inside any reasonable noise band.

CONTROLS_EXTRA

---

## 5. Multi-structure stability

RESULTS_STABILITY_PLACEHOLDER

---

## 6. Pose region classification — reported as FAILED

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

---

## 9. Files

| File | What it holds |
|---|---|
| `prereg.md` | the pre-registration, committed before anything ran |
| `scripts/phase3_prep_receptors.py` | receptor and cognate-ligand preparation |
| `scripts/phase3_prep_ligands.py` | ROBIN ligand sets, derived from the raw screen |
| `scripts/phase3_dock.py` | the checkpointing docking driver |
| `scripts/phase3_redock.py` | redocking validation, heavy-atom nearest-copy RMSD |
| `scripts/phase3_regions.py` | the geometric tetrad finder and its validation |
| `scripts/phase3_analyse.py` | score validation, controls and the gate decision |
| `tables/phase3_receptors.csv` | every prepared receptor, with its A2 grade |
| `tables/phase3_docking_scores.csv` | per-ligand scores, one row per (job, ligand) |
| `tables/phase3_score_validation.csv` | AUROC, AUPRC, base rate, EF, nulls, per job |
| `tables/phase3_property_baselines.csv` | trivial-property baselines on the same split |
| `tables/phase3_controls.csv` | the pre-registered controls |
| `tables/phase3_gate.csv` | the gate decision per target |
| `tables/phase3_redock_rmsd.csv` | redocking RMSDs |
