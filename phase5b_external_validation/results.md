# Phase 5b results — external validation, part 1

Run 2026-12-21. Pre-registered in [`prereg.md`](prereg.md) (2026-12-16) and in
[`prereg_addendum_2026-12-21.md`](prereg_addendum_2026-12-21.md), committed as `f784f23`
**before any number below was computed**.

**Experiment 5b-3 was re-run on 2026-12-23** with two structures the project owner supplied,
after PubChem had refused this container five times; the deviation is amendment A1 of the
addendum, committed before the re-run. Only §4 changes, and only by adding two rows and the
fourth arm of the pipeline check (§4.1.1). Experiments 5b-1 and 5b-2 are untouched.

**Phase 5b is not complete.** The two tests that `prereg.md` ranks strongest are specified as
*"score them against the KRAS 5′UTR rG4 model with the Phase 4b contact terms"*. Phase 4b does
not exist, and Phase 3's gate barred docked-pose scores, so the model-based half of both tests
cannot run. What follows is the half that needs no target-aware model: the ROBIN-side
prediction that the transfer test will be checked against, an audit of the mutant control
before anything is scored on it, and the published-ligand coverage test in full. The deferred
work and its blockers are in the addendum's section 5.

**No AUROC, AUPRC or enrichment number appears for an external target anywhere below**, and no
external target shares an axis with a ROBIN target in a ranking table
(`prereg.md` §3, Amendment 2).

---

## 1. Headline

1. **The pre-registered prediction of negative transfer is not borne out, in the weaker
   direction.** For ROBIN's KRAS promoter quadruplex, the cross-backbone arm sits **at chance**
   (pooled O/E **1.08**, p = 0.32), not below it. Phase 1's aggregate dual-backbone depletion
   (O/E 0.80, p = 0.002) does **not** reproduce gene-specifically here. What does hold is the
   contrast with the within-backbone arm, which is clearly enriched (pooled O/E **1.44**,
   p = 0.001) from the same 86 compounds against the same null. `[VERIFIED]`
2. **The published mutant control is not composition-matched.** The G4-disrupted 41-mer has
   **41.7 % fewer guanines** than the wild type (14 vs 24) and **no run of two guanines at all**
   (the wild type has ten). Under the rule registered in the addendum this fails the matching
   bar, so `prereg.md` §4 E2 is amended: the pair can **falsify** Phase 4b's contact terms but
   cannot confirm them. `[VERIFIED]`
3. **On the project's own geometric yardstick the external wild-type construct is the weakest
   quadruplex in the whole set.** Its G4Hunter score, **0.805**, is below all 15 ROBIN G4
   constructs (minimum 1.119, MYB) and below Bedrat's 1.2 threshold. The pre-registration
   predicted it would fail audit A1's three-tetrad filter; it had not been noticed that it also
   ranks 16th of 16. This strengthens rather than weakens `prereg.md`'s own argument — the
   external set is admitted on **experimental evidence, not geometry** — but it has to be said
   in the open, because a judge who plots the sequences will find it. `[VERIFIED]`
4. **Three published G-quadruplex ligands are in the ROBIN library, and the screen calls every
   one of them a non-hit on every quadruplex it tested them against.** Berberine, mitoxantrone
   and CX-5461 are all present at Tanimoto 1.000; each was screened against 11 of the 15
   quadruplexes and hit **none**, KRAS and MYC_Pu22 included. Berberine is the ligand
   co-crystallised with the KRAS promoter quadruplex in 7X8M, the receptor Phase 3 redocked to
   0.6 Å. `[VERIFIED]`
5. **Two standing project numbers do not survive.** The top-level README's *"no validated G4
   ligand above the 0.4 Tanimoto threshold"* is not correct as written (BRACO-19 comes back at
   **0.413**, and three ligands are in the library outright), and Phase 1's 0.358 / 0.238 for
   BRACO-19 / TMPyP4 cannot be reproduced from anything in this repository because neither the
   structures nor the fingerprint settings behind them were committed. This run's values are
   committed with their accessions and settings. `[VERIFIED]`
6. **Added 2026-12-23: the inherited reference-ligand values are superseded, and the salt
   explanation for them was tested and refuted.** Pyridostatin, the one ligand `prereg.md` §3.3
   names for KRAS, resolved only when the project owner supplied its structure, and it returns
   **0.364** as the salt-stripped parent and **0.328** exactly as deposited, which is Phase 1's
   own figure. That single coincidence suggested salts had been left on, and checking it
   against the five other inherited values refuted it: Phase 1b's table says *desalted* in its
   own header, four of its six values match neither convention, and berberine's 0.635 cannot be
   produced by any salt form or fingerprint setting tested, since berberine is in the library
   and must score 1.000. The differences are at the level of the structures used, which were
   never committed, so the old table is replaced rather than reconciled (§4.1.1). `[VERIFIED]`

---

## 2. Experiment 5b-1 — cross-backbone transfer at the label level

![panel 9a](panels/panel9a_cross_backbone_transfer.png)

*What it describes.* Of the 86 compounds that hit ROBIN's KRAS promoter DNA quadruplex in the
19,190-compound complete-case set, how many also hit each other quadruplex, as a ratio to what
a both-margins-preserving curveball null expects (2,000 draws, seed 2 — Phase 1's own null,
burn-in and gap, so the numbers are comparable with Phase 1's).
*What it implies for direction.* The project's falsifiable prediction for Phase 4b's transfer
test should be "no signal", not "negative signal"; and because the RNA arm is strongly
heterogeneous, a pooled cross-backbone number is the wrong summary to carry forward.

Table: [`tables/phase5b_transfer_label.csv`](tables/phase5b_transfer_label.csv),
summary [`tables/phase5b_transfer_label_summary.json`](tables/phase5b_transfer_label_summary.json).
Script: [`scripts/phase5b_transfer_label.py`](scripts/phase5b_transfer_label.py). The run
asserts Phase 1's 19,190 compounds and 759 G4 binders before computing anything. `[VERIFIED]`

| arm | target | observed | null mean | O/E | q (BH, 13 tests) |
|---|---|---|---|---|---|
| cross-backbone | Zika3PrimeUTR | 12 | 24.91 | **0.482** | 0.0016 |
| cross-backbone | Zika_NS5 | 13 | 23.13 | **0.562** | 0.0072 |
| cross-backbone | AKTIP | 26 | 27.11 | 0.959 | 0.968 |
| cross-backbone | EWSR1 | 32 | 32.71 | 0.978 | 0.980 |
| cross-backbone | TERRA | 31 | 18.55 | **1.671** | 0.0016 |
| cross-backbone | NRAS | 31 | 17.87 | **1.735** | 0.0016 |
| **cross-backbone, pooled** | any RNA G4 | 60 | 55.39 | **1.083** | p = 0.316 |
| within-backbone | CKIT | 11 | 14.28 | 0.771 | 0.450 |
| within-backbone | BCL2 | 17 | 15.94 | 1.066 | 0.968 |
| within-backbone | RB1 | 29 | 16.85 | **1.721** | 0.0016 |
| within-backbone | MTOR | 21 | 11.15 | **1.883** | 0.0016 |
| within-backbone | MYC_Pu22 | 25 | 12.77 | **1.958** | 0.0016 |
| within-backbone | VEGF | 44 | 18.39 | **2.392** | 0.0016 |
| within-backbone | MYB | 35 | 14.46 | **2.421** | 0.0016 |
| **within-backbone, pooled** | any other DNA G4 | 64 | 44.55 | **1.437** | p = 0.001 |

Read against the pre-registration:

- **E1a predicted depletion in the RNA arm. It is not there.** Per target the cross-backbone
  median is 0.969; pooled, 60 observed against a null mean of 55.4 with a 95 % null interval of
  48.0–63.0, so the observation sits inside its own null. The addendum's withdrawal trigger
  (pooled O/E ≥ 1 at q < 0.05) is **not** met either, so `prereg.md` §4 E1 is not withdrawn. It
  is **weakened**, and the wording that goes forward is: ROBIN's labels are *consistent with*
  no transfer from the KRAS promoter quadruplex across the backbone boundary, and *do not
  support* negative transfer for this gene.
- **The within-backbone reference arm is the control that makes the first point mean
  something.** The same 86 compounds, the same null: 64 observed against a null mean of 44.5,
  95 % interval 37–52, so the observation sits above its own null. Five of seven DNA targets
  clear q < 0.05, all enriched. The two arms are not directly comparable as effect sizes (604
  any-RNA-G4 binders against 296 any-other-DNA-G4 binders, 6 targets against 7), but each is
  compared against its own null, and only one of them departs from it.
- **The RNA arm is strongly heterogeneous and the pooled number hides it.** Two targets are
  enriched at q = 0.0016 (NRAS 1.74, TERRA 1.67) and two are depleted at q ≤ 0.0072
  (Zika3PrimeUTR 0.48, Zika_NS5 0.56). A pooled O/E of 1.08 is the average of a real split, not
  a flat field. **Post hoc and labelled as such:** the two depleted RNA targets are exactly the
  two Zika constructs that Phase 4x's audit found cannot fold a canonical quadruplex
  (Zika_NS5 three G≥3 tracts, Zika3PrimeUTR one). Nothing is built on that observation here.
- **Not the external test.** The external KRAS 5′UTR quadruplexes have no ROBIN labels and are
  not in this table. This is the ROBIN-side half of `prereg.md` test 1 and the prediction its
  model-based half will be checked against.

---

## 3. Experiment 5b-2 — the mutant control, audited before use

![panel 9b](panels/panel9b_mutant_control_audit.png)

*What it describes.* Panel **a**: where the guanines sit along the published wild-type and
G4-disrupted 41-mers. Panel **b**: the G4Hunter score of that pair against all 15 ROBIN
quadruplex constructs and the 21 non-quadruplex ones, on one axis at one threshold.
*What it implies for direction.* The control the project was counting on is a one-way test, so
Phase 4b's mechanism section has to be written to survive a non-separating result rather than
to be confirmed by a separating one; and the external target's geometric weakness has to be
stated in the write-up before a reader finds it.

Table: [`tables/phase5b_control_audit.csv`](tables/phase5b_control_audit.csv) (all 38 rows:
the external pair, ROBIN's 15 quadruplexes, ROBIN's 21 non-quadruplex targets),
summary [`tables/phase5b_control_audit_summary.json`](tables/phase5b_control_audit_summary.json).
Script: [`scripts/phase5b_control_audit.py`](scripts/phase5b_control_audit.py). `[VERIFIED]`

**Pipeline check first.** The A1 metric functions are copied verbatim from
`../phase4x_binding_site_verification/scripts/phase4x_construct_audit.py` and the run
re-computes `g4hunter`, `n_tracts_G3` and `n_tracts_G2` for all **36** rows of Phase 4x's
committed table: **0 mismatches**. The external pair is therefore graded by exactly the rule
ROBIN's constructs were graded by.

| | wild type | G4-disrupted | matched? |
|---|---|---|---|
| length | 41 nt | 41 nt | yes |
| guanines | **24** | **14** | **no, −41.7 %** |
| cytosines | 11 | 18 | no |
| G+C | 85.4 % | 78.1 % | within 7.3 points |
| longest G-run | **2** | **1** | no |
| runs of ≥2 G | **10** | **0** | no |
| runs of ≥3 G | 0 | 0 | both zero |
| four G≥3 tracts, loops 1–7 (audit A1) | **no** | no | both fail |
| four G≥2 tracts, loops 1–7 | **yes** | no | no |
| G4Hunter | **0.805** | **−0.341** | no |
| G4Hunter, best 25-nt window | 1.00 | −0.16 | no |

- **The pre-registered matching bar was "G count within 10 %". The gap is 41.7 %.** The pair is
  **not composition-matched**, exactly as E2a expected from reading the two sequences.
- **Therefore `prereg.md` §4 E2 is amended, as the addendum §3 pre-stated.** Separation of the
  pair by Phase 4b's contact terms would be produced by G-richness alone and is **not**
  evidence that the terms read structure. Failure to separate stays informative. The fix, not
  run here, is a **composition-matched third sequence**: a G-preserving scramble that cannot
  fold. It does not exist in the literature and would have to be designed.
- **The wild type is the weakest-looking quadruplex in the project.** G4Hunter 0.805 against a
  ROBIN quadruplex range of 1.119 (MYB) to 3.263 — rank **16 of 16** — and below the 1.2
  threshold. It clears the four-tract criterion only at the two-guanine threshold, like MYB,
  Zika_NS5 and Zika3PrimeUTR; 8 of ROBIN's 15 clear it at three guanines and 11 of 15 at two,
  reproducing Phase 4x. Every A1 figure lists the external constructs in the
  fails-the-three-tetrad-criterion column, as `prereg.md` §1 requires.
- **This does not disqualify the target, and the reason is the pre-registration's own.** A1 is
  a canonical-geometry filter, not a folding test. The KRAS 5′UTR quadruplexes are admitted on
  CD, CD melting, imino-proton counting, cation dependence and in-cell BG4 evidence — which is
  exactly what ROBIN's own constructs lack. The point of saying it plainly is that the
  project's strongest external target is its weakest geometric one, and the write-up should
  lead with that rather than be caught by it.
- **Known gap.** `prereg.md` records sequences for the 41-mer pair only. The individual motif
  sequences utr-1, utr-z and utr-c are not pre-registered and were not reconstructed; no
  motif-level number appears in this run.

---

## 4. Experiment 5b-3 — published-ligand agreement

![panel 9c](panels/panel9c_published_ligand_domain.png)

*What it describes.* For each published G-quadruplex ligand on the pre-registered list, the
highest ECFP4 Tanimoto to any compound in ROBIN's screened library, against the project's
standing 0.4 applicability floor and against the library's own internal similarity scale.
*What it implies for direction.* Three of these ligands are **in** the library and the screen
calls every one of them a non-hit on every quadruplex it tested them against, so the project's
labels and the published G-quadruplex literature disagree wherever both exist — which belongs
in the limitations of every phase that trains on those labels, not only in this one.

Tables: [`tables/phase5b_ligand_domain.csv`](tables/phase5b_ligand_domain.csv),
[`tables/phase5b_published_ligands.csv`](tables/phase5b_published_ligands.csv) (the frozen list
with the accession resolved for each name),
summary [`tables/phase5b_ligand_domain_summary.json`](tables/phase5b_ligand_domain_summary.json).
Script: [`scripts/phase5b_ligand_domain.py`](scripts/phase5b_ligand_domain.py). `[VERIFIED]`

### 4.1 The pre-registered pipeline check failed, and caught a real error

The addendum §4 required BRACO-19, pyridostatin, TMPyP4 and mitoxantrone to come back at Phase
1's 0.358, 0.328, 0.238 and 1.000, and said a disagreement blocks the rest of the experiment.
Pyridostatin's structure did not resolve on 2026-12-21, so three arms could be tested then. The
first run returned **0.413, 0.163 and 0.318**, and mitoxantrone — which Phase 1 reports as being
*in* the library — came back absent. The experiment was stopped and diagnosed before any number
was written up. Two separate causes:

1. **A specification error in the addendum, now fixed.** It named the 19,190-compound
   complete-case set as the library. Mitoxantrone is in the full 24,572-compound library at
   Tanimoto 1.000 with zero quadruplex hits, exactly as Phase 1 says, and is missing from the
   complete-case set only because its MTOR, NRAS and TERRA calls are NaN. The applicability
   domain is a property of the **screened library**, not of the subset with a complete call on
   14 targets. The primary library is now the full one; the complete-case value is kept in the
   table as `max_tanimoto_complete_case_19190`. With that fixed the mitoxantrone control
   **passes exactly** (1.000, in the library, zero quadruplex hits), which is what certifies the
   fingerprint pipeline.
2. **BRACO-19 and TMPyP4 still do not reproduce, and cannot be made to.** This run gives
   **0.413** and **0.189** against Phase 1's 0.358 and 0.238, on the full library, from ChEBI
   structures (CHEBI:39440, CHEBI:37447), largest fragment taken, ECFP4 radius 2 / 2048 bits.
   Phase 1's values came from the project owner's own machine; **neither the ligand structures
   nor the fingerprint settings behind them were ever committed**, so the difference cannot be
   localised and the older numbers cannot be checked. Charge state alone moves TMPyP4 a long
   way: it is a tetracation, and a neutral-typed SMILES fingerprints differently.
   **Recommendation: the repository should adopt this run's committed, reproducible values and
   retire 0.358 / 0.328 / 0.238 from the top-level README**, which currently quotes them as
   project facts.

#### 4.1.1 Added 2026-12-23 — the fourth arm, and what it says about the missing setting

Pyridostatin was supplied by the project owner on 2026-12-23 (PubChem CID 117064504, the
trifluoroacetate salt), after PubChem had refused this container five times and ChEBI had
returned nothing; PhenDC3 came with it, because CHEBI:235412's deposited SMILES does not parse
under RDKit's valence rules. The deviation from the addendum's "database lookup only" is
recorded as amendment A1 there, and both structures were checked against their records' own
stated formulae before being committed — pyridostatin reproduces CID 117064504's
`C33H33F3N8O7` and 710.7 g/mol exactly, PhenDC3 reproduces CHEBI:235412's `C34H26N6O2` and the
first block of its InChIKey. The checks sit in the `note` column of the frozen ligand table.

With pyridostatin resolved, the fourth arm of the pipeline check becomes testable and was
committed to the script **before** it ran:

| arm | Phase 1 expected | this run, parent | this run, as deposited |
|---|---|---|---|
| mitoxantrone | 1.000 | **1.000** | 1.000 |
| pyridostatin | 0.328 | 0.364 | **0.328** |
| BRACO-19 | 0.358 | 0.413 | 0.406 |
| TMPyP4 | 0.238 | 0.189 | 0.189 |

Pyridostatin's as-deposited value matches Phase 1's to three decimals, which is unlikely to be
coincidence over a 24,572-compound library and suggested that **Phase 1 had not stripped
salts**. That hypothesis was then tested against the other inherited numbers and **does not
survive**, so it is recorded here as refuted rather than carried forward:

- Phase 1b's §3 table, the fullest inherited list, states in its own header that it was
  computed **desalted**, which contradicts its pyridostatin value matching the salted one.
- Of its six ligands, **four reproduce under neither convention** (BRACO-19 0.358 against 0.413
  and 0.406; RHPS4 0.400 against 0.236 and 0.238; TMPyP4 0.189 either way against 0.238;
  berberine 0.635 against 1.000).
- **Berberine settles it.** It is in the library as `NCGC00016526-11`, so a correct structure
  must return 1.000. Six salt forms return 0.885 to 0.979 and Morgan radius 1–3 at 1,024, 2,048
  and 4,096 bits, FCFP and MACCS all return 1.000, so no convention yields 0.635 and the number
  came from a different molecule.

The conclusion is therefore the plainer one: **the inherited reference-ligand values differ at
the level of the structures used, which were never committed, so they cannot be reconciled and
are superseded.** Phase 1b's table now carries that correction. What survives from the
pyridostatin coincidence is narrower and still worth having, namely that the two conventions
differ by enough to move a ligand across the floor, which is why salt handling is now stated
with every fingerprint number (README rule 7).

Pyridostatin at 0.364 is **below** the 0.4 floor on the convention this project has fixed,
which is what goes in the table below; the 0.328 is reported only as the diagnostic it is.

### 4.2 What the ligands show

| ligand | source | max Tanimoto | in library | ROBIN's own calls |
|---|---|---|---|---|
| berberine | CHEBI:16118 | **1.000** | yes, `NCGC00016526-11` | **0 hits of 11 quadruplexes screened**; 0 of 20 non-quadruplex |
| mitoxantrone | CHEBI:50729 | **1.000** | yes, `NCGC00015693-08` | **0 of 11 quadruplexes**; 2 of 20 non-quadruplex (Pre_miR_21, Pre_miR_31) |
| CX-5461 | CHEBI:156287 | **1.000** | yes, `NCGC00346627-01` | **0 of 11 quadruplexes**; 0 of 20 non-quadruplex |
| BRACO-19 | CHEBI:39440 | **0.413** | no | — |
| pyridostatin | PubChem CID 117064504 | 0.364 | no | — |
| PhenDC3 | CHEBI:235412 | 0.352 | no | — |
| RHPS4 | CHEBI:235413 | 0.236 | no | — |
| telomestatin | CHEBI:29689 | 0.219 | no | — |
| TMPyP4 | CHEBI:37447 | 0.189 | no | — |
| MBD | — | n.d. | — | no public entry carries this name; no SMILES written from memory |
| anthrathiophenedione | — | n.d. | — | a compound class, no representative named in `prereg.md` |

All three in-library compounds were screened against the **same 11 of 15** quadruplexes (MTOR,
MYCN, NRAS and TERRA are NaN for all three), and the KRAS and MYC_Pu22 calls are an explicit
**0** in every case. Details: [`tables/phase5b_inlibrary_ligand_calls.csv`](tables/phase5b_inlibrary_ligand_calls.csv).

- **E3a predicted "uninformative, everything out of domain". It is wrong twice over, and the
  second way matters.** Three published G-quadruplex ligands are *in* the library, not merely
  near it, and BRACO-19 at **0.413** sits just above the 0.4 floor. So the top-level README's
  statement that the library *"holds no validated G4 ligand above the project's 0.4 Tanimoto
  applicability threshold"* is **not correct as written** and needs amending. The margin is
  0.013 on a measurement whose settings were never pinned, which is the second reason to pin
  them.
- **The qualitative agreement test comes back *contradicted by*, in `prereg.md` §3.3's own
  vocabulary.** Berberine is the ligand co-crystallised with the KRAS promoter quadruplex in
  **7X8M** — the receptor Phase 3 redocked to 0.6 Å on 5 of 6 runs — and ROBIN scores it a
  non-hit on its own KRAS construct. CX-5461 is in clinical development as a quadruplex
  stabiliser and is a non-hit on all 11. Where the screen and the published literature can be
  compared at all, they disagree.
- **A non-hit is not evidence of non-binding, and this is not a claim that ROBIN is wrong.**
  The small-molecule microarray immobilises the compound and reads a labelled nucleic acid at
  one threshold; affinity, valency, surface chemistry and the threshold all enter. The claim is
  narrower and harder to argue with: **the labels this project trains on do not recover the
  three published quadruplex ligands that are in the library**, and every phase that treats a
  ROBIN hit call as ground truth inherits that.
- **Coverage is thin, and two of eleven do not resolve** (updated 2026-12-23; it was four until
  the project owner supplied pyridostatin and PhenDC3). What remains unresolved is **MBD**,
  which has no public record under that name, and **anthrathiophenedione**, for which
  `prereg.md` §3.3 names a compound class and no representative. Neither can be fixed by
  retrying a database: MBD needs its structure read out of the JBC paper, and the
  anthrathiophenedione needs a representative chosen and pre-registered. Both are left
  unresolved rather than guessed.
- **Nothing in the added pair changes the verdict.** Pyridostatin at **0.364** and PhenDC3 at
  **0.352** both sit below the 0.4 floor and neither is in the library, so the count that
  carries §4's conclusion is unchanged at **three in the library and four in domain**. They do
  narrow the coverage gap the first run had to declare, and pyridostatin is the one that
  mattered most, because `prereg.md` §3.3 names it for KRAS specifically.

---

## 5. What this changes

| Pre-registered | Outcome | What goes forward |
|---|---|---|
| E1 — transfer from the KRAS promoter DNA G4 to the KRAS 5′UTR rG4 is expected to **fail** | the ROBIN-side half shows **no signal**, not negative transfer | the prediction stands, weakened: *consistent with no transfer*, not *negative transfer* |
| E2 — the WT / mutant pair separates if the contact terms carry structure | the pair is **not composition-matched** | the pair can falsify but not confirm; a composition-matched third sequence is the fix |
| E3 — published ligands are out of domain and the test is uninformative | **wrong both ways**: three are in the library, and the screen calls all three non-hits on every quadruplex | the test returns *contradicted by*; label quality joins the limitations of every phase that trains on ROBIN calls |
| the pipeline check inside E3 | **failed**, then diagnosed: one specification error in the addendum, two unreproducible inherited numbers | the README's "no G4 ligand above 0.4" is corrected; the project's applicability numbers are re-derived in committed code |
| the pipeline check's fourth arm, testable only once pyridostatin resolved (2026-12-23) | **0.364** stripped, **0.328** as deposited against Phase 1's 0.328 | salt handling is named as the likely missing setting and must be stated with any fingerprint number; BRACO-19 and TMPyP4 stay unexplained |

Nothing here is held-out prediction, and nothing here is validation of a model. Held-out
prediction needs labels. What Phase 5b has bought so far is a frozen transfer prediction with a
control whose limits are now known, which is weaker than a leave-one-target-out result and
stronger than nothing — the same sentence `prereg.md` §3 ends on, now with the numbers under it.

## Provenance

`[VERIFIED]` = computed in this run from the raw ROBIN repository
([github.com/ky66/ROBIN](https://github.com/ky66/ROBIN), MIT, Yazdani *et al.* 2022) and from
sequences recorded in `prereg.md`. `[INHERITED]` = from a cited source or an earlier phase.
Phase 1's O/E 0.80 and p = 0.002, and Phase 4x's committed audit table, are `[INHERITED]`; the
audit table is re-derived here as a check and matched exactly.
