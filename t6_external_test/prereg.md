# Pre-registration — plan v7 T6, the external test set, and the two evaluations the review asks for

**Written 2026-12-24, before any model in this phase was fitted.** The ROBIN feature cache was
rebuilt on this machine before this document was committed, because featurisation produces no
model and no score; nothing below was chosen after seeing a prediction.

Governing documents: `plan_v7.md` T6 and §2b element 4, the top-level
[`README.md`](../README.md) standing rules 1 through 6, and
[`phase2_ligand_only_baselines/prereg.md`](../phase2_ligand_only_baselines/prereg.md)
Amendments 1 and 2, whose scope this phase inherits unchanged.

Three items are pre-registered here and they are independent. **T6-A** is the external test set.
**T6-B** is a second splitting strategy alongside the scaffold-grouped one. **T6-C** is a ligand
permutation control beside the target permutation already run. B and C are the two evaluations the
2026 review of the field recommends and this project had not run; they need no external data and
run whatever happens to T6-A.

---

## 1. The external set, and what it is

`[INHERITED]` Mendeley Data deposit **10.17632/cn86scxtx3.1**, *"Curated bioactivity data,
structural-calculation files and assay raw data for drug-repurposing screening for potential
G-quadruplex ligands: experimental evaluation of Adavosertib"*, Li, Liu, Li, Gao and Wei,
published 2026-10-28, CC BY 4.0. The deposit's own description states the contents of file
`ADA_EJMC_01_dataset.zip`:

> the curated ChEMBL G-quadruplex activity records used for model development (954 records:
> 441 class-1 / 513 class-0, with fields ChEMBL ID, molecule name, max phase, molecular weight,
> RO5 violations, AlogP, SMILES, standard activity type/relation/value/units and the assigned
> activity class)

Verified before this document was written: the deposit resolves, the DOI matches, the file list
carries that archive at 111,546 bytes with SHA-256 `a315abcc…bbf3e0`, and the record counts in the
description match what `plan_v7.md` T6 describes. **The counts 954, 441 and 513 are `[INHERITED]`
until the archive is read in this repository**, at which point the script re-counts them and the
results file reports both the deposited claim and the count found.

The same deposit ships the authors' own model, an **ECFP4 multilayer perceptron** with GCN
variants. That is a fingerprint model on their own data; it is not a baseline for this phase and no
comparison against it is pre-registered, because their training set and ours differ.

### 1b. The label mismatch, stated before the run

**Their labels are G-quadruplex *activity*; this project's are *fold selectivity*.** Their class-1
is a curated potency call drawn from the published literature through ChEMBL. This project's
positive class is a single-threshold microarray binding call against a negative class of other
structured RNAs from the same screen. The two are not the same quantity and the test does not
pretend they are.

So **T6-A tests whether this model's notion of "binds a quadruplex" transfers to the field's
curated notion of "is active against a quadruplex". It does not test whether "prefers quadruplexes
over other folds" transfers**, because no external set of that kind exists.

**A poor result is therefore informative rather than a refutation.** A gap measures how far apart
the field's two working definitions of a G-quadruplex binder sit. That reading is fixed here, in
advance, so that it cannot be adopted afterwards to explain away a weak number — and the converse
is fixed too: a *strong* result would say the two definitions largely agree, which would be the
more surprising outcome and the one this project would have to explain.

### 1c. Two sources of leakage, both closed before scoring

1. **Compound overlap.** Any external compound also present in the ROBIN library is dropped from
   the test set, matched on **InChIKey of the largest fragment** (standing rule 7's convention).
   The count dropped is reported. Three published G-quadruplex ligands are known to be in the ROBIN
   library already (berberine, mitoxantrone, CX-5461), so this is not hypothetical.
2. **Scaffold overlap.** Reported, not removed. Bemis-Murcko scaffolds shared between the training
   library and the surviving test set are counted and the test metrics are reported a second time
   on the scaffold-disjoint subset as a declared secondary stratum.

### 1d. The applicability domain governs what is reported

Standing rule 6 forbids reporting a prediction for a compound whose maximum ECFP4 Tanimoto to the
ROBIN library is below **0.4**. That rule is not suspended here.

- **Declared primary stratum: the in-domain subset.** Every compound at or above the floor.
- **Declared secondary stratum: all surviving compounds**, in-domain and out, reported together so
  that the refusal rate is visible and the cost of the gate can be read off.
- The number refused is a reported result of this phase, not a footnote. A tool that declines to
  score compounds outside its chemistry is behaving correctly, and the fraction it declines on a
  literature-curated set is a property worth knowing.

---

## 2. T6-A — what is trained, on what, and scored how

### 2a. Two training cells, both declared

The external label is a fold-level question, so the ROBIN side is the fold task — *does this
compound bind any G-quadruplex* — in the two forms this project already uses:

| cell | rows | positives | why it is here |
|---|---|---|---|
| **F-RNA-primary** | 438 | binds any of the 6 RNA G4s | the project's declared primary; backbone-matched, so it carries no DNA/RNA confound |
| **F-19k-variant** | ~19,035 | binds any of the 14 G4s | plan v5 §1's declared fitting variant; 43× more training data |

Both are reported. Neither is chosen after the fact. **F-RNA-primary is the headline** because
Amendment 1 makes it the primary, and F-19k-variant is reported beside it because a 438-row
training set is a weak instrument for external transfer and saying so with a number is better than
asserting it.

### 2b. Model

The spine model, unchanged: an **explainable boosting machine over the `desc207` named-descriptor
block**, the configuration plan v5 §1 settled on, with the model held fixed across cells. No
tuning is done in this phase. Hyperparameters are read from `s1_spine.py` and not revisited, since
tuning against an external set is the failure mode this phase exists to avoid.

`[VERIFIED]` note required in the results file: this machine's RDKit is **2026.09.3**, which may
not yield exactly 207 usable descriptor columns. The script records the column count it actually
builds, and if it is not 207 the results file says so and uses the true number in prose rather
than the inherited name.

### 2c. Metrics, per standing rule 2b

AUROC **and** AUPRC with the positive-class base rate beside it, for every cell and stratum.
The external set is near balanced (`[INHERITED]` 441/954 = 0.462), so AUPRC lift will be small by
construction and the base rate must travel with it. 95 % confidence intervals by **2,000-sample
bootstrap over test compounds, seed 0**.

### 2d. Pre-registered expectation, and the direction

**Primary prediction: transfer is positive but weak. AUROC between 0.55 and 0.65 on the in-domain
stratum of F-19k-variant, with the lower bound of its 95 % interval above 0.50.**

The reasoning, so that it can be judged rather than taken on trust:

- *For positive transfer.* The dominant readable signal in this model is flatness — plane-of-best-fit
  ranks 5 of 224 with a monotone curve crossing zero at 0.758 Å — and the field's curated actives
  are overwhelmingly planar polyaromatics. Both label definitions should load on the same axis.
- *For weak transfer.* Their class-0 is drawn from the same literature as their class-1, so the
  inactives are measured-inactive compounds, often close analogues of actives. That is a harder
  discrimination than ROBIN's, whose negatives are library compounds that simply did not bind.
- *Against strong transfer.* ROBIN's positive class is defined against other structured RNAs, which
  is a selectivity contrast the external labels do not contain at all.

**Declared outcomes:**

| outcome | reading, fixed in advance |
|---|---|
| AUROC ≥ 0.65 | the two definitions agree more than expected; the project must explain why a selectivity label predicts a potency label |
| 0.55–0.65 | as predicted — the chemotype axis transfers, the selectivity contrast does not |
| 0.50–0.55 | transfer is at chance; the definitions are further apart than the shared chemotype suggests |
| < 0.50 | anti-transfer; reported as such, and the asymmetry investigated rather than averaged away |

**Secondary prediction, declared and separable:** F-19k-variant beats F-RNA-primary on the external
set, because 438 rows is too few. If F-RNA-primary wins instead, that is reported as a lost bet.

**Third prediction:** the in-domain stratum scores above the all-compounds stratum. If the gate does
not help, the gate is not doing the work claimed for it and the results file says so.

---

## 3. T6-B — a second splitting strategy

The project splits by **Bemis-Murcko scaffold group**, 5-fold, and has done so in every phase. The
review recommends a second strategy, and there is a specific reason it matters here: **190 of 246
scaffold groups on the primary cell are singletons**, so a scaffold split on this data is close to
a random split already and may not be the stress test it is presented as.

Three strategies, run on the same cell with the same model and compared per partition:

| strategy | construction | role |
|---|---|---|
| **scaffold** | Bemis-Murcko group, as now | incumbent |
| **random** | compound-level, groups ignored | optimistic reference |
| **cluster** | Butina sphere-exclusion on ECFP4 at Tanimoto **0.4**, whole clusters held out | stricter stress test |

The 0.4 cutoff is not a new constant: it is standing rule 6's floor, reused so that the phase
introduces no unsourced number.

**Pre-registered expectation: random ≥ scaffold ≥ cluster**, and the scaffold-to-random gap is
**small, under 0.02 AUROC**, because of the singleton structure above. Reported as paired
per-partition differences with win counts over **30 partitions**, per the project's own convention
that a paired difference beats an error bar.

**What a result here means.** If scaffold ≈ random, the project's headline number is not
scaffold-robust in the way the phrase "scaffold-grouped" implies, and the cluster split becomes the
number to quote. That would change what the poster says, so it is declared before it is run.

---

## 4. T6-C — the ligand permutation control

A target permutation already exists: Phase 4's scramble of which residue is core, and plan v5's
receptor one-hot. A **ligand** permutation does not exist for the primary descriptor cell. One
label shuffle exists for the tuned fingerprint variant (`e2_perm_control_variant_ecfp.csv`,
−0.0098), which is a different cell and a different question.

**Construction.** Hold the feature matrix fixed and permute the label vector **within the
scaffold-partition structure**, so that the control destroys the compound-to-label correspondence
without destroying the grouping. **200 permutations, seed 0.** Each permutation is refit end to
end, not re-scored from a fitted model.

**Pre-registered expectation: permuted AUROC centres on 0.500** with the observed value outside the
permutation distribution, empirical **p ≤ 0.005** (the floor 1/201 at 200 permutations). Reported
as the permutation mean, its sd, and the empirical p — never as a bare "the control passed".

**Failure reading, fixed in advance.** A permutation mean meaningfully above 0.5 would mean the
pipeline leaks through something other than the compound-to-label map — the partitioning, the
descriptor standardisation, or the evaluation itself. That finding would outrank every other result
in this phase and would be reported first.

---

## 5. What this phase does not do

Per standing rule 4, scope stops here.

- **No tuning against the external set.** Not hyperparameters, not the feature block, not the
  threshold. The external set is scored once per declared cell and stratum.
- **No claim that any external compound binds a quadruplex.** Their labels are reported as their
  labels.
- **No comparison against the deposit's own ECFP4-MLP**, which was trained on their data.
- **No re-fitting of any earlier phase.** T6-B's cluster split is reported beside the scaffold
  number, not in place of it, and no published number is restated.
- **No supplement from G4LDB.** Plan v7 T6 lists it as actives-only and assigns it to the chemotype
  comparison, which is not this phase.

---

# Amendment 1 — the label audit, 2026-12-24

**Written after reading the external table and before any prediction was computed.** Nothing in
this amendment was chosen with a score in view: the facts below are properties of the deposited
labels alone, and the model had not yet been fitted to anything when they were established. It
follows the project's standing practice of appending a dated amendment rather than editing the
pre-registration in place.

## What the labels are, exactly `[VERIFIED` from `chembl_curated_records.csv``]`

954 records, 441 class-1 and 513 class-0, matching the deposit. **Every record is an IC50 in nM**,
and the class rule is the numeric value alone: **below 1,000 nM is class 1, at or above 1,000 nM is
class 0.** The deposit does not state the rule; it is recovered here from the data, where class-1
runs 0.2 to 990 nM and class-0 runs 1,000 to 6,800,000 nM with no overlap.

## Two problems the audit found, and how each is handled

**1. The relation is ignored by the class rule, and 101 class-0 records contradict it.**
Only 353 of 954 records are equalities. The rest are censored: 260 `<`, 206 `<=`, 135 `>`.

| relation | class 0 | class 1 |
|---|---|---|
| `<` | 4 | 256 |
| `<=` | 97 | 109 |
| `=` | 277 | 76 |
| `>` | 135 | 0 |

The 101 class-0 records carrying `<` or `<=` **all sit at a value of exactly 1,000 nM**. Read as
written, each says the IC50 is *at most* 1 µM, which is the class-1 condition; they are class 0
only because the printed number is 1,000 rather than 999. That is a boundary convention, not a
measurement difference, and it mislabels **19.7 % of the deposited negative class** against the set's
own rule.

**2. The set is not one row per compound.** 932 unique ChEMBL IDs and 932 unique SMILES across 954
records: 15 compounds appear more than once, contributing 22 extra rows, and **one compound carries
both classes**.

## The strata this adds, declared now

The strata in §1d stand. Two more are added, both constructed from labels alone:

| stratum | construction |
|---|---|
| **unambiguous** | the 101 boundary-contradicting class-0 records dropped; class-1 untouched |
| **deduplicated** | one row per ChEMBL ID, the compound carrying both classes dropped entirely |
| **unambiguous + deduplicated** | both, and this is the **declared primary label stratum** |

**The primary stratum is now "in domain, unambiguous, deduplicated, not in the ROBIN library".**
The set as deposited is still reported in full beside it, because a reader comparing against the
deposit's own model needs the deposited set, and because dropping rows to improve a number is the
behaviour this project's rules exist to prevent — so both are reported whichever way they come out.

**No expectation is revised.** §2d's predicted range of 0.55 to 0.65 stands as written, on the
in-domain stratum of F-19k-variant, and it was set before the labels were read.

## One convergence worth recording

The deposit's own README states that its deduplication used **Butina clustering at Tanimoto 0.4** —
the same construction and the same cutoff T6-B uses for its cluster split, and the same floor
standing rule 6 derives from this library's internal similarity. The two were arrived at
independently.

---

# Amendment 2 — controls on the transfer result, 2026-12-24

**Written after T6-A's numbers were in view**, and so declared as a post-hoc addition under the
project's standing practice rather than presented as pre-registered. What it adds is controls on a
result, not a new result: nothing here can improve the transfer number, and every outcome is
reported.

**Why it is needed.** Phase 3 found heavy-atom count reproducing CKIT's docking AUROC to four
decimal places. A transfer result on this project is therefore not reportable until the trivial
explanations have been measured. T6-A alone cannot tell a chemotype signal from a size signal.

**Four blocks, same cells, same strata:** `desc207` as in T6-A; `size_only`, heavy-atom count
alone; `mw_alogp`, the two physicochemical fields the deposit itself ships; and `ecfp4`, the
2048-bit fingerprint, which is the block the deposit's own model uses and therefore the one
comparison that is informative about representation rather than about their model.

**A second label permutation, on the transfer itself.** ROBIN labels are shuffled before fitting
and the external compounds are scored unchanged, 50 permutations, seed 0. T6-C asks whether the
within-ROBIN result survives shuffling; this asks whether the *external* ranking does.

**Declared readings, fixed before the controls were run:**

- If `size_only` comes within 0.02 AUROC of `desc207`, the transfer is a size effect and the
  headline becomes that, not the chemotype claim.
- If `mw_alogp` matches `desc207`, the transfer is carried by two fields the external set ships in
  its own table, and the named-descriptor model adds nothing on this test.
- If the permuted mean is near 0.5, the ranking depends on ROBIN's labels; if it is well above,
  it depends on the feature distribution instead and the result is not about what ROBIN measured.
- `ecfp4` above `desc207` is reported as such. Interpretability is licensed by the two sitting
  within noise, not by named descriptors winning.

---

# Amendment 3 — enrichment at the top of the ranking, 2026-12-24

**Written after T6-A's numbers were in view**, and declared as a post-hoc addition for the same
reason as Amendment 2. It computes no new model and fits nothing: it re-reads the predictions
T6-A already wrote.

**Why it is needed.** Inspecting the per-compound table showed that the eight highest-scoring
external compounds are all class 0. AUROC is a whole-ranking statistic and can be good while the
top of the list is poor, and the top of the list is the only part a screening user reads. Plan v7
T1 says in its own words to headline the output in enrichment and compounds-to-screen rather than
AUROC, so the phase cannot report AUROC alone and remain consistent with the plan it serves.

**What is computed:** hit rate among the top 1, 2, 5, 10, 20 and 50 % of the ranking, over the
stratum's base rate, plus compounds-to-screen-to-find-ten. Every cell and the three main strata.

**Reading, fixed before the table was written.** An enrichment at or below 1.0 at the top decile
means the ranking's useful separation sits in the middle of the list and not at its head, and the
phase must say that in those words beside the AUROC. The near-balanced base rate caps enrichment at
about 1.6 by construction, so a modest figure is not by itself damning — but one below 1.0 is a
result against the tool's intended use and is reported as one.

---

# Amendment 4 — separating block from model, and a shape baseline, 2026-12-24

**Written after §4 and §4b of `results.md` were committed**, and declared as a post-hoc addition
under the same standing practice as Amendments 2 and 3. Both controls were prompted by a
cross-check of this folder's committed tables run from another thread of this project, and both
were run here before any of the prose interpreting them was written. Approved by shawnwang on a
decision card, 2026-12-24.

**Why they are needed.** §4's table reads its fingerprint row against its descriptor row as though
the pair were a comparison of feature blocks, but `s1_spine.py` line 117 fits the fingerprint with
`HistGradientBoostingClassifier` and every other block with the EBM, so those two rows differ in
model as well as in block. The project caught that same confound inside its own spine during the
plan v5 re-run and split it out there; this phase copied the spine's dispatch and inherited the
confound along with it. Separately, §4 measured heavy-atom count and molecular weight with AlogP as
trivial explanations of the transfer, but it measured no shape baseline at all, and the one
cross-phase narrative this project has is that a quadruplex presents a flat face rather than a
pocket. A transfer that a single unfitted planarity number reproduces is a planarity result rather
than a model result, and §4 as committed cannot tell the two apart.

**What is computed.**
- Every combination of the two feature blocks and the two learners on the 438-row cell, so that the
  block contrast can be read with the model held fixed and the model contrast with the block held
  fixed. Four fits, the same partitions and the same external stratum as §4.
- Plane of best fit for each external compound, from a single ETKDG v3 conformer at seed
  `0xC0FFEE` with MMFF optimisation, used directly as `-PBF` with nothing fitted, scored against
  the same labels on the same 480 compounds, and compared with each fitted cell as a paired
  bootstrap of the difference over 2,000 resamples.

**Reading, fixed before the tables were written.**
- If holding the model fixed moves the block contrast by more than its own size, §4's block claim is
  withdrawn outright rather than hedged, and no block claim replaces it on this test.
- If the unfitted PBF score is not distinguishable from a fitted cell, the transfer is reported as a
  planarity effect and the fitted models are reported as adding nothing measurable on top of it on
  this set. A fitted model should beat an unfitted one-number baseline to be worth fitting, and
  whether it does is measured here rather than assumed.
- PBF is used at a sign and a cutoff fixed inside ROBIN before these compounds were seen, so the
  baseline is not tuned on the external labels. It is nonetheless a baseline this phase did not
  pre-register, and it is reported as post-hoc wherever it appears.
