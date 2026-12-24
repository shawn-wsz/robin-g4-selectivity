# Where this project sits against the state of the art

**Written 2026-12-24.** Requested by shawnwang: find the review papers, establish what the state of
the art is, and compare against it as well as against GerNA-Bind.

The headline is that the field published, five days before this run started, a review that does two
things we need: it benchmarks the leading models **on ROBIN**, and it runs **our decoy-receptor
experiment** independently, on ML models instead of on docking. Its verdict on receptor specificity
agrees with ours.

## The source

> Wissam Karroucha, Carlos Oliver, Véronique Stoven, Vincent Mallet.
> **"Machine learning for RNA-targeting drug design."**
> *J. Chem. Inf. Model.* **2026**, 66(14), 7840–7861. DOI
> [10.1021/acs.jcim.6c01094](https://doi.org/10.1021/acs.jcim.6c01094).
> Preprint [arXiv:2512.15645](https://arxiv.org/abs/2512.15645), submitted 17 December 2025, CC BY 4.0.

Read from the arXiv PDF and the v1 HTML rendering. Numbers below are transcribed from the paper's
Table 1, Table 2 and Appendix F table; where the paper is silent, this file says so rather than
filling the gap. Secondary reviews consulted and found to add no benchmark numbers: a Frontiers in
Chemical Biology mini-review (August 2026) and a *J. Comput.-Aided Mol. Des.* survey of RNA–small
molecule affinity prediction (2026).

## 1. What the leading models score on ROBIN

The review screened all ROBIN small molecules against six ROBIN targets — **SAM_ll, ZTP, TPP, PreQ1,
NRAS and RRE2B** — and reports AUROC at *global* level (over all RNA–ligand couples) and at *target*
level (per-RNA averages, then averaged).

| model | class | AUROC global | AUROC target | setup, in the paper's own terms |
|---|---|---|---|---|
| **Boltz-2** | co-folding + affinity | **0.535** | **0.530** | zero-shot; "not tested on RNA-ligand data" by its authors |
| RNAsmol (Mol perturbation) | 1D CNN | 0.974 | 0.972 | decoys by molecular perturbation |
| RNAsmol (RNA perturbation) | 1D CNN | 1.000 | 0.500 | decoys by RNA perturbation |
| RNAsmol (Net perturbation) | 1D CNN | 0.717 | 0.651 | decoys by network perturbation |
| **GerNA-Bind** | multimodal (seq + 2D + 3D) | **0.783** | **0.765** | **weights trained on the test set — see §3** |
| RSAPred | feature-based | 0.600 | 0.581 | riboswitches only |
| RNAmigos 2 | 2.5D graph NN | — | 0.899 | evaluated on ChEMBL, **not** ROBIN |
| DeepRSMA | multimodal | PCC 0.784 | PCC 0.430 | R-SIM 5-fold CV, **not** ROBIN |

Two things to take from this table before any comparison with our own numbers.

**Boltz-2 — the paper calls it "the leading co-folding and binding affinity prediction model" — is at
chance on ROBIN.** The paper's own words: *"Boltz-2 is not performing well in RNA-small molecule
binding affinity prediction, with near random metrics, far below the performance it reaches in
protein-small molecule binding affinity prediction."* Its enrichment factors on ROBIN are 1.068,
1.063, 0.988 and 1.180 at 0.5 %, 1 %, 2 % and 5 % — i.e. no enrichment. The same model exceeds
**0.80** AUROC on the protein-side MF-PCBA benchmark.

**The numbers above 0.9 are decoy-construction artefacts, and the paper's own swap test shows it.**
RNAsmol's 0.974 on ROBIN does not move when the RNA targets are permuted (+0.1 %). A score that
survives destroying the RNA assignment is a score about the ligands.

## 2. The review ran our decoy-receptor benchmark, and got our answer

Section 5.2.2 defines a *target swapping* test: apply a permutation σ to the RNAs in the test set so
each triplet (R, L, y) becomes (σ(R), L, y), do not retrain, and compare. The paper's reading of it:

> *"Unchanged performance despite permuted data suggests that the model relies primarily on ligand
> features, while decreased performance suggests effective capture of specific RNA-ligand interaction
> information."*

**That is the experiment our decoy-receptor benchmark performs**, pre-registered independently in
[`prereg_decoy_benchmark.md`](prereg_decoy_benchmark.md) and run on docking rather than on learned
models. Both ask whether a method knows *which* RNA it is looking at, by giving it the wrong one.

| | their target-swap result | our decoy-receptor result |
|---|---|---|
| method tested | 6 published ML models | rDock, 10 real G4 receptors vs 5 non-quadruplex RNAs |
| **Boltz-2 / structure-based** | **−0.2 % (0.530 → 0.529)** — no specificity | **win rate 0.560, CI 0.371–0.733** — no specificity |
| what else they found | RNAsmol (Mol) +0.1 %, also ligand-only | 39 of 44 cells have a CI containing 0.5 |
| models that *did* show specificity | RNAmigos 2 −12.0 %, DeepRSMA −46.2 %, GerNA-Bind −30.9 %, RNAsmol (Net) −23.8 % | none of ours |

**The agreement on the structure-based arm is the point.** The leading co-folding model, given the
wrong RNA, scores the same; our docking, given a riboswitch instead of a quadruplex, scores the same.
Two independent routes — one learned, one physics-based — to the same conclusion: *structure-based
scoring on this data does not know which RNA it is looking at.* Our benchmark is not an idiosyncratic
control we invented; it is the control the field's 2026 review chose, and our negative result is
consistent with theirs.

Their swap test also goes one way ours does not: they permute **ligands** as well, and report *"an
even stronger performance drop"*. Our equivalent is the size control
([`tables/benchmark_size_control.csv`](tables/benchmark_size_control.csv)), which asks whether the
ligand side is doing the work via heavy-atom count, and answers no (0.4415 against docking's 0.5035).

## 3. GerNA-Bind: keep it, and now there is a citation for why

shawnwang's read was that GerNA-Bind is worth keeping as the closest comparator because it is also
trained on ROBIN. That holds, and the review supplies independent confirmation of the specific
problem [`results_g_external_predictors.md`](results_g_external_predictors.md) found by reading
GerNA-Bind's own training command. From Appendix F, verbatim:

> *"GerNA-Bind has been tested on both Biosensor and ROBIN datasets. The only model with available
> weights has been trained on the entire dataset, including the test set. Therefore, our assessment
> does not reflect expected model performance in real conditions."*

So the finding in item G — that the released ROBIN checkpoints cannot be used to check a
ROBIN-derived project — is now **a published statement by a third party**, not an inference of ours.
Two independent routes to it: their weight provenance, our `train_model.py --dataset Robin` reading.

What this *adds* beyond item G is how far the contamination reaches. GerNA-Bind's ROBIN AUROC of
0.783 global falls to **0.514 ± 0.005** under target swapping and **0.557 ± 0.002** under ligand
swapping. A model that holds up under neither permutation is substantially reproducing pairs it has
already seen. Its AuPRC tells the same story: 0.232 → 0.105.

**So GerNA-Bind stays in the write-up, in the role it can actually fill.** It is the nearest
methodological neighbour — multimodal, ROBIN-trained, state of the art by the review's own
description ("now among the best performing methods") — and it is an object lesson in the failure
mode this project has spent two runs guarding against. It is not a performance baseline, and no
number of ours should be placed beside its 0.783.

## 4. Where our numbers sit

**Comparability first, because the headline number is not like-for-like.** Their task is RNA–ligand
affinity over six mostly-riboswitch targets; ours is a fold-level question — *does this compound bind
a quadruplex rather than another structured RNA* — over 14 G4 targets. Their AUROC is over couples;
ours is over compounds. The one real overlap is that **NRAS is one of their six targets and one of
our 14**, and **RRE2B is their target and our decoy 1CSL**.

Two rules this table follows, both adopted after the review of 2026-12-23 found it breaking them.

**This project enters its pre-specified primary representation, not its best one.**
[`prereg_s0_deltaZ.md`](prereg_s0_deltaZ.md) names `desc` — the 207 RDKit 2D block — as primary and
treats everything else as an addition to it. So the rows below are `desc207`, chosen before any of
these numbers existed; the 438-row row then improves on it in the only way that costs the reader
nothing, by **nesting the block choice inside the cross-validation loop** (§4b-ii) so that no block
was picked after seeing the rows it is scored on. The 19,032-row cell has no 30-partition run, so it
stays on the pre-specified block at its true *n* of 10. The hindsight-best configurations are in §4b,
labelled as what they are.

**The last column says how many configurations each row is a maximum over**, because a best-of-five
is not a single draw and the reader should not have to work that out. It cuts against this project
in the secondary table, and it cuts against RNAsmol here. The 438-row row is the one case where the
answer is neither "one" nor a maximum: four blocks were available and the choice was made **inside**
the loop, so the figure already carries the cost of making it (§4b-ii).

| | AUROC | *n* | selected from | trained on the test set? | split | error bar over |
|---|---|---|---|---|---|---|
| Boltz-2 on ROBIN | 0.530 | 6 targets × all ROBIN | 1 | no — **zero-shot, never trained on RNA–ligand data** | n/a | none reported |
| GerNA-Bind on ROBIN | 0.783 | ROBIN | 1 | **yes, by the authors' own statement** | n/a | 3 permutation seeds |
| RNAsmol on ROBIN | 0.974 *best* / 0.651 *worst* | ROBIN | **3 released variants** | no | author's own | 3 permutation seeds |
| RSAPred on ROBIN | 0.581 | riboswitches | 1 | no | n/a | none reported |
| **this project, 438-row cell** | **0.6969 ± 0.0105** | 438 compounds, backbone-matched | **4 blocks, chosen inside the CV loop** | **no** | **scaffold-grouped 5-fold** | **30 partitions** |
| **this project, 19,032-row cell** | **0.7062 ± 0.0060** | 19,032 compounds | **1, pre-specified** | **no** | **scaffold-grouped 5-fold** | **10 partitions** |

Read honestly, that says:

1. **This project is ahead of every uncontaminated ROBIN number** — Boltz-2 0.530, RSAPred 0.581,
   RNAsmol (Net) 0.651 — on a split at least as hard as any of theirs. **But the Boltz-2 comparison
   is not like-for-like and must never be quoted without saying so in the same breath:** Boltz-2 is
   zero-shot, was *"not tested on RNA-ligand data"* by its own authors, and is solving affinity
   prediction rather than our fold-level classification. A trained model beating an untrained one is
   the expected direction; what is informative is the *size* of the gap and the fact that 3D
   structure did not help it.
2. **RNAsmol's 0.974 is a best-of-three and does not survive its own control**, falling to
   0.486 when ligands are permuted. Its honest number is the 0.651 of the Net-perturbation variant.
3. **Against GerNA-Bind's 0.783 this project is behind, and that comparison is void.** The authors
   say so.
4. **None of this makes the task solved.** 0.70 on a label with a 23.2 % single-replicate artefact
   rate ([`results_s0_deltaZ.md`](results_s0_deltaZ.md)) is a well-specified feature set meeting a
   noisy ceiling, which is what [`README.md`](README.md) already concluded. The field's own models
   hitting 0.53–0.65 on the same database is evidence that the ceiling is the data, not our method.

**Two methodological points are squarely in this project's favour.**

The first is about selection, and it is what the two nesting experiments produce together rather than
separately. **Whether selection overfits depends on whether the inner loop can see what the outer fold
sees.** It can see the feature block — the inner folds rank the blocks the same way the held-out rows
do, taking the two shape-bearing blocks in 147 of 150 folds — so nesting that choice costs only
**0.0067**. It cannot see the learning rate — the inner folds' preferred hyperparameters do not
transfer — so nesting *that* choice **lost 0.0085** on the same cell
([`results_e_replication.md`](results_e_replication.md)). The same machinery, applied to two kinds of
choice, gives opposite answers, and the reason is legible. That is a stronger methods claim than
either result alone.

The second was previously unsaid. The
review's own convention is mean ± sd over **three** seeds, reported only on its permuted arm — its
main benchmark table carries **no error bar at all**, and several of the models it compares report
none either. This project reports mean ± sd over scaffold partitions with paired per-partition win
counts, and has measured what that *n* buys ([`results_error_bars.md`](results_error_bars.md) §7).
On error-bar practice this work is ahead of the standard it is being measured against.

### 4b. The stronger configurations, stated as selections

These are the configurations an earlier draft put in the table above, plus the two that now bracket
the one which replaced them. Each is a maximum over a choice this project got and the competitors did
not — except the nested row, which pays for that choice. Nothing is hidden; nothing is promoted.

*(sd is the population sd over partitions throughout this run, matching
[`results_s1_spine.md`](results_s1_spine.md); the sample sd would be about 2 % larger at n = 30.)*

| configuration | AUROC | *n* | selected from | status |
|---|---|---|---|---|
| `F-RNA-primary`, EBM `intensive` (17 terms) | **0.7037 ± 0.0083** | 30 | **best of 4 blocks, after the fact** | sound, but a hindsight best |
| `F-RNA-primary`, **block nested in CV** | **0.6969 ± 0.0105** | 30 | 4 blocks, **inside the loop** | **the defensible one — in the table above** |
| `F-RNA-primary`, EBM `desc207` | 0.6821 ± 0.0129 | 30 | **1, pre-specified** | the most conservative |
| `F-RNA-vs-silent`, EBM `desc+intensive` | 0.7073 ± 0.0054 | 10 | **best of 5 blocks** | sound, but a hindsight best |
| `F-RNA-vs-silent`, **tuned HistGB** `ecfp` | 0.7119 ± 0.0067 | 10 | best of 5 blocks **× a 12-point grid** | control now passes, see below |

**All three `F-RNA-primary` rows are on the same 30 partitions, so the distances between them are
measured, not assumed:** hindsight-best beats nested by **0.0067**, and nested beats pre-specified by
**0.0148 on 27 of 30 partitions**. The middle row is the one in the head-to-head table, because it is
the only one of the three that is both better than the conservative choice and free of any claim the
reader has to take on trust.

The last row is the one that should never have faced Boltz-2, for two reasons beyond the selection.
It is the **black-box fingerprint model**, so quoting it while the prose credits a 207-descriptor
additive model misdescribes the method; and on that cell it beats the EBM by only 0.006, which is the
trade [`results_s1_spine.md`](results_s1_spine.md) now states explicitly. Its shuffled-label control
was missing when it was first reported and **has since run and passed** — on shuffled labels the same
tuning loop gives −0.0098, not +0.03 ([`results_e_replication.md`](results_e_replication.md)) — and
its real arm completed all ten partitions at 0.7119.

### 4b-ii. The selection, paid for properly

§4b prices the block choice by labelling it. The better answer is to stop making the choice after
the fact, and that is what [`scripts/j1_block_selection.py`](scripts/j1_block_selection.py) does: for
each outer fold the feature block is chosen by a 4-fold inner cross-validation **on the training part
only**, then fitted and scored on rows that had no part in choosing it. The same correction item E2
applied to hyperparameters, applied to the representation. 30 partitions, EBM throughout.

| configuration, `F-RNA-primary` | AUROC | *n* |
|---|---|---|
| `intensive` (17 terms) — best block, chosen after seeing the scores | 0.7037 ± 0.0083 | 30 |
| **block chosen inside the CV loop** | **0.6969 ± 0.0105** | **30** |
| `desc+intensive` | 0.6923 ± 0.0123 | 30 |
| `desc207` — pre-specified | 0.6821 ± 0.0129 | 30 |
| `ecfp` | 0.6401 ± 0.0218 | 30 |

| paired comparison | difference | leads |
|---|---|---|
| nested selection − best-after-the-fact | **−0.0067** (sd 0.0068) | 3 / 30 |
| **nested selection − pre-specified `desc207`** | **+0.0148** (sd 0.0098) | **27 / 30** |

**The selection is worth 0.0067 AUROC, and that is the whole of the penalty.** So the honest number
is 0.6969, not 0.7037 — but it is still **+0.0148 above the pre-specified block, on 27 of 30
partitions**. This project does not have to choose between reporting honestly and reporting its best:
nesting the choice keeps roughly nine tenths of the gap.

**Why the penalty is so small: the inner loop agrees with the outer truth.** Across 150 outer folds it
picked `intensive` **108 times (72 %)** and `desc+intensive` **39 (26 %)** — the two shape-bearing
blocks take 98 % of folds — with `desc207` twice and `ecfp` once. A selection that reproducible costs
almost nothing to make honestly. The contrast with E2 is the useful part: **hyperparameter choice on
this cell was noise and tuning lost 0.0085, while block choice is stable and nesting it costs
0.0067 against a gain of 0.0148.** Not all selection is overfitting; whether it is depends on whether
the inner loop can see the same thing the outer fold does.

*The `ecfp` row here is **not** the spine's `ecfp` row: this one is the EBM on 2048 bits, while §1 of
[`results_s1_spine.md`](results_s1_spine.md) fits that one block with `HistGradientBoosting`. The two
numbers differ because the models differ, not because either is wrong — and having both on the same
rows and folds finally splits the confound §1 had to defer. See §1 there.*

**For a poster, 0.6969 ± 0.0105 is the number to show.** It answers "how many feature sets did you
try?" before it is asked — five, with the choice inside the loop and the cost measured — and it is a
methods line most posters in this field cannot write.

### 4c. The one-line version for a poster

> *On ROBIN, the leading co-folding model scores 0.530 zero-shot, the best-scoring published model is
> disqualified by its own authors for training on the test set, and the highest remaining number
> comes from a variant whose score survives neither of its own permutation controls. An
> interpretable additive model on scaffold-disjoint splits reaches 0.697 — with its feature set chosen
> inside the cross-validation loop, so that number is what you get running it fresh.*

The interesting claim is not the 0.697. It is that **nothing structural has yet beaten it**, and that
the two published numbers above it both fail a control this project passes. Say the zero-shot caveat
out loud when you say the Boltz-2 number; it costs one clause and it is the first thing a careful
judge will ask.

## 5. What the review says to do next, that we have not done

Two of its recommendations bear directly on this project and are *not* implemented here:

- **Section 4.2.4 asks for evaluation under several splitting strategies**, not one. We report
  scaffold-grouped splits only. A random-split number alongside would quantify how much of our
  0.71 is scaffold leakage — and on this project's own evidence that gap is likely large.
- **Ligand swapping as well as target swapping.** Our size control is a weaker version of it. A full
  ligand permutation on the docking panel is cheap and is the obvious next control.

Both are recorded here rather than done, because neither was in plan v5 and both postdate it.

## Provenance

- `[VERIFIED]` every number attributed to the review was read from the arXiv PDF of
  arXiv:2512.15645v1, text extracted locally; Table 2 and the Appendix F table were read verbatim.
- `[VERIFIED]` every number attributed to this project is from the committed tables in this
  directory, named at each use.
- `[INFERRED]` that their *target swapping* and our *decoy receptor* benchmark test the same thing.
  The protocols differ — they permute assignments within a fixed model, we re-dock into a different
  receptor — and no equivalence is claimed beyond the question both ask.
- **Not claimed:** that our 0.706 and their 0.530 are measurements of the same quantity. The tasks,
  targets, averaging and training regimes all differ — Boltz-2 is zero-shot on an affinity task —
  and the table states each setup so the reader can discount the comparison as they see fit.
- **Not claimed:** that the project's primary rows are its strongest. They are not; §4b gives the
  stronger ones and says what each is a maximum over.
- **Not claimed:** that the review endorses this project. It does not know of it.
