# Results — plan v7 T6: the external test set, a second split, and the ligand permutation

Run 2026-12-24. Pre-registered in [`prereg.md`](prereg.md), committed before the first fit, with
three dated amendments: Amendment 1 (the label audit, written before any scoring), Amendments 2 and
3 (controls, written after T6-A's numbers were in view and declared as post-hoc).

Every number below is `[VERIFIED]` — computed here by the committed scripts in
[`scripts/`](scripts) from the raw ROBIN clone and the deposited archive — unless tagged otherwise.
Figures: [`figures/t6_external_panel.png`](figures/t6_external_panel.png).

---

## 1. The headline, in one paragraph

**The point estimate is good and it does not clear its own null.** Trained on ROBIN's
19,032-compound fold cell and tested on 480 external compounds that are in domain, unambiguously
labelled and absent from the ROBIN library, the model reaches **AUROC 0.7591, bootstrap 95 % CI
0.7026 to 0.8132**, with **AUPRC 0.7396 against a base rate of 0.6271**, a lift of **1.1795**. The
pre-registration declared 0.55 to 0.65, so that bet is recorded as lost in the favourable direction.
**But a label-permutation null, in which ROBIN's labels are shuffled before fitting and the external
compounds are scored unchanged, has standard deviation 0.1434 — wider than the whole bootstrap
interval — and 1 of 30 shuffled models matched or beat 0.7591, giving an empirical p of 0.0645.**
On the 438-row primary cell, 16 of 50 shuffled models beat the observed value and p is 0.3333.

So the honest verdict is that **this phase measures a transfer of about 0.76 whose uncertainty,
correctly measured, still touches chance.** What it does establish firmly is narrower and still
worth having: the ranking is not a size effect and not a crude physicochemical effect (§4), and
the project's own declared primary cell is the better *screening* model even though it has the
worse AUROC (§5). Two post-hoc controls narrow it further. §4c withdraws §4's comparison between
feature blocks, because that contrast varied the learner alongside the block. §4d shows that an
**unfitted plane-of-best-fit score reaches AUROC 0.7241 and AUPRC 0.7859 on the same compounds**,
matching the 19,032-row cell and beating the 438-row cell, so what this phase measures is a
planarity effect and no part of it is demonstrably contributed by the fit. §4b explains why the
bootstrap interval was the wrong instrument here, and the explanation generalises beyond this
phase.

---

## 2. The external set, as it actually is

### 2a. Provenance, checked rather than assumed

| property | value |
|---|---|
| deposit | Mendeley Data **10.17632/cn86scxtx3.1**, CC BY 4.0, published 2026-10-28 `[INHERITED]` |
| authors | Li, Liu, Li, Gao, Cui `[INHERITED]` |
| accompanying manuscript | *"Drug-repurposing screening for potential G-quadruplex ligands using a fingerprint-based multilayer perceptron: experimental evaluation of Adavosertib"*, submitted to *Eur J Med Chem* `[INHERITED` from the deposit's README`]` |
| file | `ADA_EJMC_01_dataset.zip`, 111,546 bytes, SHA-256 `a315abcc…bbf3e0` |
| the table | `01_dataset/chembl_curated_records.csv`, MD5 `9c169d78…dd0d9`, matching the archive's own `MANIFEST.md` |

The copy analysed here has the SHA-256 the Mendeley file API reports for the deposited file, so it
is that file byte for byte.

**The deposited counts reproduce exactly: 954 records, 441 class-1 and 513 class-0**, against the
954 / 441 / 513 the deposit's description and plan v7 T6 both state. All 954 SMILES parse, and none
produces a non-finite descriptor.

### 2b. What the labels mean, recovered from the data

**Every record is an IC50 in nM, and the class rule is the numeric value alone: below 1,000 nM is
class 1.** The deposit never states the rule; it is recovered here, where class-1 spans 0.2 to
990 nM and class-0 spans 1,000 to 6,800,000 nM with no overlap.

**Two problems, both in the deposit rather than in this analysis.**

First, **the relation is ignored by that rule.** Only 353 of 954 records are equalities; 260 are
`<`, 206 are `<=` and 135 are `>`. **101 class-0 records carry `<` or `<=` at a value of exactly
1,000 nM**, so each states that the IC50 is at most 1 µM — the class-1 condition — and is negative
only because the printed figure is 1,000 rather than 999. That is **19.7 % of the deposited negative
class**, mislabelled against the set's own rule.

Second, **the set is not one row per compound.** 932 unique ChEMBL IDs and 932 unique SMILES across
954 records: 15 compounds repeat, contributing 22 extra rows, and one compound carries both classes.

Both are handled by the strata Amendment 1 declared, and **every stratum is reported** — the set as
deposited beside the cleaned one, because dropping rows to improve a number is the behaviour the
project's rules exist to prevent.

### 2c. How far outside ROBIN's chemistry it sits

The external compounds are genuinely distant from the training library, which is what makes the test
worth running:

- **Median nearest-neighbour ECFP4 Tanimoto to the ROBIN library is 0.405** (90th percentile
  0.5278), measured against all 24,570 parsed library SMILES of 24,572.
- **Standing rule 6's 0.4 floor therefore refuses 41.6 % of the surviving set** — 395 of 950
  compounds the tool declines to score.
- Only **74 of 950** share a Bemis-Murcko scaffold with the library.
- **4 compounds are in the ROBIN library outright** and are dropped before any metric. All four are
  class 0, among them AVASIMIBE.

That the median external compound sits almost exactly at the applicability floor is the strongest
argument against a trivial-similarity reading of the transfer: this is close to the furthest
chemistry the tool will accept, not a neighbourhood of the training set.

### 2d. One convergence worth recording

The deposit's README states that its own deduplication used **Butina clustering at Tanimoto 0.4**,
which is the construction and the cutoff T6-B uses for its cluster split and the floor standing rule
6 derives from this library's internal similarity. The two were arrived at independently.

---

## 3. T6-A — the transfer, by cell and stratum

From [`tables/t6a_external_cells.csv`](tables/t6a_external_cells.csv). Base rates differ between
strata, so AUPRC travels with its base rate throughout, per standing rule 2b.

### F-RNA-vs-silent, trained on 19,032 rows with 604 positives

| stratum | n | base rate | AUROC [95 % CI] | AUPRC | lift |
|---|---|---|---|---|---|
| **primary: in domain, unambiguous, deduplicated** | 480 | 0.6271 | **0.7591** [0.7026, 0.8132] | 0.7396 | 1.1795 |
| in domain, unambiguous | 487 | 0.6181 | 0.7634 [0.7113, 0.8137] | 0.7374 | 1.1930 |
| unambiguous, deduplicated, domain ignored | 827 | 0.5320 | 0.7624 [0.7256, 0.7961] | 0.6852 | 1.2879 |
| in domain | 555 | 0.5423 | 0.7155 [0.6711, 0.7611] | 0.6466 | 1.1922 |
| in domain, deduplicated | 548 | 0.5493 | 0.7111 [0.6647, 0.7561] | 0.6483 | 1.1803 |
| **as deposited** (overlaps dropped only) | 950 | 0.4642 | 0.7035 [0.6674, 0.7363] | 0.5694 | 1.2266 |
| primary, also scaffold-disjoint | 442 | 0.6810 | 0.7111 [0.6505, 0.7735] | 0.7448 | 1.0937 |
| scaffold-disjoint | 876 | 0.5011 | 0.6775 [0.6375, 0.7150] | 0.5790 | 1.1553 |
| in domain, scaffold-disjoint | 513 | 0.5867 | 0.6710 [0.6183, 0.7244] | 0.6505 | 1.1087 |

### F-RNA-primary, trained on 438 rows with 143 positives

| stratum | n | base rate | AUROC [95 % CI] | AUPRC | lift |
|---|---|---|---|---|---|
| **primary** | 480 | 0.6271 | **0.6482** [0.5958, 0.6998] | 0.7256 | 1.1571 |
| unambiguous, deduplicated, domain ignored | 827 | 0.5320 | 0.6618 [0.6222, 0.6975] | 0.6428 | 1.2082 |
| in domain, unambiguous | 487 | 0.6181 | 0.6488 [0.5964, 0.6994] | 0.7189 | 1.1632 |
| scaffold-disjoint | 876 | 0.5011 | 0.6504 [0.6129, 0.6854] | 0.6260 | 1.2491 |
| primary, also scaffold-disjoint | 442 | 0.6810 | 0.6397 [0.5803, 0.6961] | 0.7684 | 1.1283 |
| as deposited | 950 | 0.4642 | 0.6336 [0.5971, 0.6664] | 0.5674 | 1.2224 |
| in domain | 555 | 0.5423 | 0.6134 [0.5653, 0.6611] | 0.6320 | 1.1653 |
| in domain, deduplicated | 548 | 0.5493 | 0.6119 [0.5632, 0.6608] | 0.6371 | 1.1599 |
| in domain, scaffold-disjoint | 513 | 0.5867 | 0.6052 [0.5539, 0.6537] | 0.6701 | 1.1420 |

**Every stratum on both cells clears 0.5 with its whole interval, and the lowest figure anywhere is
0.6052.** Restricting to scaffold-disjoint compounds costs the 19,032-row cell 0.0480 on the primary
stratum and leaves it at 0.7111, so the transfer is not scaffold overlap.

### The three declared predictions

| prediction | outcome |
|---|---|
| AUROC 0.55–0.65 on the in-domain stratum of the 19k cell, lower bound above 0.50 | **LOST.** The in-domain figure is 0.7155 [0.6711, 0.7611] and the primary stratum 0.7591. Above the range, in the favourable direction. |
| the 19k cell beats the 438-row cell | **WON on AUROC**, 0.7591 against 0.6482 — and reversed on enrichment, §5. |
| the in-domain stratum scores above the as-deposited stratum | **SPLIT.** Won on the 19k cell, 0.7155 against 0.7035. **Lost on the 438-row cell, 0.6134 against 0.6336.** |

Per the pre-registration's own table, an AUROC at or above 0.65 obliges the project to explain why a
fold-selectivity label predicts a potency label. §4 is that explanation, and it is a measurement
rather than a story.

---

## 4. T6-D — what carries the transfer

From [`tables/t6d_transfer_controls.csv`](tables/t6d_transfer_controls.csv), primary stratum,
n = 480, base rate 0.6271. Phase 3 found heavy-atom count reproducing a docking AUROC to four
decimal places, so this project does not report a transfer result until the trivial explanations
have been measured.

| feature block | 19,032-row cell | 438-row cell |
|---|---|---|
| **207 named descriptors** | **0.7591** [0.7026, 0.8132] | **0.6482** [0.5958, 0.6998] |
| 2048-bit ECFP4 fingerprint | 0.5398 [0.4878, 0.5950] | 0.7442 [0.6961, 0.7916] |
| heavy-atom count alone | 0.3728 [0.3215, 0.4264] | 0.5085 [0.4545, 0.5622] |
| molecular weight + AlogP | 0.4071 [0.3490, 0.4632] | 0.4780 [0.4211, 0.5310] |

**The transfer is not a size effect and not a crude physicochemical one.** Heavy-atom count alone
gives 0.5085 on the 438-row cell and **0.3728 on the 19,032-row cell**, which is below chance and
outside its interval — a size model trained on ROBIN ranks the external labels backwards. Molecular
weight with AlogP, the two physicochemical fields the deposit ships in its own table, gives 0.4071
and 0.4780. Neither block comes near the 0.02 margin Amendment 2 set for declaring a size effect.

**The block comparison in the table above is confounded, and no claim should be drawn from it.**
These rows copy `s1_spine.py` line 117, which fits the fingerprint with HistGradientBoosting and
every other block with the EBM, so the fingerprint-versus-descriptor contrast varies block and
model together. That is the confound the project already caught once in its own spine, and this
phase inherited it.

Two post-hoc controls were run after this section was committed, and their tables are in
[`tables/t6h_block_model.csv`](tables/t6h_block_model.csv) and
[`tables/t6h_shape_baseline.csv`](tables/t6h_shape_baseline.csv), produced by
[`scripts/t6h_shape_baseline.py`](scripts/t6h_shape_baseline.py). **Read those two tables before
quoting anything in this section.** They show that holding the model fixed reverses which block
wins in both directions, and that an unfitted plane-of-best-fit score beats both fitted cells on
AUPRC. They are interpreted in §4c and §4d below, which were written under Amendment 4.

---

## 4b. The permutation null on the transfer, and why the bootstrap interval misled

From [`tables/t6d_transfer_permutation.csv`](tables/t6d_transfer_permutation.csv). ROBIN's labels
are shuffled, the model is refitted end to end, and the external compounds are scored unchanged.
Primary stratum throughout.

| | 19,032-row cell | 438-row cell |
|---|---|---|
| observed AUROC | 0.7591 | 0.6482 |
| bootstrap 95 % CI, width | [0.7026, 0.8132], 0.1106 | [0.5958, 0.6998], 0.1040 |
| permutations | 30 | 50 |
| null mean | 0.5248 | 0.4923 |
| **null sd** | **0.1434** | **0.1883** |
| null range | 0.2741 – 0.7997 | 0.1714 – 0.8577 |
| null 95th percentile | 0.7252 | 0.7558 |
| permutations ≥ observed | **1 of 30** | **16 of 50** |
| **empirical p** | **0.0645** | **0.3333** |

**Both nulls centre near 0.5, so nothing is leaking.** The means are 0.5248 and 0.4923, and
Amendment 2 fixed in advance that a mean well above 0.5 would mean the pipeline leaks through
something other than the compound-to-label map. It does not.

**The nulls are enormously wide, and that is the finding.** A single shuffled model reached 0.8577
on the 438-row cell and 0.7997 on the 19,032-row cell. The null standard deviation exceeds the
width of the bootstrap confidence interval on both cells.

**Why.** The bootstrap resamples the test compounds while holding the fitted model fixed, so it
measures test-set sampling alone. On a single external test set the dominant variance is not in the
test compounds but in the **fitted model**: each permutation produces a different arbitrary function
of chemistry, and the external labels themselves track chemistry, so an arbitrary chemistry-sensitive
function has a substantial chance of partly aligning with them. An external AUROC is therefore much
easier to obtain by accident than its bootstrap interval suggests, and **a bootstrap interval is not
evidence that an external transfer is real.** Only the permutation null speaks to that.

This is the same shape of error the project already found in its own published seed error bars,
which measured an internal validation split rather than uncertainty about the claim. Both cases are
an interval computed over the wrong axis. **The rule this phase adds: an external-set result is
reported with a label-permutation null beside it or not reported as a transfer.**

**What the 30 permutations can and cannot support.** At 30 permutations the smallest attainable p is
1/31 = 0.0323, so a null result could not have been strongly significant whatever happened, and
0.0645 means exactly one shuffled model out of thirty beat the observation. One EBM fit on the
19,032-row cell costs about 150 s here; Amendment 2 declared 50 permutations and the 19,032-row cell
ran 30 of them for that reason, with the 438-row cell keeping all 50. Fewer permutations widens the
p, so the shortfall makes this result look worse rather than better, and more permutations are the
single cheapest way to sharpen this phase.

## 4c. Separating block from model, which withdraws §4's block comparison

From [`tables/t6h_block_model.csv`](tables/t6h_block_model.csv), produced post-hoc under
Amendment 4 by [`scripts/t6h_shape_baseline.py`](scripts/t6h_shape_baseline.py). Both feature
blocks crossed with both learners on the 438-row cell, same primary stratum, n = 480, base rate
0.6271.

| feature block | EBM | HistGradientBoosting |
|---|---|---|
| 207 named descriptors | **0.6482** | 0.5589 |
| 2048-bit ECFP4 fingerprint | 0.5391 | **0.7442** |

**Which feature block transfers better depends on which learner reads it, and the two answers
point opposite ways.** Holding the EBM fixed, the named descriptors beat the fingerprint by
**+0.1091**. Holding HistGradientBoosting fixed, the fingerprint beats the named descriptors by
**+0.1853**. §4's table paired 0.6482 against 0.7442 and read the 0.0960 between them as a
property of the feature block, although those two cells differ in both factors at once and the
0.0960 is smaller than either single-factor effect measured here. **§4's block comparison on this
cell is withdrawn.** This phase makes no claim about which feature block transfers better, because
its own design cannot support one.

Two consequences carry outward. The 19,032-row column of §4's table has the same structure, so the
+0.2193 it shows for the named descriptors there is equally a block-and-model difference and is
withdrawn on the same grounds; the corresponding grid was never run on that cell, and running it
costs four fits of about 150 s each. And the reading that representation flips with training size
rests on exactly those two confounded contrasts, so what the data support is narrower:
**the fingerprint transfers well on the 438-row cell when HistGradientBoosting reads it, which is
the one combination `s1_spine.py` line 117 happens to fit.** Whether that belongs to the block, to
the learner, or to the pairing is not separated here.

The methodological point is worth stating plainly, because §4 made the error after naming it.
§4's own paragraph says the contrast varies block and model together, and then quotes the contrast
anyway. **Naming a confound does not discharge it**, and the only remedy is the grid.

---

## 4d. An unfitted planarity score reproduces the transfer

From [`tables/t6h_shape_baseline.csv`](tables/t6h_shape_baseline.csv), same 480 compounds, same
base rate 0.6271. Plane of best fit is computed from one ETKDG v3 conformer per compound at seed
`0xC0FFEE` with MMFF optimisation and used directly as `-PBF`, with nothing fitted and no ROBIN
data entering at scoring time.

| score | AUROC | AUPRC | lift over base rate |
|---|---|---|---|
| plane of best fit, **nothing fitted** | 0.7241 | **0.7859** | **1.2533** |
| 207 descriptors, 19,032-row cell | **0.7591** | 0.7396 | 1.1795 |
| 207 descriptors, 438-row cell | 0.6482 | 0.7256 | 1.1571 |

Paired over 2,000 bootstrap resamples of the difference: unfitted PBF minus the 19,032-row cell is
**−0.0350 [−0.1108, +0.0396]**, above zero in 18.1 % of resamples, so the two are not
distinguishable on this set; minus the 438-row cell it is **+0.0759 [+0.0022, +0.1502]**, above
zero in 98.2 % of resamples, so the unfitted baseline wins.

**One geometric number, computed from the molecule and fitted to nothing, transfers to this
external set as well as a 207-term model trained on 19,032 ROBIN rows, and beats the 438-row cell
this project ships.** On AUPRC, which plan v7 T1 makes the reported metric, the unfitted baseline
is ahead of both cells at 0.7859 against 0.7396 and 0.7256. The reading of §3's headline is
therefore that **the external transfer is a planarity effect**, and what ROBIN's labels add on top
of planarity on this set is not measurable here.

That is consistent with the rest of the project rather than at odds with it. The one cross-phase
narrative the results support is that a quadruplex presents a flat face rather than a pocket, so
flat aromatic surface drives binding; `pbf` ranks 5 of 224 in the spine's importance table and is
monotone at Spearman −0.923 with a zero crossing at 0.758 Å. A phase that then finds planarity
alone carrying the external transfer is recovering the narrative's own prediction, which is the
outcome the narrative would have been judged on had anyone declared it in advance. What the result
costs is the separate claim that the fitted model is what transferred.

The same baseline was computed independently in this project's phase 8 work, from a different
script against the same per-compound table, and the two agree to four decimal places: 0.7241 and
0.7241 on AUROC, 0.7859 against 0.7860 on AUPRC, −0.0350 against −0.0356 and +0.0759 against
+0.0777 on the two paired differences. Agreement between two implementations is not evidence that
the quantity means what it is taken to mean, although it does remove arithmetic error as an
explanation.

Four caveats belong with this, and none of them is small.

- The baseline is **post-hoc**. It was not pre-registered, so it is reported as a control rather
  than as a competitor this phase set out to beat, and a reader is entitled to ask how many other
  single descriptors would have been tried had this one failed. The honest answer is that `pbf`
  was chosen because it already ranked 5 of 224 inside ROBIN, which is a weak form of selection on
  prior evidence rather than on these labels, and the project cannot prove it would have stopped
  at one.
- It uses **a single conformer**, so a compound whose plane of best fit depends on which conformer
  the embedding returns is scored arbitrarily. The sensitivity to that choice was not measured, and
  measuring it would take an ensemble per compound.
- **No permutation null has been run against the 0.7241.** §4b's null applies to the fitted cells,
  where shuffling ROBIN's labels changes the fitted function; an unfitted score has no labels to
  shuffle, so the equivalent control is a different construction and does not exist yet. The
  baseline therefore carries no p-value in this file.
- A planarity score and an external label set **could agree for reasons that have nothing to do
  with G-quadruplex binding**. Flat aromatic compounds are over-represented among the actives of
  many assays, and this deposit's class rule is a single IC50 cutoff on one endpoint. Nothing
  measured here separates a quadruplex-specific planarity effect from a general one, and §8 should
  be read with that in mind.

---

## 5. T6-E — the same models in user units, where the picture changes

From [`tables/t6e_enrichment.csv`](tables/t6e_enrichment.csv), primary stratum, base rate 0.6271.
A base rate that high caps enrichment at **1.5946** by construction, so the column has little
headroom and a modest figure is not by itself damning.

| top % of ranking | compounds | 19,032-row cell | 438-row cell |
|---|---|---|---|
| 1 % | 5 | **0.0000** (0 actives) | **1.2757** (4 actives) |
| 2 % | 10 | 0.3189 (2) | **1.4352** (9) |
| 5 % | 24 | 0.7973 (12) | 1.3953 (21) |
| 10 % | 48 | **0.8970** (27) | 1.1628 (35) |
| 20 % | 96 | 1.1462 (69) | 1.1628 (70) |
| 50 % | 240 | 1.2890 (194) | 1.1561 (174) |
| compounds to screen to find ten actives | — | **20** | **11** |

**The cell with the better AUROC has the worse head of its list, and the reversal is complete.** The
19,032-row cell holds AUROC 0.7591 while its five highest-scoring external compounds contain no
actives at all and its top decile enriches at 0.8970, below the base rate. The 438-row cell holds
AUROC 0.6482 while reaching **1.4352 at the top 2 %**, which is 90 % of the ceiling the base rate
allows, and it finds ten actives in 11 compounds against the other cell's 20.

Amendment 3 fixed the reading of an enrichment at or below 1.0 at the top decile before the table was
computed, and the 19,032-row cell returns 0.8970: **its useful separation sits in the middle of the
ranking, not at its head.** For a screening tool that is the part that matters, and this is the
clearest evidence the project has for plan v7 T1's own instruction to headline enrichment rather
than AUROC. It also means **the project's declared primary cell is the better screening model**, and
the larger cell is the better whole-ranking model, so the two cannot be collapsed into one headline.

---

## 6. T6-B — a second splitting strategy

From [`tables/t6b_split_strategies.csv`](tables/t6b_split_strategies.csv) and
[`tables/t6b_split_paired.csv`](tables/t6b_split_paired.csv). F-RNA-primary, 438 compounds, 143
positives, the 207 named descriptors and the spine EBM held fixed. 30 partitions, population sd.

**Group structure, which is the reason the comparison was run:** 246 Bemis-Murcko scaffolds of which
**190 are singletons**, against 191 Butina clusters at Tanimoto 0.4 of which 132 are singletons, over
438 compounds.

| strategy | groups | mean AUROC | sd |
|---|---|---|---|
| random, compound-level | 438 | 0.6929 | 0.0135 |
| scaffold, the incumbent | 246 | 0.6821 | 0.0129 |
| Butina cluster at 0.4 | 191 | 0.6799 | 0.0146 |

Paired per-partition differences, the project's convention:

| comparison | mean | sd | wins / ties / losses |
|---|---|---|---|
| random − scaffold | +0.0108 | 0.0205 | 20 / 0 / 10 |
| scaffold − cluster | +0.0022 | 0.0185 | 16 / 0 / 14 |
| random − cluster | +0.0130 | 0.0200 | 23 / 0 / 7 |

**Both declared predictions hold.** The ordering is random ≥ scaffold ≥ cluster as predicted, and the
random-to-scaffold gap is 0.0108, inside the declared bound of 0.02.

**What it means, stated plainly.** The scaffold split is barely harder than a random one, and the
cluster split is not meaningfully harder than the scaffold split — 16 wins in 30 is a coin flip.
With 190 of 246 scaffold groups holding a single compound, grouping by scaffold cannot separate much
that a random split does not, so **"scaffold-grouped" names the construction rather than a severe
stress test on this cell.** The number is stable across all three strategies, which is the
reassuring half; the stress test is mild, which is the half to say out loud before a reviewer does.
The scaffold figure of **0.6821** reproduces the project's published pre-specified `desc207` value on
this cell exactly.

---

## 7. T6-C — the ligand permutation control

From [`tables/t6c_permutation_summary.json`](tables/t6c_permutation_summary.json) and
[`tables/t6c_permutation.csv`](tables/t6c_permutation.csv). F-RNA-primary, 438 compounds, 143
positives, base rate 0.3265, the 207 named descriptors, scaffold partition 0 held fixed. The label
vector is permuted and the model refitted end to end — not re-scored from a fitted model — **200
times, seed 0**.

| | value |
|---|---|
| observed AUROC | 0.6805 |
| permutations | 200 |
| permuted mean | 0.4802 |
| permuted sd | 0.0420 |
| permuted range | 0.4031 – 0.6048 |
| permuted 5th / 95th percentile | 0.4160 / 0.5518 |
| permutations ≥ observed | **0 of 200** |
| **empirical p** | **0.00498** |

**The control passes, at the floor the permutation count allows.** No shuffled model out of two
hundred reached the observed value, and the pre-registered expectation of a null centred on 0.500
with p ≤ 0.005 is met — 0.00498 is 1/201, the smallest value 200 permutations can produce. The null
mean sits a little below 0.5 at 0.4802, which is ordinary for a grouped null on 143 positives and is
reported rather than rounded.

**The comparison with §4b is the useful part.** The same model, the same cell, the same 207
descriptors: the null standard deviation is **0.0420 within ROBIN** and **0.1883 on the external
test set**, four and a half times wider. Within ROBIN the figure is an out-of-fold average over five
folds and 438 compounds with the grouping preserved, so the arbitrary component of each shuffled fit
is largely averaged out. On a single external test set there is no such averaging: one fit produces
one arbitrary ranking, and its AUROC against a chemically coherent label axis lands anywhere from
0.17 to 0.86. **A within-study permutation control passing is no evidence that an external one will,
and this phase has both numbers to prove it.**

---

## 8. What this phase does not support

- **No claim that the transfer is established.** The point estimate is 0.7591 and the empirical p
  against a label-permutation null is 0.0645 on 30 permutations. Say *measured at 0.76, p = 0.0645
  against a shuffled-label null*, never *validated externally*.
- **No claim that any external compound binds a quadruplex.** Their labels are reported as theirs.
- **No comparison against the deposit's own ECFP4-MLP**, which was trained on this test set. The
  `ecfp4` row in §4 is this project's model on a fingerprint block, not their model.
- **No claim that one feature block transfers better than another.** §4c withdraws that
  comparison on both cells, because the spine fits the fingerprint with a different learner and
  the two factors were never separated on the 19,032-row cell.
- **No claim that fitting adds anything on top of planarity.** §4d's unfitted plane-of-best-fit
  score matches the 19,032-row cell and beats the 438-row cell, and the paired interval against
  the larger cell contains zero. Whether the 207 descriptors contribute beyond shape on this set
  is unresolved, and this phase does not assert that they do.
- **No null behind the planarity baseline.** §4d's 0.7241 carries no p-value, because shuffling
  ROBIN's labels cannot perturb a score that is not fitted, so the equivalent control is a
  different construction and has yet to be built.
- **No claim that fold selectivity and G4 activity are the same quantity.** The transfer says a
  model trained on one ranks the other above chance; §4 says the ranking rests on physical
  descriptors rather than on size. Neither licenses treating the labels as interchangeable.
- **No claim about where on a quadruplex anything binds.** Unchanged from every earlier phase.
- **Nothing about 41.6 % of the deposited set**, which the applicability floor refuses. The transfer
  figure describes the compounds the tool agreed to score, and the refusal rate is reported beside
  it rather than buried.
- **No revision of any earlier phase.** T6-B's cluster figure sits beside the scaffold number, not
  in place of it.

---

## 9. Numbers this file reports that are not in a committed table

None. Every figure above is read from a table in [`tables/`](tables), and
[`scripts/t6g_verify.py`](scripts/t6g_verify.py) re-reads each one and fails if any disagrees.
