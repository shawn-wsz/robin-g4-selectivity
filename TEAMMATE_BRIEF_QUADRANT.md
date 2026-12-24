# Team brief — QUADRANT, and how good it actually is

Written 2026-12-24, covering the work since the first team brief (`TEAMMATE_BRIEF.md`, PR 15):
Phase 5b, the QUADRANT tool (PR 16), the Phase 8 screen (PR 17) and the external test (PR 18,
merged). Every number here is read from its committed table.

## The honest verdict, first

**QUADRANT is a working screening tool, and its measured skill is modest, real in one setting
and unproven in another.** A compound goes in as a SMILES, the tool refuses it when it sits too
far from the chemistry the model was trained on, and otherwise returns its rank among 24,505
screened compounds together with the named physical terms that produced that rank.

**Inside the screen the model learned from, ranking with QUADRANT finds about three times as
many binders per compound tested as picking at random:** top-decile lift **3.36 (95 % CI
3.01–3.76)**, which is 94 compounds screened to find ten rather than 315. That is clearly better
than chance.

**On an independent published activity set the result is measured at 0.76, p = 0.0645 against a
shuffled-label null.** The set is 480 ChEMBL compounds with their own IC50 measurements, which
the model never saw; AUROC is 0.7591, and the null built by shuffling ROBIN's labels and
refitting has standard deviation 0.1434, with 1 of 30 shuffled models beating the real one. The
phrase to use is "measured at 0.76, p = 0.0645", never "externally validated".

**One unfitted number does the same job on those compounds.** Plane of best fit alone, computed
from the molecule's shape with nothing fitted at all, reaches **AUROC 0.7241 and AUPRC 0.7859**
against the two fitted cells' AUPRC of 0.7396 and 0.7256, so on AUPRC the single descriptor is
ahead of both. **Print that baseline beside every external number the project reports.** What
transfers outside ROBIN is, as far as anything here can measure, flatness.

So the realistic position is a tool with a real and modest edge where its own labels apply, one
genuinely strong mechanistic result (below), and no external performance claim.

## The strongest result the project holds

**A planarity threshold fixed inside ROBIN splits an independent activity set it never saw.**
The model's planarity curve crosses zero at **0.758 Å**, a value fitted on ROBIN and committed
before these compounds or their assays were in view. Applied unchanged, **199 of 264 compounds
flatter than the crossing are active (0.754) against 102 of 216 above it (0.472)**, odds ratio
**3.422**, Fisher **p = 2.74 × 10⁻¹⁰**.

![planarity crossing](brief_figures/quadrant_crossing_transfer.png)

This carries more weight than any AUROC in the project, because it is a falsifiable physical
prediction made in advance that could have failed and did not.

## The tool itself (PR 16, PR 17)

![QUADRANT](brief_figures/quadrant_interface.png)

Over 1,708 approved drugs the tool featurised 1,694, **refused 466 at the 0.4 similarity floor
(27.51 %)** and scored **1,228**, each with its four largest named-term contributions, its
planarity against the 0.758 Å crossing and its nearest ROBIN neighbour. The refit reproduced the
committed model to a mean absolute per-partition difference of **0.0011**. QUADRANT reports a
**rank rather than a probability**, because the committed curve table carries no intercept.

## Three things to say before a judge finds them

1. **The two declared training cells disagree about what a quadruplex-selective compound looks
   like.** Their scores correlate at Spearman **+0.338** and share **3 of their top 50**. Nine
   published quadruplex ligands land **6 of 9 in the top quartile on F-RNA-vs-silent and 0 of 9
   on F-RNA-primary**. Which cell QUADRANT reports is still open; on the external set the
   primary cell wins the top of the list (**1.4352 enrichment at the top 2 %**, ten actives in
   eleven compounds) while the silent cell wins the whole ranking and enriches at **0.8970** in
   its top decile, below the base rate.
2. **Enrichment holds on compounds ROBIN screened in full and vanishes on compounds it screened
   in part**, falling from 3.36 to **1.11 (0.50–1.88)**. Holding the population fixed and
   changing only the label gives 3.52, so the cause is the population rather than the endpoint.
3. **The screen's labels disagree with the published literature wherever both exist.** Berberine,
   mitoxantrone and CX-5461 are in the ROBIN library and the screen calls all three non-hits on
   every one of the 11 quadruplexes each was screened against (Phase 5b), and six drugs the
   literature calls quadruplex binders all fall outside the top 100 of the 1,228 ranked drugs.

## Withdrawn — do not repeat it

**The comparison between feature blocks is withdrawn** (T6 prereg amendment 4, results §4c).
Crossing both blocks with both learners gives desc207 + EBM 0.6482, desc207 + boosting 0.5589,
ECFP4 + EBM 0.5391 and ECFP4 + boosting 0.7442, so holding the learner fixed reverses which
block wins. Named descriptors and fingerprints **sit within noise of each other**, which is all
the licence interpretability needs; the claim that named descriptors beat fingerprints is gone.

## Which figure for which claim

| Claim | Figure |
|---|---|
| The 0.758 Å crossing transfers to an independent assay | [`brief_figures/quadrant_crossing_transfer.png`](brief_figures/quadrant_crossing_transfer.png) |
| The tool runs, refuses, ranks and explains | [`brief_figures/quadrant_interface.png`](brief_figures/quadrant_interface.png) |
| External transfer, its permutation null, the unfitted planarity baseline, and the withdrawn block comparison | [`t6_external_test/figures/t6_external_panel.png`](t6_external_test/figures/t6_external_panel.png), panels A, C and D |
| Enrichment holds in full-screen compounds and vanishes in part-screened ones; the two cells split the published ligands | `phase8_screening_tool/panels/t1_screening_panel.png` (PR 17), panels a and b |
| Where the field's own ligands sit against the library and the 0.4 floor | [`phase5b_external_validation/panels/panel9c_published_ligand_domain.png`](phase5b_external_validation/panels/panel9c_published_ligand_domain.png) |

## Two minutes in front of a judge

Open with the tool on screen and score a compound live, so the output is a ranked candidate with
its chemistry rather than a number. Give the enrichment, 94 compounds to find ten against 315.
Then give the 0.758 Å crossing and its odds ratio of 3.42 on compounds the model never saw, which
is the result that holds up. Close with the external AUROC stated as measured at 0.76, p = 0.0645,
beside the unfitted planarity baseline at 0.7241 — saying it first is worth more than defending
it later.
