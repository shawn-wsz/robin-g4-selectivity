# Phase 8 — the screening tool run at scale (plan v7, T1 and T5)

Run 2026-12-24. Pre-registered in `prereg.md`, committed before any fit, with two dated
amendments (A1, A2) also written before the runs they govern. Every number below carries
`[VERIFIED]` where it was computed in this phase and re-read from the committed table beside
it, `[INHERITED]` where it comes from a source outside this project, and `[INFERRED]` where
it is a reading rather than a measurement.

## 1. What was run

The committed 224-term explainable boosting model — 207 RDKit 2D descriptors plus 17
intensive shape and planarity terms — was refitted, gated on the 0.4 Tanimoto applicability
floor (README standing rules 6 and 7), and used to score three libraries:

| library | what it is | rows | featurised | in domain at 0.4 |
|---|---|---|---|---|
| **B, `chembl_approved`** | approved small molecules with ChEMBL structures | 1,708 | 1,694 | **1,228** |
| **A, `robin_excluded`** | the ROBIN compounds dropped from the 19,190 complete-case set | 5,382 | 5,327 | 3,908 |
| **T5, `published`** | the published quadruplex ligands plan v7 lists | 9 | 9 | 4 |

All `[VERIFIED]`, from `tables/t1_summary_*.json`.

## 2. The reproduction gate passed, so the rest of the phase is licensed

P1 required the refit to reproduce `rerun_2026-12-23/tables/s1_spine_cells.csv` to a mean
absolute per-partition difference of 0.010 and a 10-partition mean within 0.020.

| | here | committed | difference |
|---|---|---|---|
| mean AUROC, partitions 0–9, F-RNA-primary | 0.6884 | 0.6890 | **−0.00067** |
| mean absolute per-partition difference | | | **0.00110** |
| largest single-partition difference | 0.6937 (p4) | 0.6984 (p4) | −0.0046 |

**P1 passes** `[VERIFIED, tables/t1_reproduction.csv]`. None of the ten partitions is
bit-exact, which the prereg expected and does not count against the gate.

The term curves reproduce too. Fitting F-RNA-vs-silent here and comparing against the
committed `s1_ebm_term_importance.csv`, which was fitted on that same cell, **9 of the
committed top 10 terms are in this run's top 10**, and `pbf` sits at **rank 7 of 224,
importance 0.0738, against the committed rank 5, importance 0.0841**
`[VERIFIED, tables/t1_shipped_term_importance_silent.csv]`.

## 3. The applicability gate refuses more than a quarter of approved drugs

At the committed 0.4 floor the tool **refuses 466 of 1,694 approved drugs, 27.51 %**, and
scores the other 1,228. Median nearest-neighbour Tanimoto to the ROBIN library is 0.578
`[VERIFIED, tables/t1_ad_audit_chembl_approved.csv]`. Across the eight floors the Phase 5b
threshold study derived, the refusal rate runs from 7.26 % at 0.279 to 46.99 % at 0.545.

**P2 is half right and reported as half right.** It pre-stated Library A under 15 % refused
and Library B over 25 %. Library B came in at 27.51 %, clearing its half. Library A came in
at **26.64 %** leave-one-out, far above the 15 % predicted. The *direction* holds, since
27.51 % exceeds 26.64 %, but by 0.87 percentage points rather than the ten or more the
prediction implied, so the reasoning behind it — that approved drugs are chemically further
from a microarray screening deck than the deck's own unscreened members are — is not
supported `[VERIFIED]`.

## 4. The tool enriches on compounds ROBIN screened in full and not on compounds it screened in part

This is the measured part of the phase, and the headline is enrichment and
compounds-to-screen-to-find-ten, not AUROC (standing rule 2b, prereg §5).

| what is being ranked | n | positives | base rate | top-decile lift (95 % CI) | screen to find 10 | at random |
|---|---|---|---|---|---|---|
| six-quadruplex binding, compounds ROBIN screened in full | 19,032 | 604 | 0.0317 | **3.36 (3.01–3.76)** | 94 | 315 |
| three-quadruplex binding, compounds ROBIN screened in full | 18,984 | 452 | 0.0238 | **3.52 (3.07–3.91)** | 119 | 420 |
| three-quadruplex binding, compounds ROBIN screened in part | 3,880 | 81 | 0.0209 | **1.11 (0.50–1.88)** | 431 | 479 |

All `[VERIFIED]`, the first two from `tables/t1_label_transfer.json`, the third from
`tables/t1_summary_robin_excluded.json`. AUROC beside them: 0.708, 0.713, 0.554.

**Amendment A1's prediction fails.** It pre-stated a top-decile lift between 1.3× and 3.5×
on the held-out excluded compounds with a bootstrap interval excluding 1.0. The interval
contains 1.0, so this is reported as **no enrichment**, not as weak enrichment.

**The failure is the population, not the endpoint.** `t1_label_transfer.py` holds the
population fixed and changes only the label: the same shipped six-target model, scored out of
fold on the complete-case compounds and evaluated against the three-target restricted label,
gives **lift 3.52**, slightly *higher* than against its own label. So the three-target
endpoint is not the problem. What breaks the ranking is the 5,382 compounds ROBIN screened
only partially — exactly the risk the prereg named when it said exclusion "may correlate with
assay behaviour" `[VERIFIED]`.

Two things bound this. Library A shares a scaffold with the fitted cell in **6.33 %** of rows
and Library B in **12.75 %**, so neither is scaffold-independent of the training data
`[VERIFIED]`. And the restricted label covers three of the six RNA quadruplexes, so a result
here is evidence about those three.

**The approved-drug library carries no measurement of its own.** 569 of the 1,228 in-domain
approved drugs are ROBIN library members, but only **6 of 561** are positive under the
restricted label, and both cells' bootstrap intervals span 1.0 (primary lift 0.00, interval
0.00–2.00; silent lift 1.67, interval 0.00–5.01). Six positives cannot distinguish any
hypothesis, so this check is reported as **underpowered, not as a result**
`[VERIFIED, tables/t1_member_check.json]`. The compounds-to-screen figure for the approved
drugs is therefore a projection carried over from the labelled cell, as prereg §5 requires,
and never a measurement.

## 5. The two declared cells disagree about which approved drugs look like quadruplex ligands

This is the phase's main finding and it was not predicted.

Over the 1,228 in-domain approved drugs the two cells' scores correlate at Spearman
**+0.338** (p 3.4 × 10⁻³⁴), and their top-50 lists **share 3 compounds**
`[VERIFIED, tables/t1_cell_divergence.json]`. Against the plane-of-best-fit term:

| | Spearman with `pbf` | top-50 below the 0.758 Å crossing | median `pbf` of the top 50 |
|---|---|---|---|
| F-RNA-primary (negatives bind another RNA) | **+0.172** (p 1.4 × 10⁻⁹) | **2 of 50** | 1.073 Å |
| F-RNA-vs-silent (negatives bind nothing) | **−0.286** (p 1.4 × 10⁻²⁴) | **19 of 50** | 0.798 Å |
| all 1,228 in domain | | 301 of 1,228 | 0.937 Å |

**P5 fails on the cell plan v7's tool reports.** It pre-stated that at least 80 % of the top
50 by primary score would have `pbf` below 0.758 Å; 4 % do. The committed planarity curve —
`pbf` rank 5, Spearman −0.923, crossing zero at 0.758 Å — was fitted on **F-RNA-vs-silent**,
and in that cell `pbf` is rank 7 here and the correlation with the score runs the right way.
In F-RNA-primary `pbf` is **rank 25 of 224**
`[VERIFIED, tables/t1_shipped_term_importance.csv]` and the score rises with `pbf`, so the
primary cell ranks bulky saturated amines at the top. **A planarity claim made for the
primary cell is not supported by anything committed, and the committed curve must be quoted
for the cell it was fitted on.**

## 6. Where the published quadruplex ligands land (T5)

Nine of the eleven ligands plan v7 lists were resolved; CX-3543 and QN-302 could not be,
because PubChem refuses every request from this container (amendment A2). Percentiles are
against the 1,228 in-domain approved drugs `[VERIFIED, tables/t1_published_placement.csv]`.

| ligand | in domain | F-RNA-primary percentile | F-RNA-vs-silent percentile | `pbf` (Å) |
|---|---|---|---|---|
| PhenDC3 | refused | 3.6 | **92.3** | 1.334 |
| RHPS4 | refused | 10.1 | **81.4** | 0.467 |
| BRACO-19 | yes | 32.6 | **78.9** | 0.953 |
| mitoxantrone | yes | 1.7 | **77.9** | 0.831 |
| berberine | yes | 17.1 | **77.1** | 0.430 |
| CX-5461 | yes | 45.9 | **75.0** | 1.257 |
| telomestatin | refused | 0.4 | 65.9 | 0.290 |
| TMPyP4 | refused | 11.0 | 47.6 | 1.674 |
| pyridostatin | refused | 2.6 | 37.3 | 1.072 |

**P4 pre-stated at least 6 of 9 in the top quartile. The silent cell gives exactly 6 of 9;
the primary cell gives 0 of 9.** All four in-domain ligands clear the top quartile on the
silent cell and none does on the primary cell. The threshold is met by the cell the project
does not currently ship and missed completely by the cell it does `[VERIFIED]`.

The caveat the prereg attached stands: **berberine, mitoxantrone and CX-5461 are ROBIN
library members the screen calls non-hits on every quadruplex it tested them against**, so
for those three a high silent-cell score is a disagreement with the screen's own label, and
is reported as one rather than as a success.

## 7. The published ligands' domain figures cross-check against Phase 5b, and expose a convention slip

The in-domain counts match the committed Phase 5b table exactly at every floor: 4 of 9 at
0.400, 5 of 9 at 0.357, 6 of 9 at 0.279 `[VERIFIED, tables/t1_ad_audit_published.csv]`.

The individual Tanimotos do not all match, and the cause was run down rather than noted.
Phase 8 desalts both the ligand and the library compound before fingerprinting; the committed
`phase5b_ligand_domain.csv` desalts the **ligand only**. Recomputing all nine under each
convention reproduces the committed `max_tanimoto` column for **9 of 9** under
ligand-only desalting and the committed `max_tanimoto_as_deposited` column for **9 of 9**
under neither `[VERIFIED, tables/t1_tanimoto_convention_check.csv]`.

> README standing rule 7 prescribes the largest fragment "applied before fingerprinting" and
> records that 401 of 24,572 library SMILES are multi-fragment, so the committed column
> applied the rule to one side only. Two values move: BRACO-19 0.413 → 0.419 and
> pyridostatin 0.364 → 0.370. **No in-domain verdict changes at any of the eight floors**,
> so nothing in Phase 5b's conclusions turns on it, but the committed column should be
> relabelled. This is the seventh place in this repository where a committed figure and the
> rule or prose beside it disagree, after the six the 2026-12-24 number audit found.

## 8. The literature check, both directions (P6)

P6 pre-stated that 30 % or fewer of the top 20 would have any published quadruplex binding
evidence. Every one of the 40 names in the union of the two cells' top-20 lists was searched
on PubMed as `<drug> AND G-quadruplex` on 2026-12-24. A record counted as evidence only after
its title and abstract were read and found to report **that drug** binding or stabilising a
quadruplex. **34 of the 40 returned no record at all**
`[VERIFIED, tables/t1_literature_forward.csv]`.

**Hits.** Trientine, 8th on the silent cell, is reported as a quadruplex ligand that
stabilises the c-MYC promoter quadruplex, in three papers
([doi:10.1093/jb/mvm069](https://doi.org/10.1093/jb/mvm069),
[doi:10.1007/s10529-007-9513-4](https://doi.org/10.1007/s10529-007-9513-4),
[doi:10.1016/j.biopha.2007.11.003](https://doi.org/10.1016/j.biopha.2007.11.003)). Imatinib,
19th on the silent cell, binds VEGF quadruplex DNA preferentially over c-MYC, h-Telo and
duplex DNA ([doi:10.1016/j.compbiomed.2024.108683](https://doi.org/10.1016/j.compbiomed.2024.108683)).
Codeine, 11th on the primary cell, sits at the triplex–quadruplex junction of a
SELEX-derived codeine-binding aptamer
([doi:10.1038/s41598-017-15797-5](https://doi.org/10.1038/s41598-017-15797-5)) — counted as a
hit with the caveat that the quadruplex was selected to bind codeine and is not a genomic one.

**Misses, listed because a check that reports only its hits is a cherry-pick.** Pentamidine
(3rd, silent) returned one record, which names it only as the standard antitrypanosomal
comparator ([doi:10.1021/acs.jmedchem.4c00135](https://doi.org/10.1021/acs.jmedchem.4c00135)).
Dopamine (16th, silent) returned 29 records, all quadruplex DNAzyme biosensors with dopamine
as analyte or electron donor, or a quadruplex in the dopamine-transporter gene promoter.
Artesunate (2nd, primary) returned one record, a luminol–artesunate chemiluminescence sensor
([doi:10.1021/acssensors.9b01655](https://doi.org/10.1021/acssensors.9b01655)).

So **2 of 20 on the silent cell and 1 of 20 on the primary cell**, both inside P6's 30 %.
**P6 passes**, and what it establishes is modest: the top of the list is mostly unexplored
chemistry rather than rediscovered chemistry.

### The other direction: drugs the literature calls quadruplex binders, and where the tool puts them

Eight drugs with published evidence were assembled from PubMed **before any ranking was
looked at**. Six are in Library B and all six are in domain. Ranks are out of 1,228
`[VERIFIED, tables/t1_literature_reverse.csv]`.

| drug | source of the evidence | F-RNA-primary rank | F-RNA-vs-silent rank |
|---|---|---|---|
| mitoxantrone | Phase 5b | 1,207 | **272** |
| berberine | Phase 5b | 1,018 | **281** |
| azelastine | [doi:10.1016/j.ejmech.2025.117245](https://doi.org/10.1016/j.ejmech.2025.117245) | 272 | 739 |
| irinotecan | same | 552 | 597 |
| topotecan | [doi:10.1371/journal.ppat.1011131](https://doi.org/10.1371/journal.ppat.1011131) | 1,043 | 591 |
| digoxin | [doi:10.1016/j.bcp.2025.117055](https://doi.org/10.1016/j.bcp.2025.117055) | 862 | 1,201 |

Belotecan and berbamine are not in Library B, since neither is FDA-approved.

**This direction is a miss and is reported as one.** Not one of the six reaches the top 100
on either cell. The two whose evidence comes from this project's own Phase 5b work sit just
inside the top quartile on the silent cell, at the 78th and 77th percentile. The four
reported in the 2023–2025 literature sit at or below the middle of the list. The closest
published analogue of this phase — Moraca and colleagues' ligand-based virtual screen of
FDA-approved drugs against breast-cancer quadruplexes — found azelastine, belotecan and
irinotecan, and this tool ranks azelastine 739th and irinotecan 597th of 1,228 on the cell
that places the reference ligands best.

Literature retrieved from PubMed.

## 9. What the tool emits per candidate

`tables/t1_candidates_<library>.csv`, one row per compound, sorted by the primary score:
predicted score in both declared cells, the four largest named-term contributions under each
cell with the compound's own value for each term (`top_terms`, `top_terms_silent`, in
log-odds), the plane-of-best-fit value and whether it is flatter or less flat than the
0.758 Å crossing, the nearest ROBIN neighbour with its Tanimoto and SMILES, and the
applicability verdict. A worked row, pentamidine under the silent cell:
`fr_amidine=2 (+1.687); EState_VSA9=31.76 (−0.262); fr_NH2=2 (+0.261); fr_ArN=2 (−0.224)` —
the two amidine groups carry the prediction `[VERIFIED]`.

## 10. What this phase does not claim

No compound here is a validated quadruplex binder (standing rule 3). No claim is made about
where on a quadruplex anything binds. A high score is a ranking, and a top-ranked approved
drug is a candidate for testing, not a repurposing result. The approved-drug library is a
third-party compilation tagged `[INHERITED]` (amendment A2) and supports a ranked list and a
refusal count, not any claim resting on it being a complete enumeration of approved drugs.

## 11. What the next phase has to decide

**Which cell the shipped tool reports.** The evidence assembled here points at
F-RNA-vs-silent: its planarity curve is the committed one, its score falls with `pbf` as that
curve says, it places 6 of 9 published quadruplex ligands in the top quartile against the
primary cell's 0, and its cross-validated lift is 3.36 against 1.44. The argument on the
other side is the one Amendment 1 was written for and it has not gone away: the silent
cell's negatives bind nothing at all, so a high silent score may be reading "binds RNA" and
not "binds a quadruplex", which is precisely the confound the backbone-matched primary cell
controls for. **The two cells answer different questions, and the published ligands rank
high in the one that does not control for general RNA binding** `[INFERRED]`. Settling this
needs a test neither cell supplies on its own, and the honest interim position is to ship
both columns with that sentence attached, which is what the candidate tables now do.

## 12. The external test settles §11, and costs the model its headline (amendment A3, post hoc)

§11 closed by saying that settling which cell the tool reports needs a test neither cell
supplies. The external-test phase supplies it: 483 compounds from the deposited ChEMBL
quadruplex-activity set, in domain, label unambiguous and deduplicated, scored by both cells,
with 301 active at a base rate of 0.6232, labelled by assays ROBIN does not run. Everything
below is **post hoc** (amendment A3) and no threshold was fixed before the numbers were seen,
with the one exception named in A3.1.

**This section reconstructs the stratum from T6's own committed per-compound table and gets
483 rows where T6's summary reports 480, with 301 actives in both** `[VERIFIED]`. The three
extra rows are therefore inactives, adding `~label_conflicted` changes nothing because that
stratum holds no conflicted rows, and the difference is unexplained. Every figure below is
quoted against 483 and shifts the base rate by 0.0039 relative to T6's.

### 12.1 The committed 0.758 Å crossing transfers to an independent assay

| side of the crossing | active | inactive | fraction active |
|---|---|---|---|
| below 0.758 Å, flatter | 199 | 66 | **0.751** |
| above 0.758 Å | 102 | 116 | 0.468 |

Odds ratio **3.429**, Fisher exact **p = 1.91 × 10⁻¹⁰**, against a base rate of 0.6232, so the
flat side enriches at **1.205** `[VERIFIED, tables/t1_pbf_crossing_transfer.csv]`. Actives have
median plane-of-best-fit **0.649 Å** against inactives' **0.837 Å**, Mann-Whitney
**p = 8.99 × 10⁻¹⁷**.

**The 0.758 Å value was fitted inside ROBIN on the F-RNA-vs-silent cell and committed in
`rerun_2026-12-23` before these compounds or this assay were in view, so A3.1 applies a number
chosen elsewhere rather than one chosen here.** That makes it the one quantity in this section
that carries a pre-commitment, and it is the strongest mechanistic result the project holds:
a threshold on a single physical property, read off a curve fitted to a microarray binding
screen, divides an independently measured quadruplex-activity set at better than three-to-one
odds.

### 12.2 The single planarity term predicts the external set as well as all 224 terms

| ranking by | AUROC (95 % CI) | AUPRC | lift over 0.6232 | actives in top 24 |
|---|---|---|---|---|
| `pbf` alone, flatter first | 0.7257 (0.6804–0.7726) | **0.7848** | **1.259** | 18 |
| F-RNA-vs-silent, 224 terms | **0.7600** (0.7084–0.8087) | 0.7380 | 1.184 | 12 |
| F-RNA-primary, 224 terms | 0.6481 (0.5923–0.6985) | 0.7215 | 1.158 | **21** |

Paired on the same compounds, 2,000 resamples `[VERIFIED, tables/t1_pbf_paired_auroc.csv]`:

- `pbf` alone minus F-RNA-vs-silent: **−0.0347, 95 % (−0.1089, +0.0340)** — the interval
  contains a tie, so the two are indistinguishable here.
- `pbf` alone minus F-RNA-primary: **+0.0773, 95 % (+0.0056, +0.1464)** — the interval excludes
  a tie, so one committed descriptor out-ranks the 224-term primary model.

On the project's own required metric, AUPRC against its base rate, **the single term is ahead
of both fitted cells**. The external-test phase measured a size baseline (heavy atoms 0.3728)
and a size-and-lipophilicity baseline, and both fail; it did not measure a **shape** baseline,
which is the one that matters, because shape is the mechanism the project's own term table puts
at rank 5 of 224.

**Any external number this project reports has to carry this baseline beside it** `[VERIFIED]`.
The reading that survives is not that the model is worthless but that the model's external
signal is, within the resolution available, the signal of the one term it identified. That is
consistent with the project's narrative rather than against it, because a quadruplex presenting
a flat face predicts exactly this, and it is a stronger claim than an AUROC: the mechanism
transfers even where the fitted model adds nothing detectable on top of it.

One detail cuts against reading the model as a restatement of planarity: on this set the two
are nearly uncorrelated, Spearman **−0.0642** for the silent cell and **−0.1221** for the
primary cell, so the model is not ranking by planarity and arriving at the same place. The two
rankings carry comparable amounts of signal by separate routes, and whether combining them helps
cannot be answered here, because fitting anything on this set after seeing its labels would
destroy the only property that makes it worth having.

### 12.3 At the top of the list the primary cell beats the silent cell, and does not beat planarity

`[VERIFIED, tables/t1_pbf_top_of_list.csv]`, actives found, paired bootstrap on the difference:

| k | chance | F-RNA-primary | `pbf` alone | F-RNA-vs-silent | primary − silent (95 % CI) | P(silent ≥ primary) |
|---|---|---|---|---|---|---|
| 5 | 3.1 | 4 | 4 | 0 | **+4 (+1, +5)** | **0.011** |
| 10 | 6.2 | 9 | 8 | 2 | **+7 (+2, +10)** | **0.004** |
| 24 | 15.0 | 21 | 18 | 12 | **+9 (+3, +15)** | **0.001** |
| 48 | 29.9 | 35 | 42 | 27 | +8 (−1, +18) | 0.064 |
| 97 | 60.4 | 70 | 81 | 70 | 0 (−12, +12) | 0.543 |

**The primary cell places more actives at the top of the external list than the silent cell, and
the paired interval excludes a tie at the top 1 %, 2 % and 5 %, which is the range a screening
tool is judged over.** The advantage disappears by the top 20 %, where the two are level at 70
each. Against `pbf` alone the primary cell's top is not better — +3 at k = 24 with an interval
of (−3, +7) — and from k = 48 onward the single term is ahead, reaching −11 (−23, −1) at k = 97.

So the three rankings separate by where they are read. The silent cell ranks the whole set best
and its top is the worst of the three. The primary cell ranks the whole set worst and its top is
the best, though not better than one descriptor. `pbf` alone ranks the whole set as well as the
silent cell and its top sits between the other two.

### 12.4 The fingerprint block transfers on the primary cell and the descriptor block does not

T6's own controls table holds one row that bears on the cell choice more directly than anything
in §12.2, and the T6 write-up does not read it as a result
`[VERIFIED, .cache/t6_from_pr18/t6d_transfer_controls.csv`, pulled from PR 18`]`:

| train cell | block | model | external AUROC (CI) | external AUPRC | lift over 0.6271 |
|---|---|---|---|---|---|
| F-RNA-primary | ecfp4, 2,048 bits | HistGradientBoosting | **0.7442** (0.6961–0.7916) | **0.7851** | **1.252** |
| F-RNA-primary | desc207 | EBM | 0.6482 (0.5958–0.6998) | 0.7256 | 1.157 |
| F-RNA-vs-silent | ecfp4, 2,048 bits | HistGradientBoosting | 0.5398 (0.4878–0.5950) | 0.6585 | 1.050 |
| F-RNA-vs-silent | desc207 | EBM | 0.7591 (0.7026–0.8132) | 0.7396 | 1.180 |

**The two blocks swap which cell transfers.** The fingerprint carries the primary cell to 0.7442
and the silent cell to 0.5398, while the descriptors carry the silent cell to 0.7591 and the
primary cell to 0.6482. The primary cell's chemistry therefore does transfer to independent
quadruplex-activity data, and the block the shipped tool uses is what loses it.

Three limits hold this down, and the first is the project's own standing correction. Block and
model are confounded in this table exactly as `s1_spine.py` line 117 confounds them, because the
fingerprint arm is fitted with HistGradientBoosting and the descriptor arm with the explainable
model, so the 0.7442 figure is a block-and-model result and not a block result. T6 ran its
label-permutation null on the descriptor block alone, so **no null exists for the 0.7442 figure
and it carries no external performance claim either.** The AUPRC of 0.7851 also sits on top of
the `pbf`-alone AUPRC of 0.7848 to four decimal places, on nearly the same compounds, which is a
coincidence of two numbers rather than a shared mechanism, and it is a reminder of how little
resolution a 483-compound set at a 0.62 base rate actually carries.

What the row does establish is that the backbone-matched primary cell holds external signal,
which the descriptor-block result on its own would deny. Plan v7 already withdrew the claim that
named descriptors beat fingerprints and kept only that the two sit within noise; this row says
that on external transfer they are not within noise, and that they disagree about which cell
works. Interpretability therefore costs something here, and the honest statement of the price is
0.0960 AUROC on the primary cell's external transfer, against the earlier in-ROBIN finding that
it costs nothing.

### 12.5 What this changes about §11

§11 recommended F-RNA-vs-silent on four grounds: the committed planarity curve, the sign of its
`pbf` dependence, 6 of 9 published ligands in its top quartile, and a cross-validated lift of
3.36 against 1.44. **Three of those four survive and the fourth is the one that decides a
screening tool.** The cross-validated lift and the published-ligand placement both describe
behaviour inside ROBIN or on nine compounds; the external set measures the thing the tool is for,
ranking unseen chemistry, and there the primary cell's top is better with the interval excluding
a tie. The counter-argument Amendment 1 was written for is unchanged and is now supported rather
than merely argued: a high silent score reads partly as "binds RNA", which is why it ranks a
broad set well and a top decile badly, falling to 0.8970 against its own base rate in T6's own
enrichment table.

**Neither cell clears a label-permutation null on external AUROC** (silent p = 0.0645 on 30
permutations, primary p = 0.3333 on 50, T6's own figures), so neither carries an external
performance claim at all, and the choice between them rests on the enrichment and
top-of-list figures rather than on either AUROC.

## Files

- `scripts/t1_features.py` — features, importing the committed Phase 2 and spine definitions
- `scripts/t1_library_chembl_fda.py`, `t1_library_robin.py`, `t1_published_ligands.py` — the three libraries
- `scripts/t1_library_fda.py` — the openFDA/PubChem route that amendment A2 abandoned, kept so the dead end is on the record
- `scripts/t1_screen.py` — the gate, the two shipped fits, the scoring and the candidate tables
- `scripts/t1_label_transfer.py` — label transfer against population transfer (§4)
- `scripts/t1_explain_silent.py` — the silent cell's own explanations and its term importance
- `scripts/t1_pbf_baseline.py` — amendment A3: the planarity baseline and the crossing's transfer (§12)
- `scripts/t1_panel.py` — the two-panel figure
- `panels/t1_screening_panel.png` — §4 and §6 as one figure
- `tables/` — 27 committed tables, named in the sections above
