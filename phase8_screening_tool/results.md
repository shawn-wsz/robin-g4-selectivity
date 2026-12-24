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

## Files

- `scripts/t1_features.py` — features, importing the committed Phase 2 and spine definitions
- `scripts/t1_library_chembl_fda.py`, `t1_library_robin.py`, `t1_published_ligands.py` — the three libraries
- `scripts/t1_library_fda.py` — the openFDA/PubChem route that amendment A2 abandoned, kept so the dead end is on the record
- `scripts/t1_screen.py` — the gate, the two shipped fits, the scoring and the candidate tables
- `scripts/t1_label_transfer.py` — label transfer against population transfer (§4)
- `scripts/t1_explain_silent.py` — the silent cell's own explanations and its term importance
- `scripts/t1_panel.py` — the two-panel figure
- `panels/t1_screening_panel.png` — §4 and §6 as one figure
- `tables/` — 22 committed tables, named in the sections above
