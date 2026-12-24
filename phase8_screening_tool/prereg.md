# Phase 8 — pre-registration: running the tool over a compound library

Written 2026-12-24, **before any model was fitted and before any library was scored**.
Covers plan v7 **T1** (run the tool at scale and emit a ranked candidate list) and **T5**
(place the published G-quadruplex ligands on the same scale). Nothing else in plan v7 is in
scope here — README standing rule 4.

One deterministic step ran before this file was committed:
`scripts/t1_features.py … robin`, which computes descriptors, fingerprints and conformers.
It fits nothing and produces no outcome to see, only row counts; those counts are reported
in §7 as they stood when this file was written.

## 1. What the tool is

The model shipped as the scorer is the spine's **explainable boosting machine over the
`desc+intensive` block — 207 RDKit 2D descriptors plus 17 intensive shape and planarity
terms, 224 named terms in total**, with the heavy-atom count carried as the floor and not as
a term, exactly as `rerun_2026-12-23/scripts/s1_spine.py` defines it. Features come from the
two committed featurisers, imported rather than restated, so the tool and the model cannot
drift apart.

**The block is fixed in advance and is not chosen by score.** `desc+intensive` is the block
plan v7 describes throughout, the block whose 224-term importance table and per-term curves
are committed, and the block the planarity curve and its 0.758 Å crossing come from. The
`intensive` block alone scored higher on the primary cell (0.7037 against 0.6923, 30
partitions, `rerun_2026-12-23/tables/j1_block_selection.csv`) `[VERIFIED]`, and choosing it
here on that basis would be exactly the hindsight selection item J1 measured a penalty for.

**Two cells are scored, because the project has two declared fold cells and they ask
different questions.**

| cell | positives | negatives | n | base rate | committed AUROC, 30 partitions |
|---|---|---|---|---|---|
| **F-RNA-primary** | binds ≥1 of the 6 RNA G4s | binds a non-G4 RNA target, no G4 | 438 | 0.3265 | 0.6923 ± 0.0123 `[VERIFIED]` |
| F-RNA-vs-silent | binds ≥1 of the 6 RNA G4s | binds nothing at all | 19,035 | 0.032 | reported in `results_s1_spine.md` |

Candidates are **ranked by the F-RNA-primary score**, which is the backbone-matched primary
fold axis under Amendment 1. The F-RNA-vs-silent score is reported beside it and carries the
enrichment arithmetic, because its negative class is "binds nothing" and its base rate is a
screening hit rate rather than a contrast rate. Where the two rankings disagree, the
disagreement is reported.

**0.6969 is not this tool's number.** That figure is the nested block-selection pipeline —
what a reader gets if they run the selection loop on new data. A tool that ships one fixed
block is correctly described by that block's own out-of-fold figure, **0.6923 ± 0.0123**.

## 2. What the tool emits per candidate

Pre-specified, and no column is added after seeing results:

- predicted fold selectivity, both cells, as the EBM's probability;
- the **top contributing named terms with the compound's value for each**, taken from the
  per-term shape functions, not from a post-hoc attribution method;
- the **plane-of-best-fit value against the 0.758 Å crossing** (`pbf`, rank 5 of 224,
  Spearman −0.923, `rerun_2026-12-23/tables/s1_ebm_curves.csv`) `[VERIFIED]`;
- the **nearest ROBIN neighbour and its Tanimoto**, salt-stripped to the largest fragment
  (README standing rule 7);
- the **applicability verdict** against the 0.4 floor (standing rule 6), with the count of
  refused compounds reported as a headline number, and the sensitivity shown across the
  0.279–0.545 range the published rules span.

**Self-match rule, declared because it would otherwise make the gate vacuous.** Compounds
that are themselves ROBIN library members have a nearest-library-neighbour Tanimoto of
1.000 by self-match. For any library drawn from ROBIN the nearest neighbour is therefore
computed **leave-one-out**, as the README's own derivation of the 0.4 floor does. For an
external library, a compound matching a library member at 1.000 is reported as
**in-library** and is excluded from any claim of external evidence.

## 3. The libraries

**Library A — the ROBIN compounds excluded from the complete-case set.** 5,382 rows
`[VERIFIED]`, SMILES already in hand, no acquisition step. These were excluded because MYCN
was screened on 5,756 compounds only, a data-completeness reason, so many of them still
carry complete RNA-G4 calls — which makes this the one library in scope where **enrichment
can be measured rather than projected**. They are not in the fitted cell.

**Library B — FDA-approved drug substances.** ChEMBL's bulk API and FTP are both refused by
this environment's proxy, which serves `www.ebi.ac.uk` only for requests a different plugin
declares, so plan v7's first-choice acquisition route is not available here. The substitute
is openFDA's Drugs@FDA, which is reachable: the **distinct active ingredients of approved
drug applications**, taken as `count=products.active_ingredients.name.exact` with
`limit=1000` — a fixed, reproducible rule rather than a hand-picked list — with structures
resolved through PubChem by name. Mixtures, inorganics and unresolvable names are dropped,
with every count reported. This is the recognisable-names layer; it is **not** ChEMBL's
approved-drug subset and is not described as one.

## 4. Pre-stated expectations and thresholds

**P1 — reproduction gate.** Refitting the 224-term block on F-RNA-primary over partitions
0–9 reproduces `rerun_2026-12-23/tables/s1_spine_cells.csv`. **Pass: mean absolute
per-partition difference ≤ 0.010 and the 10-partition mean within 0.020 of the committed
value.** Bit-exactness is *not* expected — the committed run used an `interpret` build on the
project owner's own machine and this one does not — so a pass licenses the tool, and a
failure means every number here is tagged as a re-implementation rather than a reproduction.

**P2 — refusal rate.** The gate refuses more of Library B than of Library A.
**Pre-stated: Library A under 15 % refused leave-one-out, Library B over 25 % refused.**
Expected direction, because approved drugs were optimised for oral exposure and ROBIN is a
microarray screening deck.

**P3 — enrichment, measured on Library A.** Top-decile enrichment over the base rate of the
RNA-G4 call among Library A compounds with complete calls. **Pre-stated: between 1.3× and
3.5×, and below the within-ROBIN cross-validated lift.** Below, because exclusion from the
complete-case set may correlate with assay behaviour. A lift whose bootstrap interval
contains 1.0 is reported as no enrichment, not as a weak one.

**P4 — the published ligands (T5).** CX-3543, CX-5461, QN-302, BRACO-19, telomestatin,
pyridostatin, RHPS4, TMPyP4 and berberine are scored. If the model has learned the
planar-polyaromatic chemotype the field designs to, these should sit high.
**Pre-stated: at least 6 of 9 in the top quartile of the Library B score distribution.**
Carried with the caveat that **berberine, mitoxantrone and CX-5461 are ROBIN library
members the screen calls non-hits on every quadruplex it tested them against**, so for those
three a high score is a disagreement with the screen's own label and is reported as one.

**P5 — planarity consistency.** If `pbf` drives the ranking as its committed curve says,
top-ranked candidates are flat. **Pre-stated: at least 80 % of the top 50 by primary score
have pbf < 0.758 Å.**

**P6 — the literature check of top-ranked compounds.** Most top-ranked approved drugs will
have no published G-quadruplex binding data at all. **Pre-stated: 30 % or fewer of the top
20 have any published G4 binding evidence, either direction.** The denominator is reported
whatever it turns out to be, and misses are listed beside hits — a check that reports only
the hits is a cherry-pick, not a check.

## 5. How the headline is stated

In **enrichment and compounds-to-screen-to-find-ten**, never AUROC alone (standing rule 2b).
Every ranking figure carries AUPRC with its base rate or a lift over it, AUROC beside it.

**Enrichment on an unlabelled library is a projection, not a measurement**, and is written
as one: the compounds-to-screen figure for Library B is carried over from the labelled cell
and says so in the same sentence.

## 6. What this phase does not claim

No compound here is a validated G-quadruplex binder (standing rule 3). No claim is made
about where on a quadruplex anything binds — there is no site resolution anywhere in this
project. A high score is a ranking, and a top-ranked approved drug is a candidate for
testing, not a repurposing result.

## Amendment A1 — 2026-12-24, after the library was built and before it was scored

Appended under the project's standing practice of dating a post-hoc amendment and saying what
it adds and why (established in Phase 3, section C.2.4).

**What happened.** P3 pre-stated that enrichment would be *measured* on Library A, on the
assumption that compounds excluded from the complete-case set would still carry complete
RNA-quadruplex calls. That assumption is wrong. The missingness in ROBIN is structured, not
scattered `[VERIFIED]`: MYCN has no call for any of the 5,382 excluded compounds, NRAS, MTOR
and TERRA have none for 3,462 of them, and Zika3PrimeUTR has none for the other 1,920. So
**no excluded compound has all six RNA-quadruplex calls, and the silent rule is undeterminable
for all 5,382**. P3 as written cannot be evaluated, and is reported as not evaluable rather
than quietly dropped or rescued by a threshold moved after the fact.

**What is added.** Three RNA quadruplexes — AKTIP, EWSR1 and Zika_NS5 — and ten quadruplex
targets in total are called for every one of the 5,382, and for every complete-case compound
too. That supports a **restricted task** which is determinable on both sides:

- positive: binds at least one of AKTIP, EWSR1, Zika_NS5;
- negative: binds none of the ten always-called quadruplex targets.

**The shipped model is not refitted for it.** Library A is scored by the same model fitted on
the six-target primary cell, and that score is then evaluated against the restricted label. So
this measures the tool as shipped on compounds it has never seen, which is what P3 was for.

**Threshold, stated before the check runs.** Top-decile lift over the restricted base rate
**between 1.3× and 3.5×, with a bootstrap interval excluding 1.0**. A lift whose interval
contains 1.0 is reported as no enrichment. The same restricted label is also fitted inside the
complete-case set, as the within-data reference point the held-out lift sits against, and the
held-out lift is expected to be **the lower of the two**.

**What it does not fix.** The restricted label covers three of the six RNA quadruplexes, so a
lift here is evidence about those three and is not a measurement of the six-target endpoint
the tool reports. Scaffold overlap between Library A and the fitted cell is reported beside
it, because a library outside the fitted rows can still share scaffolds with them.

## Amendment A2 — 2026-12-24, Library B's source, before scoring

**What happened.** §3 named openFDA's Drugs@FDA for the ingredient list and PubChem for the
structures. openFDA worked and returned 1,000 distinct approved active ingredients. PubChem
did not: it answers every request from this container with an immediate HTTP 503
`PUGREST.ServerBusy`, in 0.2 s and for every name tried, which is a standing refusal rather
than load — Phase 5b recorded the identical behaviour on 2026-12-21. CACTUS, the NCBI FTP
mirror and ChEBI are all refused here too, so no name-to-structure service is reachable and
the openFDA list cannot be given structures.

**What is used instead.** A published CC BY 4.0 compilation on GitHub that joins the FDA UNII
substance registry to ChEMBL and carries `ChEMBL_ID`, `ChEMBL_max_phase` and `ChEMBL_SMILES`
on every row (Osuna-Ramos JF, v1.0.0, `github.com/osram90/rsvf-fda-approved-library`).
Filtering it to `ChEMBL_max_phase == 4` and small molecules, taking **ChEMBL's own structures
and accessions**, and collapsing duplicate structures gives **1,708 approved drugs**. This is
closer to plan v7's ask than the openFDA route would have been, because the identifiers are
ChEMBL's and every row can be checked against ChEMBL by accession.

**It is a third-party compilation and is tagged `[INHERITED]`, not `[VERIFIED]`.** Its own
README reports the master file as 16,777 rows where the published file holds 5,539, so its
prose has drifted from its files — the same failure mode the 2026-12-24 number audit found six
times in this repository, and a reason to check rather than trust. Two checks run in the
builder and both are reported in `results.md`: every structure must parse in RDKit, and the
three drugs this project resolved independently in Phase 5b must return the same parent
InChIKey skeleton.

**The `[INHERITED]` tag bounds what Library B can carry.** It supports a ranked candidate list
and a refusal count. It does not support any claim that rests on the library being a complete
or unbiased enumeration of approved drugs, and no such claim is made.

## 7. Counts as they stood when this file was committed

From the deterministic feature step, outcomes not yet computed `[VERIFIED]`:

- ROBIN rows in `SMM_Target_Hits.csv`: **24,572**; complete-case on 14 targets: **19,190**;
  excluded, and therefore Library A: **5,382**.
- F-RNA-primary before the RDKit filters: **n = 438, 143 positive, base rate 0.3265**.
- Non-G4 RNA targets forming the primary cell's negative class: **21**.
- Terms in the shipped block: **224** = 207 descriptors + 17 intensive, matching
  `rerun_2026-12-23/tables/s1_ebm_term_importance.csv` row for row.

---

## Amendment A3 — 2026-12-24, POST HOC, written after the result was in view

This amendment is post hoc and is marked as such, following the standing practice confirmed
2026-12-21 of appending a dated amendment to a phase's prereg when an analysis is added after
a result exists. **No threshold below was fixed before the numbers were seen, so nothing here
is a pre-registered outcome and nothing here passes or fails a gate.** It is recorded so the
analysis is on the record with its ordering honest.

### Why it was added

§11 of `results.md` closed with the statement that settling which cell the tool reports
"needs a test neither cell supplies on its own". The external-test phase (T6, PR 18) then
produced exactly such a test: 483 compounds from the deposited ChEMBL quadruplex-activity set,
scored by both cells, with activity labels from an assay ROBIN does not use. Two facts from
that phase prompted this amendment:

1. Its enrichment table reverses the ranking its AUROC table gives. On its own primary
   stratum the 19,032-row cell has the better AUROC and yet enriches at 0.8970 in its top
   decile, below its own base rate, while the 438-row cell reaches 1.4352 at the top 2 %.
2. Its transfer does not clear a label-permutation null (p = 0.0645), so no claim resting on
   the external AUROC alone can stand.

### What was run

`scripts/t1_pbf_baseline.py`, on T6's committed `t6a_external_compounds.csv`, restricted to
its own primary stratum (`in_domain & ~label_ambiguous & dedup_keep`). It adds one column that
the T6 run did not compute, `pbf`, from the same `s1_intensive_features` featuriser the
shipped model uses, and asks three questions:

- **A3.1** Does the committed 0.758 Å crossing, fitted inside ROBIN on F-RNA-vs-silent and
  never exposed to these compounds or this assay, separate external actives from inactives?
- **A3.2** How does `pbf` alone rank the external set against each fitted cell, paired on the
  same compounds?
- **A3.3** Does either cell's top-of-list beat the single term's top-of-list?

A3.1 is the only one of the three that tests a quantity fixed in advance: the 0.758 Å value
is committed in `rerun_2026-12-23`, so although this amendment is post hoc, the threshold it
applies was not chosen here. A3.2 and A3.3 are baselines, and a baseline needs no threshold
because it is read against the model it is placed beside.

### What was not done, deliberately

Nothing was fitted on the external set. No combination of `pbf` with either cell's score was
tried, because fitting anything on a test set after seeing its labels would destroy the one
property that makes the set worth having.

### A3, correction logged 2026-12-24 after the external-test thread's check

Two errors in the first run of this amendment, both found by the external-test thread and both
corrected in place rather than left standing.

**The stratum omitted T6's leakage filter.** The first run used 483 rows where T6 uses 480,
and the difference is `in_robin_library`: CHEMBL2312756, CHEMBL101309 (avasimibe) and
CHEMBL405759 sit at Tanimoto 1.0 to the ROBIN library, so they are training compounds for
anything fitted on ROBIN. All three are inactive, so their inclusion moved the base rate from
0.6271 to 0.6232 and scored two fitted cells on their own training data. `t1_pbf_baseline.py`
now asserts the 480-row stratum. Every conclusion survives the correction, and the planarity
figures reproduce the external thread's independent implementation to four decimal places.

**The block comparison was confounded and the write-up drew a conclusion anyway.** §12.4 noted
that block and learner vary together in T6's controls table and then priced interpretability at
0.0960 AUROC from exactly that comparison. Crossing both blocks with both learners reverses
which block wins depending on the learner, so the claim is withdrawn. §12.4 now records the
withdrawal rather than deleting the paragraph.
