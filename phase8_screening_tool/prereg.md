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

## 7. Counts as they stood when this file was committed

From the deterministic feature step, outcomes not yet computed `[VERIFIED]`:

- ROBIN rows in `SMM_Target_Hits.csv`: **24,572**; complete-case on 14 targets: **19,190**;
  excluded, and therefore Library A: **5,382**.
- F-RNA-primary before the RDKit filters: **n = 438, 143 positive, base rate 0.3265**.
- Non-G4 RNA targets forming the primary cell's negative class: **21**.
- Terms in the shipped block: **224** = 207 descriptors + 17 intensive, matching
  `rerun_2026-12-23/tables/s1_ebm_term_importance.csv` row for row.
