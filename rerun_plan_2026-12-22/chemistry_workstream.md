# The per-compound chemistry arm

Written 2026-12-22 at shawnwang's request, that the hits be examined individually and the findings
compiled and generalised, with attention to aromaticity, planarity and flexible backbones. It is a
named workstream of the Phase 2 re-run and not a remark. Read
[`diagnosis_and_plan.md`](diagnosis_and_plan.md) §2 and §6 first.

---

## 1. What this arm is, stated before the design

**It is a characterisation of the hit class, not a mechanism study.** The small-molecule microarray
reports that a compound bound an immobilised oligonucleotide and not where on it, so no examination
of an individual hit's structure, however suggestive, can say that the compound engaged the tetrad
rather than a flank. Saying that first is what keeps the arm from drifting into a mechanism claim
once interesting compounds are in view.

Within that bound, the arm can establish three things, and each is worth having.

What chemistry the hits share, and how far it differs from the published G-quadruplex ligand class.
That is a claim about this library and these labels, and Phase 5b has already made the sharpest
version of it: three published G4 ligands in the library are called non-hits on every quadruplex
they were screened against [VERIFIED, Phase 5b].

Where the published anchors sit relative to the hits in chemical space, which is an
applicability-domain claim and bears directly on whether anything this project predicts can be
tested with a known compound.

Whether any individual hit has independent evidence of quadruplex binding, from BindingDB and
ChEMBL. Phase 4x audit A4 expects almost nothing here, and an empty table is reported as a bound on
external validation rather than as a failed search.

It cannot establish that a non-hit does not bind, because the assay reports one threshold, and it
cannot turn a pattern across hits into a mechanism, because Phase 1 already measured what happens
when an apparent pattern across targets is tested against a null that preserves compound-level
promiscuity: observed-over-expected overlap collapsed from 32.6 to 0.93 [VERIFIED, Phase 1].

---

## 2. Strata declared by rule, before any label is read

Inspection first and generalisation afterwards is how post-hoc stories get written, so the strata
are fixed here, computed on all 24,572 compounds with RDKit before the hit columns are joined, and
committed before the first hit rate exists.

| stratum | rule | what it is meant to be |
|---|---|---|
| **S1** | ≥ 4 fused aromatic rings in the largest system, plane-of-best-fit deviation below a cutoff fixed at the median of the library's aromatic compounds, and ≥ 1 basic nitrogen | the canonical G-quadruplex pharmacophore: extended flat polyaromatic with a cationic side chain |
| **S2** | the same ring and planarity rule, no basic nitrogen | flat polyaromatic, neutral |
| **S3** | ≤ 2 aromatic rings and rotatable bonds per heavy atom above the library median | small and flexible, the direction the within-target measurements already point |
| **S4** | everything else | the remainder, reported so the strata sum to the library |

Every cutoff is a library quantile rather than a literature value, so that no cutoff can be moved
to make a stratum separate. The exact quantiles are written into the script before it is first run
and the script is committed in the same commit as this file.

Reported per stratum per target: hit rate, with the curveball null that holds both margins fixed,
because the hit-rate difference between strata is exactly the quantity Phase 1 showed to be
confounded by compound-level promiscuity. Rates over screened targets, never counts across rows.

---

## 3. The anchors, reported before any aggregate

Four compounds whose placement is reported before any stratum result, so that the arm's own
calibration is visible first.

| anchor | status in the library | what it tests |
|---|---|---|
| **berberine** (NCGC00016526-11) | in the library, 0 hits on 11 of 15 quadruplex targets [VERIFIED, Phase 5b] | the hardest case available: it is 7X8M's own deposited ligand and Phase 3 redocked it to 0.6 Å on five of six runs [VERIFIED] |
| **mitoxantrone** (NCGC00015693-08) | in the library at Tanimoto 1.000 to itself, absent from the complete-case set, 0 hits [VERIFIED, Phase 5b] | a validated 55 nM binder of HIV-1 TAR in a published ensemble screen ([Stelzer 2011](https://doi.org/10.1038/nchembio.596)) [INHERITED], so a real nucleic-acid binder this screen declines |
| **CX-5461** (NCGC00346627-01) | in the library, 0 hits [VERIFIED, Phase 5b] | a clinical-stage G4 ligand |
| **BRACO-19** | not in the library; nearest neighbour at Tanimoto 0.413 [VERIFIED, Phase 5b] | the applicability-domain boundary, since 0.413 clears the project's 0.4 gate |

If all four anchors fall in S1 while the hits concentrate in S3, that is the arm's headline and it
needs no model: the compounds this screen calls quadruplex binders occupy a different region of
chemical space from the compounds the quadruplex literature calls ligands.

---

## 4. Thresholds and failure branches

- **TC.1.** At least one stratum's hit rate differs from the library rate by more than the curveball
  null's spread, on at least two targets independently. Two targets rather than one, because a
  single-target effect on this screen is within the range Phase 1 found for promiscuity.
- **TC.2.** The direction is recorded in advance. The prediction entered before the run is that
  **S3 is enriched and S1 is not**, from the within-target measurements the Phase 4 thread made on
  2026-12-22: largest fused aromatic system at AUROC 0.527, 0.457 and 0.501, TERRA's hits less
  aromatic at 6.88 against 7.21 atoms, and rotatable bonds the one consistent mover at 0.515, 0.557
  and 0.538 with hits more flexible on all three cells [INHERITED from that thread]. A result
  matching this prediction is a finding; a result contradicting it is also a finding and gets the
  same write-up.
- **TC.3, the two readings of a null, written before the run.** If no stratum separates, there are
  two readings and this project cannot tell them apart: the hits genuinely share no chemistry that
  these strata capture, or the assay's single threshold pools compounds of different chemistry
  under one label. Phase 5b's three non-hit published ligands make the second reading live rather
  than hypothetical. The results file states both and does not choose.
- **TC.4.** No per-compound mechanism sentence is written, in this file's results or anywhere
  downstream, however clean a compound's structure looks. The reason is in §1 and it does not
  depend on what the data shows.

---

## 5. What is deliberately not done

No compound is selected for inspection because it is interesting. The strata are evaluated whole,
and individual compounds are shown only as the anchors above and as the median member of each
stratum, chosen by a rule rather than by eye.

No new descriptor is added after the first hit rate is seen. If a descriptor is wanted afterwards,
it goes into the next phase's README as a question, under the repository's scope-lock rule.

The arm does not attempt a matched-molecular-pair analysis. ROBIN's own paper already builds
interpretable models of RNA-binding chemical space and already defines a selective and
non-selective split by Gini coefficient
([Yazdani 2023](https://doi.org/10.1002/anie.202211358)) (not read in full), and the headline
decision of 2026-12-16 keeps the promiscuity chemistry as a report paragraph rather than a panel.
This arm stays inside that decision: it characterises the hit class on the fold axis, which is new,
and it does not reopen the selectivity-of-chemical-space question, which is not.
