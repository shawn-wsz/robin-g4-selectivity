# Phase 4x results — audits A1, A3, A5 (and A2, appended 2026-12-21)

Run 2026-12-16 by `scripts/phase4x_construct_audit.py` on the public ROBIN release
(`github.com/ky66/ROBIN`, commit as cloned into `data/ROBIN`). Audits A2 and A4 are not started.

Every number below is `[VERIFIED]` — computed here by the committed script and reproducible by
re-running it — unless tagged otherwise. No threshold was pre-registered for these three audits;
they are descriptive (see `prereg.md` preamble).

---

## 1. A1 — can each construct fold the structure it is named for?

A canonical intramolecular quadruplex needs four G-tracts of at least three guanines with
loops of 1–7 nucleotides between them. G4Hunter scores G-richness and G-skewness and its
authors' working threshold is 1.2 `[INHERITED]` (Bedrat, Lacroix & Mergny, *Nucleic Acids
Research* 2016, 44:1746, doi:10.1093/nar/gkw006).

**Eight of fifteen clear the geometric minimum:** AKTIP, BCL2, CKIT, KRAS, MTOR, MYC_Pu22, NRAS,
VEGF.

**Seven do not clear that minimum, each for a different reason.** The last column is the
script's `intramolecular_4x_G2` field — whether the same sequence has four G-tracts of **two or
more** guanines with 1–7 nt loops, which is the geometry of a **two-tetrad** quadruplex:

| Target | Backbone | G4Hunter | G≥3 tracts | Why it fails the three-tetrad minimum | Four G≥2 tracts? |
|---|---|---|---|---|---|
| MYB | DNA | 1.119 | 0 | a GGA repeat — no tract reaches three guanines | **yes** |
| RB1 | DNA | 1.889 | 2 (6, 3) | only two tracts; intramolecular folding impossible, a dimer is not | no |
| MYCN | DNA | 2.029 | 4 (5,3,5,5) | four tracts, but a 12-nt insert between tracts 2 and 3 — folds only with a long loop | no |
| TERRA | RNA | 1.800 | 2 (3, 3) | a 10-mer with two tracts: whatever forms on the array is at least **bimolecular** | no |
| EWSR1 | RNA | 2.737 | 3 (4,4,5) | three tracts; needs a dimer or a two-tetrad fold using a GG | no |
| Zika_NS5 | RNA | 1.161 | 3 (3,3,3) | three tracts and below the G4Hunter threshold | **yes** |
| Zika3PrimeUTR | RNA | 1.200 | 1 (4) | one tract; at the threshold exactly | **yes** |

**Four of the six RNA primary targets are in that list.** Of the primary set only NRAS and AKTIP
clear the three-tetrad minimum. The project's primary structural claims therefore rest, as the
data stands, on two RNA constructs — **under the three-tetrad criterion**.

### What the criterion does and does not exclude — read this before quoting the "seven"

A1 is a **canonical three-tetrad filter**, not a folding test, and the two must not be run
together in a sentence.

- **Three of the seven — MYB, Zika_NS5 and Zika3PrimeUTR — do have four G≥2 tracts with
  admissible loops**, so each could fold a two-tetrad intramolecular quadruplex. Two-tetrad
  quadruplexes are a real and reported class, so for those three the honest statement is *"cannot
  fold a canonical three-tetrad intramolecular quadruplex as written"*, never *"cannot fold the
  structure it is named for"*. Only **RB1, MYCN, TERRA and EWSR1** fail the geometry at both
  thresholds, and even they can dimerise.
- Relaxing the criterion to G≥2 is not free: four of the 21 non-quadruplex targets — BCL_XL,
  BCL_XL_SS, Glutamine_RS and HBV — also have four G≥2 tracts (§4). The three-tetrad criterion
  is what keeps the fold task's negative class clean, which is the reason it is the one reported.
  G4Hunter separates the classes at either threshold: the highest non-quadruplex score is 0.444
  against a 1.2 working threshold.
- A construct that passes can still be unfolded in the screen's buffer, and a construct that
  fails can still fold a two-tetrad species, a dimer or a higher-order one. **A1 therefore
  decides nothing on its own.** The per-construct experimental evidence in A2 is what assigns a
  grade and what gates Phases 3, 4, 4b and 4c, and an A1 failure is not an E0 grade.

## 2. Structure provenance found so far — all `[INHERITED]`, to be completed in A2

| Target | Evidence found this session | Grade pending A2 |
|---|---|---|
| NRAS | PDB **7SXP**, X-ray 2.90 Å, 22-nt NRAS mRNA quadruplex with a G8U substitution, three K⁺ modelled; from Balaratnam *et al.*, *Cell Chemical Biology* 2023, 30:643 (doi:10.1016/j.chembiol.2023.05.004) — the same laboratory that produced ROBIN | E2 likely |
| TERRA | PDB **3IBK** (crystal, telomeric RNA quadruplex) and **2M18** (NMR, two stacked quadruplex blocks in K⁺) `[INFERRED]` from entry titles; deposited constructs not yet compared with ROBIN's 10-mer | E2 likely, bimolecular |
| EWSR1 | Parallel quadruplex formation by the EWSR1 exon-8 G-rich RNAs shown by gel shift and spectroscopy in Vo *et al.*, *Nucleic Acids Research* 2022, 50:6474 (doi:10.1093/nar/gkac409); no deposited structure found | E1 |
| AKTIP, Zika_NS5, Zika3PrimeUTR | nothing found by this session's searches | E0 pending |
| DNA set | promoter quadruplexes are the best-solved class; entries for the MYC family surfaced in search (1XAV, 2L7V) `[INFERRED]`, not yet checked against ROBIN's constructs | to be graded |

The expected inversion in `prereg.md` §3 is already visible: the better-solved class is the
declared **secondary** set.

**Note on NRAS that must travel with any NRAS claim.** The paper behind 7SXP reports, from RACE
and RT-PCR, that the predominant NRAS transcript in the cell lines tested **does not contain the
quadruplex-forming region** `[INHERITED]`. The construct folds, it has a crystal structure, and
submicromolar binders were found against it; whether the target exists in a cell is a separate
question and the paper's own answer is largely no. This belongs in the discussion, not in a
footnote, because it is the question a judge asks about any 5′-UTR quadruplex.

## 3. A3 — is "binds a quadruplex" partly "binds a G-rich oligo"?

Per-target hit rate against sequence composition, Spearman, all 36 targets:

| Variable | rho | p |
|---|---|---|
| length | +0.072 | 0.67 |
| %G | −0.030 | 0.86 |
| %GC | −0.154 | 0.37 |
| G4Hunter | +0.149 | 0.38 |
| G≥3 tracts | +0.063 | 0.71 |
| declared quadruplex (0/1) | +0.035 | 0.84 |

Within the 15 quadruplexes alone, nothing reaches |rho| = 0.25 and nothing approaches
significance, including against the number of compounds screened.

Median hit rate is **0.497 %** for the 15 quadruplexes and **0.450 %** for the 21 non-quadruplex
targets. **Read as:** quadruplexes are not more hit-prone than hairpins, pseudoknots and
junctions in this screen, and per-target hit rate carries no detectable composition signal. The
objection that the fold label is a G-richness label in disguise is closed at the target level.
It says nothing about the compound level, where Phase 2's fold signal lives.

## 4. A5 — are the labels non-overlapping?

Two senses, both checked.

- **Between quadruplex constructs.** Maximum pairwise 6-mer Jaccard is **0.286** (EWSR1 / MTOR),
  median **0.029**. No two quadruplex targets are near-duplicates, unlike ROBIN's four
  near-duplicate hairpin pairs. A compound that hits two targets is not hitting the same
  sequence twice.
- **Between the quadruplex and non-quadruplex classes.** No non-quadruplex target exceeds
  G4Hunter **0.444** (highest: HIV_SL3), and none has four G≥3 tracts. **The fold task's
  negative class is not contaminated by a canonical three-tetrad quadruplex.** This was the live
  risk in the re-specified Task F of Amendment 1, and it is clear at that threshold. At the
  two-tetrad threshold it is *not* clean — BCL_XL, BCL_XL_SS, Glutamine_RS and HBV each have
  four G≥2 tracts, all at G4Hunter ≤ 0.44 — so a two-tetrad reading of the label would need
  those four re-examined before the negative class could be called clean.

What A5 does *not* resolve: hit sets overlap because compounds are promiscuous, which Phase 1
measured (O/E 32.6 against marginal independence, 0.93 against a both-margins-preserving null).
Sequence distinctness does not make the labels independent.

---

## 5. What these three audits change

1. **Phases 3, 4, 4b and 4c cannot be run on the RNA primary set as a six-target panel.** At most
   two of the six have the structural standing the mechanism arm requires.
2. **MYB should not be described as a G-quadruplex target** in any figure or table without the
   qualifier that its construct is a GGA repeat.
3. **TERRA results are results about a bimolecular species**, which is not the same object as the
   intramolecular folds in the rest of the panel.
4. The fold axis (quadruplex versus everything else) survives every check in this phase; the
   within-fold axis is the one with the structural problem. That is the opposite of the
   project's original expectation and it is reported as such.
5. **Amendment 2 (2026-12-16) is partly a response to point 1.** With the gene as the unit of
   scope rather than the ROBIN construct, the case study can draw on the best-solved
   quadruplexes — the promoter DNA set, KRAS and MYC_Pu22 among them — instead of being confined
   to a primary set where the structures are not. Three external KRAS 5′ UTR quadruplexes join
   the A2 table at the same evidence bar, currently E1. This widens the pool of usable targets;
   it does not change a single number in this file, and it lowers no grade threshold.

## 6. Contradictions with section 2 of the project's claim

The claim is that discrimination between quadruplexes is governed by contacts outside the
conserved core. Phase 2 found almost no discrimination to attribute (pairwise AUROC median
0.522, AUPRC 1.08× base rate). Phase 4x now shows the structural evidence needed to test the
attribution exists for at most two of the six primary targets. Neither result refutes the
mechanism; together they say **this dataset cannot test it at panel scale**, and a plan that
proceeds as though it can will produce an attribution of noise.

---

# Phase 4x results — audit A2 (run 2026-12-21)

Audit A2 was the gate on Phase 3 and had never been run. Pre-registration:
[`prereg.md`](prereg.md) §2 and §3, plus
[`prereg_a2_a4_addendum.md`](prereg_a2_a4_addendum.md), which was committed before the first
query was issued. Script: [`scripts/phase4x_a2_structure_audit.py`](scripts/phase4x_a2_structure_audit.py).
Tables: `tables/phase4x_a2_grades.csv` (the graded rows, one source per graded row),
`tables/phase4x_a2_structural_half.csv`, `tables/phase4x_a2_sequence_matches.csv`,
`tables/phase4x_a2_entry_census.csv`.

## A2.0 Method, and how it differs from the plan

`g4.x3dna.org` — which section 9 and the frame plan both name as the starting point — **does not
resolve from this container**, so the curated quadruplex index could not be read. Declared
substitute, in the addendum before use: RCSB PDB full-text search per target plus a
nucleic-acid-only sweep, then **sequence comparison computed locally** rather than title
matching, cations read from coordinate files, solution data from the literature with a DOI per
row. `[VERIFIED]` 2,616 PDB entries were fetched and parsed, 886 of them nucleic-acid-only.

**Every A2 row is a lower bound on the evidence that exists.** A structure that neither names its
gene nor shares enough sequence to align would be missed.

One empirical check on that bound: the candidate set was expanded once, from 1,647 entries to
2,616 (+59 %), after method-partitioned searches that retrieved **the complete solution-NMR
population** for the queries "quadruplex" (385 of 385) and "G-quadruplex" (357 of 357).
`[VERIFIED]` **No grade changed.** Only the best-matching entry within a grade moved, and in the
right direction — CKIT's representative went from an NMR entry with no ion to a native crystal
structure with K⁺. The marginal return of a 59 % larger search was zero graded rows, which is the
argument for the coverage being adequate; it is not a proof of completeness.

## A2.1 What decides a grade, computed rather than eyeballed

`prereg.md` §2 turns on the difference between a substitution and a flanking nucleotide, so both
are computed. Four classes, fixed in the script before the grades were read:

| Class | Test | What it supports |
|---|---|---|
| `exact` | identical sequence, same backbone | E3 ceiling |
| `close_variant` | ≤ 2 substitutions **and** ≤ 3 nt length difference, total edit ≤ 3 | E2 on structure alone |
| `same_family` | one construct contains the other | E2 only with solution data on the exact construct (§2's second clause) |
| `partial_overlap` | a long exact shared stretch, neither containing the other | same |

Three decisions inside that, each of which changed the answer:

1. **A length floor on the weak classes.** Free terminal gaps let a short G-rich construct align
   inside any long G-rich RNA at low substitution cost. Before the floor, a 6-nt strand of the
   RNA tetraplex **1J8G** was the nearest structure to four different RNA targets at once, and a
   5-nt strand of **7V6V** was "contained in" ROBIN's 35-nt KRAS construct. The weak classes now
   require ≥ 12 shared nt that themselves hold most of a core (≥ 2 G-tracts of ≥ 3, or ≥ 4 of
   ≥ 2). The strong classes are judged by substitutions and length, as §2 states, and are not
   subject to the floor.
2. **The other backbone carries no structural grade.** A deposited DNA quadruplex matching an RNA
   construct is recorded but does not grade it: the 2′-OH is the one chemical difference this
   project turns on, and Phase 4b's ablation is pre-registered as its test.
3. **The grade is a property of the construct, not the gene — and the row says which.**
   §2 fixes that, so a 2-substitution variant from another gene does carry E2. Two rows are
   flagged where the supporting structure is **not** the gene's own.

## A2.2 The grades `[VERIFIED]`

18 rows: ROBIN's 15 constructs and the three external KRAS 5′ UTR quadruplexes, graded on the
same terms, plus the wild-type/mutant 41-mer pair, which brings the row count to 20.

| Target | Backbone | Grade | What carries it | Same gene? |
|---|---|---|---|---|
| **CKIT** | DNA | **E3** | exact construct deposited 4× (2O3M NMR; 4WO2, 4WO3 native X-ray with K⁺; 3QXR brominated) | yes |
| TERRA | RNA | E2 | exact 10-mer (2M18, NMR) but **no cation modelled on that entry** | yes |
| NRAS | RNA | E2 | 7SXP, 1 substitution + 1 nt, X-ray 2.90 Å, K⁺ modelled | yes |
| VEGF | DNA | E2 | 2M27, 2 substitutions, same length, NMR | yes |
| KRAS | DNA | E2 | 6T2G (KRAS32R G25T), 24 of 35 nt shared, NMR, K⁺ | yes |
| BCL2 | DNA | E2 | 6ZX6/6ZX7, the deposited 25-mer sits inside ROBIN's 30-mer | yes |
| MYC_Pu22 | DNA | E2 | 6YY4, 2KPR, 2LXV — **none of them MYC** | **no** |
| MYB | DNA | E2 | 1MYQ, a (GGA)₄ repeat quadruplex — **not a MYB construct** | **no** |
| MYCN | DNA | E1 | CD and ligand binding on a hairpin-containing MYCN quadruplex | yes |
| Zika_NS5 | RNA | E1 | biophysical evidence that the ZIKV NS5 G-rich sequences fold | yes |
| Zika3PrimeUTR | RNA | E1 | conserved 3′-TR quadruplex, 25-mer, BG4 binding | yes |
| EWSR1 | RNA | E1 | gel shift and spectroscopy `[INHERITED]` | yes |
| KRAS 5′UTR ×3 + 41-mer pair | RNA | E1 | CD, CD melting, imino counting, BG4 RIP/ChIP `[INHERITED]` | yes |
| MTOR | DNA | **E0** | nothing found — no structure, no folding data | — |
| RB1 | DNA | **E0** | no structure; an aptamer-selection paper asserts a G4-forming promoter but reports no folding data on this sequence | — |
| AKTIP | RNA | **E0** | no same-backbone structure, no folding data | — |

**Count at E2 or better: 8 of 20 rows.** The addendum predicted **6 to 7**. The count came in
**one above the top of the stated range**, and the extra target is MYB — the one the addendum
named as genuinely uncertain, because its GGA repeat has a structural literature of its own. The
prediction is recorded as slightly low, not as met.

Where the addendum was wrong in the other direction: it expected MYCN, Zika_NS5 and
Zika3PrimeUTR at E0, and all three reached **E1** on published solution evidence. It called MTOR
uncertain; MTOR is **E0**.

## A2.3 The inversion predicted in §3 held, exactly

`prereg.md` §3 expected **2 of the 6 RNA primary targets** at E2 — NRAS and TERRA — with the DNA
secondary set better covered. `[VERIFIED]` That is the result, to the target:

- **RNA primary set at E2 or better: 2 of 6** — NRAS and TERRA, and no others.
- **DNA secondary set at E2 or better: 6 of 9** — CKIT, VEGF, KRAS, BCL2, MYC_Pu22, MYB.
- **External KRAS rG4s above E1: 0**, as §2 fixed. No deposited structure of any KRAS RNA
  quadruplex was found by sequence or by gene-name query.

So Amendment 1's primary stratum is where the structures are not, and the structures are in the
stratum Amendment 1 demoted. This is a finding about the field's data: RNA quadruplexes are
under-solved relative to DNA promoter quadruplexes. Amendment 2 is what makes it reportable
rather than awkward — the gene is the unit, and the solved set is KRAS, MYC and CKIT.

## A2.4 Four findings that were not asked for and change how targets must be described

1. **ROBIN's `MYC_Pu22` is not the deposited Pu22 sequence.** `[VERIFIED]` ROBIN's construct is
   `AGGGTGGGGAGGGTGGGG` (18 nt). Every deposited MYC promoter quadruplex — 1XAV, 2L7V, 5W77,
   6AU4, 7KBW, 2A5P/2A5R, 2MGN — derives from `TGAGGGTGGGTAGGGTGGGTAA`, the myc-2345 window
   carrying G→T substitutions that force a single conformer. **The nearest MYC entry shares only
   10 of ROBIN's 18 nucleotides.** ROBIN's is a different window of the same promoter, and on its
   face a less mutated one. The name in the hit matrix should not be read as "the Pu22 structure
   applies to this well", and MYC_Pu22's E2 is carried by three non-MYC quadruplexes.
2. **MYB reaches E2 while failing A1.** The (GGA)₄ quadruplex 1MYQ, with one G:G:G:G tetrad and a
   G(:A):G(:A):G heptad, sits inside ROBIN's 42-mer. A1 found MYB has no G-tract reaching three.
   Both are right, and together they are the clearest case for A1 being a canonical filter and
   not a folding test — which `prereg.md` §0 states and this row now demonstrates.
3. **The MYCN literature corroborates A1 independently.** A1 found MYCN's four tracts need a
   **12-nt loop**. Yang *et al.* (Nucleic Acids Res 49:7856, 2021 — ROBIN's own laboratory) report
   a **noncanonical, hairpin-containing** MYCN quadruplex and a ligand that binds **at the base of
   the hairpin rather than on a tetrad face**. A1's geometric objection and the published
   structural description agree, and the binding site reported is **not** the core. That is
   evidence against, not for, a core-contact account of this target.
4. **ROBIN's AKTIP RNA construct is one substitution from a solved DNA quadruplex.**
   `[VERIFIED]` `GGGGUGGGGCGGGGCGGGG` against the RET promoter quadruplex `GGGGCGGGGCGGGGCGGGGT`
   (6JWD). One substitution and a sugar. It grades E0 because the match is the other backbone,
   and it is the sharpest available illustration of why that rule exists.

## A2.5 What A2 changes for the gate

**8 targets at E2 or better clears `prereg.md` §3's threshold of six**, so Phase 4 is **not**
forced to be written as a case study. Three qualifications travel with that, and none is
optional:

- Only **2 of the 8** are in the RNA primary set, so a panel study is predominantly a study of
  **DNA promoter quadruplexes**, and the fold-axis backbone confound (all 21 non-quadruplex ROBIN
  targets are RNA) is named wherever their fold numbers appear.
- **2 of the 8** (MYC_Pu22, MYB) are graded on structures that are not their gene's.
- **1 of the 8** (CKIT) is at E3. The project has exactly one target whose exact construct is
  deposited with the cation modelled.

For Phase 3 the operative output is the dockable list. **E1 targets with no structure cannot be
docked** — solution biophysics is not a receptor — so MYCN, EWSR1, both Zika targets and all
external KRAS rG4s are E1 and **absent from Phase 3**, and MTOR, RB1 and AKTIP are E0 and
excluded by rule. Eight targets enter Phase 3.

## A2.6 Still open

**A4 (orthogonal evidence for ROBIN's own hits) was not run.** It is not a gate on Phase 3 and
remains marked not started rather than quietly dropped; `prereg.md` §3 E4's expectation of a
near-empty table stands untested.
