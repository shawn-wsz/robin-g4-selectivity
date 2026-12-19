# Phase 4x results — audits A1, A3, A5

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
