# Phase 5b addendum — what runs on 2026-12-21, and what is expected

Written and committed **before any number in this phase was computed**. It amends nothing in
[`prereg.md`](prereg.md); it says which of that document's three tests can run today, how, and
what each is expected to show. The original stands as written.

---

## 1. Why an addendum is needed

`prereg.md` §3 specifies tests 1 and 2 as *"score them against the KRAS 5′UTR rG4 model with the
Phase 4b contact terms"*. Two things have happened since it was written:

- **Phase 4b does not exist yet.** No contact-term model has been built, so no compound can be
  scored against an external target today.
- **Phase 3's docking gate failed** (`../phase3_structures_docking/results.md`). The branch now
  in force is that Phase 4b may use contact **geometry** as a hypothesis generator and may
  **not** use docked-pose scores at all. So the scoring function that tests 1 and 2 will
  eventually use is not the one `prereg.md` had in mind when it was written, and it does not
  exist in either form.

Waiting for Phase 4b would leave Phase 5b with nothing run. Instead this addendum splits each
test into the part that needs a target-aware model and the part that does not, runs the second
part now, and **freezes the predictions that the first part will be checked against**. That
order is the point: a prediction registered before the model exists cannot be fitted to it.

**Nothing here is the external validation itself.** What runs today is the ROBIN-side half of
test 1, an audit of test 2's control, and test 3 in full. Said plainly so that no later reader
mistakes this for the transfer result.

---

## 2. Experiment 5b-1 — cross-backbone transfer at the label level

**What cannot run.** Scoring ROBIN's KRAS-promoter binders against the KRAS 5′UTR rG4. No
labels exist for that target and no model can produce a score for it today.

**What runs.** The same-gene question that ROBIN's own labels can answer: of the compounds that
hit the **KRAS promoter DNA quadruplex**, how many hit an **RNA** quadruplex, against a null
that preserves both margins? This is the KRAS-specific version of Phase 1's dual-backbone
finding (O/E 0.80, p = 0.002 `[VERIFIED]`), which has never been computed for KRAS alone.

**Method.** Raw ROBIN only. Complete-case compound set with MYCN excluded, as in Phase 1
(19,190 compounds), so the numbers are comparable with Phase 1's. For each of the 6 RNA G4
targets and, as a within-backbone reference arm, each of the other 7 DNA G4 targets (8 DNA
targets remain once MYCN is excluded, of which KRAS is one): observed
overlap with the KRAS hit set, expected overlap under a **curveball** null that preserves every
compound's hit count and every target's hit count, 2,000 shuffles, fixed seed, O/E and a
two-sided empirical p-value. Benjamini–Hochberg q across the 13 comparisons. One pooled row for
KRAS → **any** RNA G4 and one for KRAS → **any** other DNA G4. Counts printed beside every
ratio. No external target appears on any axis of this experiment.

**E1a, expected.** Depletion: O/E < 1 for KRAS → RNA quadruplexes, in the direction of Phase 1's
0.80, and O/E nearer 1 or above it for KRAS → other DNA quadruplexes. Phase 1's result is
aggregate, so the KRAS-specific effect may be noisier and may not reach significance; the
direction is the prediction, not the p-value.

**If it goes the other way** — O/E ≥ 1 for the RNA arm at q < 0.05 — then Phase 1's backbone
depletion does not hold for this gene, the external transfer prediction in `prereg.md` §4 E1 is
**withdrawn** rather than reinterpreted, and that withdrawal is the headline of this phase.

**What this does and does not license.** A depletion here is a statement about ROBIN's KRAS
promoter construct and ROBIN's RNA quadruplexes. It is *consistent with* a failure of transfer
to the external 5′UTR quadruplexes; it does not demonstrate one, because the external target is
not in it. The word used in results.md is "consistent with".

---

## 3. Experiment 5b-2 — audit the mutant control before anything is scored against it

**What cannot run.** Scoring the wild-type and G4-disrupted 41-mers. Same reason as above.

**What runs.** Whether the published pair is a **composition-matched** control, which decides
what a future separation between them could mean. `prereg.md` §4 E2 reads: *"expected to
separate if the contact terms carry structure and not composition"*. That inference holds only
if the two sequences are matched on composition. Nobody has checked.

**Method.** For the two 41-mers in `prereg.md` §1 and, in the same table at the same bar, all 15
ROBIN G4 constructs from the raw sequence table: length, G count, C count, G+C fraction, the
G-run length histogram, the count of G-tracts of ≥3 and of ≥2 guanines with 1–7 nt loops (Phase
4x audit A1's criterion, same rule re-implemented here and checked against A1's published
column for ROBIN's 15), G4Hunter mean score over the whole sequence and its maximum over 25-nt
windows (Bedrat *et al.* 2016, doi:10.1093/nar/gkw006). Sequences are taken verbatim from
`prereg.md` §1 and from ROBIN's `SMM_Sequence_Table_hit_rates.csv`; none is typed from memory.

**E2a, expected.** **Not matched.** By inspection of the two sequences in `prereg.md` §1 the
disrupting substitutions are G→C, so the mutant is G-depleted while its G+C fraction is roughly
preserved. This addendum states the expectation from reading the sequences, before counting
them; the audit quantifies the size of the gap.

**What follows if E2a holds.** `prereg.md` §4 E2 is amended for the future run: the pair can
**falsify** but not confirm. Failure to separate stays informative — a model that cannot tell a
G-rich sequence from a G-poor one is reading neither structure nor composition. Separation
becomes uninformative, because G-richness alone would produce it, and the test is rescued only
by adding a **composition-matched** third sequence (a G-preserving scramble that cannot fold),
which is noted here as the fix and is not run today.

**If the pair is matched** (G count within 10%), E2 stands exactly as written in `prereg.md`.

**Known gap, stated not hidden.** `prereg.md` records sequences for the 41-mer pair only. The
individual motif sequences utr-1, utr-z and utr-c are **not** in the pre-registration. Any
motif-level work needs them added from Cortolezzis *et al.* 2025 first; they are not
reconstructed or guessed here, and no motif-level number appears in this run.

---

## 4. Experiment 5b-3 — published-ligand agreement, qualitative, runs in full

**Method.** The ligand list is frozen **here, before any similarity is computed**: pyridostatin,
TMPyP4, BRACO-19, PhenDC3, RHPS4, telomestatin, CX-5461, mitoxantrone, berberine, and two named
in `prereg.md` §3.3 that may not resolve to a public structure — **MBD** (tribenzophenazine
analog, Wang/Lin/Hu, *JBC* 2025, doi:10.1016/j.jbc.2025.108164) and a representative
**anthrathiophenedione**. Nothing is added to this list after a number is seen. A ligand whose
structure does not resolve from a public database is reported as **unresolved**; no SMILES is
written from memory.

Structures are resolved by database lookup only (ChEMBL preferred, PubChem otherwise) and the
accession is printed in the output table beside every row. For each: maximum ECFP4 Tanimoto
(radius 2, 2048 bits, RDKit) to the 19,190-compound ROBIN library, the nearest library compound,
exact-structure membership by InChIKey, and — only for a ligand actually in the library — its
ROBIN hit calls, which are ROBIN labels and so may be quoted. The applicability floor is the
project's standing 0.4.

**E3a, expected.** Uninformative: every published G4 ligand falls below 0.4 and is out of
domain, so the project's model has nothing to say about any of them and that is a coverage
limit, not a result about the chemistry. As a check that the pipeline reproduces the project's
own numbers, BRACO-19, pyridostatin and TMPyP4 must come back at **0.358, 0.328 and 0.238**
`[INHERITED from Phase 1]`; a disagreement beyond rounding is a pipeline bug and blocks the rest
of the experiment. Mitoxantrone must come back at Tanimoto 1.000 with zero G4 hits.

**If any published G4 ligand clears 0.4**, that is a positive coverage finding, it goes in the
primary table of this phase, and its ROBIN hit calls are reported.

---

## 5. Deferred, with the reason recorded

| Deferred | Why | Unblocked by |
|---|---|---|
| Scoring KRAS-promoter binders against the KRAS 5′UTR rG4 | no target-aware model exists | Phase 4b contact terms |
| Scoring the wild-type / G4-disrupted 41-mer pair | same | Phase 4b contact terms |
| Anything at the level of utr-1 / utr-z / utr-c | sequences not in the pre-registration | adding them from the source paper |
| A composition-matched third 41-mer | does not exist in the literature; would have to be designed | a decision to design one |

Phase 5b is **not complete** when this run finishes. It is pre-registered, its control is
audited, its ligand coverage is measured, and its transfer prediction is frozen.
