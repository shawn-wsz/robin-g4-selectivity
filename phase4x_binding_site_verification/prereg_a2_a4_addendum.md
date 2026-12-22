# Phase 4x — addendum to the pre-registration, written before A2 and A4 were run

Written 2026-12-21, before any search was issued. It records two things the original `prereg.md`
could not: the **method deviation** forced by this container's network, and the **per-target
expectation** that section 9 of the session context asks for by name. Nothing here moves a
threshold set in `prereg.md` §2 or §3.

---

## 1. Method deviation — `g4.x3dna.org` is not reachable

Section 9 and the frame plan both say "start from `g4.x3dna.org`, not a manual PDB search".
**That host does not resolve from this container** (DNS failure, not a proxy refusal), so the
curated quadruplex-structure index cannot be read here. The substitute, declared before use:

1. **RCSB PDB full-text search**, one query set per target (gene name, construct alias, and
   "G-quadruplex"), through the `sci-biochem-protein-structure` plugin's declared calls.
2. **A broad sweep** of the full-text query `G-quadruplex`, reduced to entries whose
   `polymer_composition` is nucleic-acid-only, so a structure whose title never names the gene is
   still seen.
3. **Local sequence comparison, not title matching.** Every candidate entity's deposited
   sequence is pulled (`include_sequences=True`) and compared to the ROBIN construct in this
   container: exact match, substring containment, and a Levenshtein alignment that separates
   *substitutions* from *flanking additions or deletions*. §2's grade definitions turn on exactly
   that distinction, so it is computed, not eyeballed.
4. **Cation modelled** is read from the deposited coordinate file (HETATM records for K, NA, TL,
   NH4, SR), not from a title or an abstract.
5. **Solution folding data** (CD, thermal melting, imino-proton counting, native gel) comes from
   the literature through PubMed and web search, with a DOI or PMID in the row.

This is a weaker starting point than a curated quadruplex index: it can miss a structure that
neither names its gene nor shares enough sequence to align. **Any A2 row is therefore a lower
bound on the evidence that exists**, and the table says so. It is not a reason to soften a grade
upward.

## 2. What is expected, stated before the first query

`prereg.md` §3 expects 2 of the 6 RNA primary targets at E2 (NRAS and TERRA) and the DNA
secondary set better covered. This session commits to a sharper number, per target, so that the
audit can be wrong in public:

| Expectation | Value |
|---|---|
| Targets at **E2 or better**, of 18 rows | **6 to 7** |
| Of those, in the **RNA primary set** | **at most 2** — NRAS and TERRA, and TERRA only if a deposited TERRA construct differs from ROBIN's 10-mer by flanking nucleotides alone |
| Of those, in the **DNA secondary set** | **4 to 5** — MYC_Pu22, KRAS promoter, BCL2, VEGF, CKIT |
| **External KRAS 5′ UTR rG4s above E1** | **0.** `prereg.md` §2 already fixes them at E1 and regrading needs a deposited structure |
| Expected **E0** | RB1, MYCN, Zika_NS5, Zika3PrimeUTR, and AKTIP unless solution data is found |
| **MTOR and MYB** | genuinely uncertain — MYB's GGA repeat has a structural literature of its own (G:A tetrads), so it may reach E1 or E2 on a same-family structure while failing A1's tract census |

**If fewer than six reach E2** — the §3 threshold, which is not moved now that it is about to be
tested — then, in this order:

1. Phase 4 is written as a **case study on the covered targets from the start**, not retrofitted.
   The sentence goes into `phase4_mechanism/README.md` in the same commit as the A2 table, so no
   later session can read the gate as open.
2. **Phase 3 still runs.** The gate at stake is Phase 4's. `prereg.md` §2 makes E1 targets
   dockable, labelled E1 everywhere and never a headline, so a low E2 count narrows what Phase 4
   may claim without emptying Phase 3's target list.
3. The inversion predicted in §3 — the structures sitting in the *secondary* stratum while the
   primary stratum is RNA — is reported as a finding about the field's data, in those words.

**If six or more reach E2**, the mechanism arm runs as a panel study on those targets and the
same backbone confound caveat attaches wherever a DNA quadruplex's fold number appears.

## 3. A4 — expectation unchanged, restated for the record

`prereg.md` §3 E4 expects **few or no** ROBIN quadruplex hits to carry published affinity,
competition or structural data, because Phase 1b found no validated quadruplex ligand in the
library above the 0.4 Tanimoto applicability threshold. A near-empty table is the expected
result and is reported as a bound on external validation. A4 is **not** a gate on Phase 3 and is
run after it if time allows; if it is not run, it stays marked "not started" rather than being
quietly dropped.
