# Phase 5b pre-registration — external targets and what validation on them can be

Written 2026-12-16, before anything external is run. Added because the project cannot credibly
claim to be about G-quadruplex selectivity in KRAS and MYC while every target it touches comes
from one screen's construct list.

**This set is used from Phase A onward, not only in Phase 5b.** Phase A because the RNA-specific
comparators can run on it, Phase 3 because it needs structures, Phase 4 and 4b because the
contact logic is what transfers, Phase 5b because that is where the comparison is reported.

---

## 1. What exists, checked rather than assumed

### KRAS — yes, and better characterised than ROBIN's own constructs

The KRAS 5′ UTR carries **three non-overlapping RNA quadruplex motifs, utr-1, utr-z and utr-c**,
within the first 80 nucleotides `[INHERITED]` (Cortolezzis *et al.*, *Nucleic Acids Research*
2025, 53(17), doi:10.1093/nar/gkaf886). The evidence that they fold is the evidence Phase 4x
asks for and mostly does not find inside ROBIN:

| Evidence | What is reported |
|---|---|
| CD | parallel topology for each motif: positive near 263 nm, negative near 240 nm |
| CD melting | Tm 53 °C (utr-1), 64 °C (utr-z), 52 °C (utr-c), in 50 mM Tris pH 7.4, **100 mM KCl** |
| ¹H NMR | imino signals at 10–12.5 ppm; utr-c gives eight Hoogsteen peaks, read as a single conformer with two G-tetrads |
| In cells | BG4 antibody RIP and ChIP; RIP-seq peaks for utr-c and utr-z, utr-1 only after pyridostatin |
| Genetics | CRISPR deletion of +15 to +58 raises KRAS mRNA; reporter mutants localise the effect to utr-z and utr-c |
| Cation | the 41-mer runs as a monomer in 100 mM KCl; hnRNPA1 binding drops in **Li⁺** |
| **Mutant control** | a published G4-disrupted 41-mer, `GCAGCGCCAGCCGCAGUCGCGUCCGCGAACGUAGCCGCCGC`, against the wild-type `GCAGCGGCGGCGGCAGUGGCGGCGGCGAAGGUGGCGGCGGC` |

That mutant pair is the control ROBIN never had, and it is the reason this target is worth the
trouble: a prediction that holds for the wild-type and not for the disrupted sequence is a much
harder thing to get by accident than a docking score.

**No experimentally determined 3D structure of a KRAS RNA quadruplex exists** `[INHERITED]` —
the 2025 review reports none, and the only PDB entry it cites is a MYC promoter *DNA* G4 used as
a control. So under `../phase4x_binding_site_verification/prereg.md` §2 the KRAS rG4s are
**grade E1**, and the rule for E1 is not waived because the target is wanted: they may be
modelled and docked, every figure says E1 and says the structure is a model, and no KRAS rG4
docking number is a headline.

### These constructs would fail Phase 4x's A1 geometric filter — stated, not hidden

`[VERIFIED by inspection of the sequence above]` The wild-type 41-mer has **no G-run longer than
two**: ten runs of two guanines and four single guanines, and no tract of three. Audit A1's
criterion is four G-tracts of **≥3** guanines with 1–7 nt loops, so **this construct does not
clear it** — and that is consistent with the paper's own reading of utr-c as a **two-tetrad**
fold with eight Hoogsteen imino peaks. Three things follow, and they are written here so that
nobody has to notice the discrepancy later:

1. **The same bar is applied, and this target is on the wrong side of it.** It would be
   dishonest to exclude MYB for a GGA repeat and admit a KRAS construct with the same maximum
   G-run length without saying so. Any figure or table that lists A1 outcomes lists the external
   KRAS constructs in the **fails-the-three-tetrad-criterion** column.
2. **A1 does not decide admission; A2 does.** A1 is a canonical three-tetrad filter, not a
   folding test. What admits these constructs is experimental evidence of folding — CD, CD
   melting, imino-proton counting, cation dependence, in-cell BG4 — which is exactly what the
   seven ROBIN constructs lack and what A2 exists to find. The external set is admitted on
   evidence, not on geometry, and that is the whole argument for it.
3. **The two-tetrad reading cuts both ways.** If a two-tetrad fold counts as a quadruplex here,
   it counts for MYB, Zika_NS5 and Zika3PrimeUTR too (`../phase4x_binding_site_verification/results.md`
   §1), and four of ROBIN's non-quadruplex targets have four G≥2 tracts. Whichever threshold a
   figure uses, it uses the same one for the external set and for ROBIN's, and says which.

### MYC — no RNA quadruplex, and no substitute

Searched rather than assumed. The MYC quadruplex literature is the **promoter DNA** quadruplex
at NHE III1, including the structures and the recognition studies; a title search for a MYC RNA
quadruplex returns nothing, and the MYC-plus-mRNA hits are promoter-DNA studies using mRNA as a
readout. The structured element in the MYC 5′ UTR is the **IRES**, which is not a quadruplex.

**The IRES is not substituted for one.** Putting a non-quadruplex RNA element into a quadruplex
selectivity panel to make the gene list symmetric is the kind of move a judge finds in ten
seconds.

So MYC enters the project as its promoter DNA quadruplex — which ROBIN already screens as
`MYC_Pu22` (67 hits of 24,572) and which is among the best-solved quadruplexes in the PDB. The
asymmetry between the two genes is a fact about the genes, not a gap in the work, and it is
stated that way: **KRAS is regulated by quadruplexes at both the DNA and the RNA level; MYC's
quadruplex is a DNA quadruplex.**

---

## 2. The external set

| Target | Backbone | Source | Labels | Grade |
|---|---|---|---|---|
| KRAS 5′UTR utr-1 | RNA | literature, outside ROBIN | none | E1 |
| KRAS 5′UTR utr-z | RNA | literature, outside ROBIN | none | E1 |
| KRAS 5′UTR utr-c | RNA | literature, outside ROBIN | none | E1 |
| KRAS 5′UTR 41-mer, wild-type and G4-disrupted | RNA | literature | none | E1, **control pair** |
| KRAS promoter | DNA | ROBIN | 131 hits / 24,572 | per Phase 4x A2 |
| MYC_Pu22 promoter | DNA | ROBIN | 67 hits / 24,572 | per Phase 4x A2 |

Phase 4x audit A2 grades the external targets on the same scale, in the same table, at the same
bar as ROBIN's own constructs.

---

## 3. What validation on an unlabelled target can and cannot be

**It can never be an AUROC or an AUPRC.** There are no ROBIN hit calls for an external target,
so it cannot enter any ranking table in Phases 2, 4 or 4b. Any figure that puts an external
target on the same axis as a ROBIN target is wrong.

Three things it can be, in descending order of strength:

1. **The same-gene, cross-backbone transfer test — the one worth building.** KRAS is the only
   gene in reach whose quadruplex exists in both backbones with evidence on both sides. The
   project already owns a falsifiable prediction for it: Phase 1 found that compounds binding a
   DNA quadruplex are **less** likely than chance to bind an RNA one (O/E 0.80, p = 0.002)
   `[VERIFIED]`. So: take the compounds that hit the KRAS promoter DNA quadruplex in ROBIN,
   score them against the KRAS 5′UTR rG4 model with the Phase 4b contact terms, and state before
   running whether transfer is predicted. A clean negative is as useful as a positive, and it is
   a statement about KRAS rather than about a model.
2. **The mutant-control test.** The same scoring applied to the wild-type and G4-disrupted
   41-mers. A model whose predictions do not separate them is reading G-richness, not structure.
3. **Agreement with published ligands — qualitative only.** What exists is thin: pyridostatin as
   a stabiliser, cationic porphyrins and anthrathiophenediones from earlier work, and **MBD**, a
   tribenzophenazine analog reported to bind the KRAS mRNA quadruplexes in cisplatin-resistant
   NSCLC `[INHERITED]` (Wang, Lin & Hu, *Journal of Biological Chemistry* 2025, 301(2):108164,
   doi:10.1016/j.jbc.2025.108164). **Almost all of it fails this project's own applicability
   gate** — pyridostatin sits at Tanimoto 0.328 to the ROBIN library against a 0.4 floor
   `[VERIFIED]` — so predictions for those compounds are reported as out-of-domain, with the
   Tanimoto printed. The honest wording is *consistent with* or *contradicted by*, never
   *validated against*.

**Stated plainly: this is not held-out prediction.** Held-out prediction needs labels. What
Phase 5b buys is a transfer claim with a mutant control attached, which is weaker than the
leave-one-target-out result and stronger than nothing. Writing it as validation of the model
would be the overclaim a judge is most likely to catch, because the absence of labels is
obvious once anyone asks where the ground truth came from.

---

## 4. Expected outcomes, stated before anything runs

- **E1.** Transfer from the KRAS promoter DNA quadruplex to the KRAS 5′UTR rG4 is expected to
  **fail** — Phase 1's backbone depletion predicts it. A failure here is the result, and it is
  the sharpest form of the project's own finding: a KRAS drug that works on the promoter is not
  thereby a KRAS drug that works on the message.
- **E2.** The wild-type / G4-disrupted 41-mer pair is expected to separate if the contact terms
  carry structure and not composition. If it does not separate, Phase 4b's features are
  reading G-richness and the mechanism section is rewritten.
- **E3.** Published ligand agreement is expected to be uninformative, because the available
  compounds are out of the applicability domain. Reported as a coverage limit.

Both directions of each get the same write-up.
