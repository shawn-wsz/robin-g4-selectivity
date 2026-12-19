# Scope decision — which quadruplexes the project is about

Written 2026-12-16, in response to the question "our original plan was only RNA, so why does the
work lean on nine DNA promoter quadruplexes?"

**Status: ADOPTED 2026-12-16.** The project owner chose **Option B — RNA-primary, DNA as a
declared secondary**. The amendment drafted in §5 is now in force and lives at the foot of
[`prereg.md`](prereg.md) as Amendment 1. It governs **Phase 3 onward only**; every Phase 1 and
Phase 2 number stands as run.

---

## 1. The question that started this: the RNA forms of KRAS and MYC

They do not exist in ROBIN. `[VERIFIED]` against the raw
`SMM_full_results/SMM_Sequence_Table_hit_rates.csv`:

- The only target names containing KRAS or MYC are **KRAS**, **MYC_Pu22** and **MYCN**.
- All three are `Biomolecule Type = DNA`. Neither sequence contains a single U.
  - `KRAS` — `AGGGCGGTGTGGGAAGAGGGAAGAGGGGGAGGCAG`, the DNA promoter quadruplex.
  - `MYC_Pu22` — `AGGGTGGGGAGGGTGGGG`, the Pu22 DNA promoter construct.
- ROBIN screened **one construct per gene**. There is no KRAS 5'UTR RNA quadruplex and no MYC
  RNA quadruplex anywhere in the 36-target panel.

So nothing was filtered out and nothing was mis-named. The RNA forms were never screened, and no
reanalysis of this dataset can recover them. The nearest thing the panel contains is **NRAS**,
which *is* an RNA quadruplex (the NRAS 5'UTR, `UGUGGGAGGGGCGGGUCUGGG`) and is already in panel 6.
The RAS family therefore appears on both backbones, but through two different genes.

Panel 6 was not missing any target it could have shown. It carried all 14 of the powered set; the
only absentee was **MYCN**, dropped because it was screened on 5,756 compounds against 21k–24.5k
for the rest (`[VERIFIED]` in Phase 1). That exclusion was correct but invisible — the panel
simply had no MYCN column and said nothing about why. That is the defect worth fixing, and it is
fixed: panel 6 now gives all 15 targets a slot, greys MYCN and labels it *not powered*, marks
`n.d.` where a target has too few monogamous binders to fit, and states in the footnote that
ROBIN holds no RNA form of KRAS or MYC.

## 2. The 15 quadruplexes, by backbone

`[VERIFIED]` from the raw sequence table.

| | targets |
|---|---|
| **DNA G4 (9)** | BCL2, CKIT, KRAS, MTOR, MYB, **MYCN**, MYC_Pu22, RB1, VEGF |
| **RNA G4 (6)** | AKTIP, EWSR1, NRAS, TERRA, Zika3PrimeUTR, Zika_NS5 |

MYCN is excluded from the primary set on coverage, leaving **8 DNA + 6 RNA**.

Worth noting for the fold axis: **all 21 non-G4 ROBIN targets are RNA** (hairpins, pseudoknots,
three-way junctions, triple helices). There is no DNA hairpin, no DNA stem, nothing.

## 3. What the data says about where the signal is

This is the part that should decide the scope, and it points the opposite way from what the
"we leaned on DNA" framing assumes.

Phase 2's per-pair within-fold AUROC, ECFP4, split by backbone (`[VERIFIED]`, recomputed this
session from `tables/phase2_pair_auroc.csv`; the medians already appear in `results.md` §3.5):

| stratum | pairs | median AUROC | IQR | pairs > 0.55 |
|---|---|---|---|---|
| DNA–DNA | 28 | **0.461** | 0.441–0.497 | 11% |
| DNA–RNA | 48 | 0.547 | 0.504–0.598 | 48% |
| **RNA–RNA** | 15 | **0.567** | 0.522–0.598 | **67%** |

- RNA–RNA vs DNA–DNA: Mann–Whitney **p = 5.3 × 10⁻⁴**, two-sided
- RNA–RNA vs DNA–RNA: Mann–Whitney p = 0.75, two-sided. Reported, but nothing below rests on
  it: with 15 pairs against 48 a non-significant result cannot show the two strata are alike.
- RNA–RNA real minus its own permuted null: **+0.072**

**This corrects the reading in `results.md` §5.** That section says the within-fold signal "is
backbone signal, not fold signal", on the strength of DNA–RNA (0.547) beating DNA–DNA (0.461).
But that comparison alone cannot tell "the model is detecting the backbone" apart from "the DNA
quadruplexes are simply indistinguishable from each other". The RNA–RNA stratum separates the
two, and it comes down on the second: RNA–RNA pairs are **same-backbone**, so a
backbone-detection shortcut is unavailable to the model there, and they still score *highest* of
the three strata. That alone settles it, with no comparison between strata needed.

The honest statement is therefore:

> Ligand-only within-fold discrimination is present among the RNA quadruplexes and absent among
> the DNA ones. It is not an artifact of the model reading the sugar backbone.

Phase 1 agrees, on an independent statistic. Discriminating-compound counts per pair
(`[VERIFIED]`, corrected tables): RNA–RNA median 222, DNA–RNA 190.5, DNA–DNA 105.5. The RNA pairs
are the best-powered as well as the most separable.

### What this means for the project's claim

Section 2's pillar 1 is "it exists — compounds already prefer some quadruplexes over others".
That pillar is carried almost entirely by the six RNA quadruplexes. The 28 DNA–DNA pairs sit at
0.461, below chance, with 1 of 28 clearing the null — they contribute no phenomenon for pillar 2
("it comes from where contacts land") to explain. A target-aware model trained on a
backbone-mixed set is being asked to explain a signal that two-thirds of its pairs do not contain.

## 4. The options, and the recommendation

### Option A — RNA-only
Drop the 8 DNA quadruplexes. Primary set becomes 6 targets, 15 pairs.

- **For:** matches the project's umbrella and ROBIN's own purpose; puts the whole analysis where
  the signal is; makes the fold axis backbone-matched (see Option B's second point).
- **Against:** this is the costly one. Section 2's entire motivation is **KRAS and MYC promoter
  DNA quadruplexes** — "The DNA that switches each gene on folds into a four-stranded knot".
  Deleting DNA deletes the lay opening and the oncology hook. The remaining oncology content is
  NRAS, EWSR1 and TERRA; two of the six are Zika viral. It also **deletes the evidence for the
  project's own complaint** that clinical G4 ligands are master keys — the DNA–DNA null result is
  that evidence, and it is the strongest version of it in the data.
- 15 pairs is also a thin base for pillar 3 (generalisation) and for Phase 5b.

### Option B — RNA-primary, DNA as a declared secondary **(ADOPTED 2026-12-16)**

Primary analysis: the **6 RNA quadruplexes**. Pillars 1 and 2 are tested there, and every headline
number comes from there. The **8 DNA quadruplexes** stay in, pre-registered as a secondary
stratum, reported separately and never pooled into a headline.

Why this one:

1. **It puts the primary where the phenomenon is** without throwing away the DNA result. The
   DNA–DNA null is reported as what it is — a negative result that directly supports §2's premise
   that core-stacking ligands cannot tell promoter quadruplexes apart. That is a finding, and it
   is a better finding than a diluted positive.
2. **It cleans up the fold axis.** All 21 non-G4 ROBIN targets are RNA. Task F as currently run
   asks "does this compound bind ≥1 of 14 quadruplexes", with a backbone-mixed positive class
   against an all-RNA negative class — so a compound can score as fold-selective partly by
   preferring DNA, not by preferring quadruplexes. Restricting the primary to RNA G4s vs RNA
   non-G4s makes the comparison backbone-matched and the §2 prediction ("fold selectivity derives
   from core stacking") actually testable. This confound is not currently declared anywhere.
3. **Power holds.** `[VERIFIED]` this session: the RNA-only complete-case set is the same 19,190
   compounds, with **604 RNA-G4 binders** (80% of the 759). The RNA targets carry the *largest*
   per-target binder counts in the panel — EWSR1 237, AKTIP 171, Zika3PrimeUTR 150, Zika_NS5 136,
   TERRA 98, NRAS 92. All 15 RNA–RNA pairs clear Phase 1's 50-compound gate (min 94, median 222).
   By contrast DNA-only would give 21,110 complete-case compounds but only **343** binders.
4. **It keeps pillar 3 honest.** DNA becomes the generalisation test: a model that explains RNA
   within-fold selectivity and is then shown not to transfer to DNA promoter quadruplexes is a
   more informative result than one never asked.

### Option C — both as equals
Status quo. Not recommended: it produces pooled medians over 91 backbone-mixed pairs that average
a real effect against a null one. The pooled "within-fold median 0.522" in `results.md` is such a
number, and on its own it means very little.

## 5. The amendment, as adopted

Now in force at the foot of [`prereg.md`](prereg.md), in fuller form. Kept here as the text the
decision was taken on.

> **Amendment 1 to the Phase 2 pre-registration — scope.** Dated 2026-12-16, after Phase 2 was
> run and before Phase 3 begins.
>
> The pre-registered Phase 2 treated all 14 powered quadruplexes as one primary set. Its own
> results show the within-fold effect is confined to the RNA subset (RNA–RNA median pairwise
> AUROC 0.567 against DNA–DNA 0.461, p = 5.3 × 10⁻⁴). From Phase 3 onward the **primary set is
> the 6 RNA quadruplexes**; the 8 DNA quadruplexes are a **secondary stratum**, reported
> separately as a generalisation test and never pooled into a headline figure.
>
> **This narrowing is declared, not applied retrospectively.** Every Phase 1 and Phase 2 number
> already published stands as run, on the 14-target set, and is not recomputed or reinterpreted
> to suit the new scope. The backbone split that motivates the change was itself **post hoc** in
> Phase 2 — `prereg.md` contains no mention of a backbone stratification, and `results.md` §3.5
> is correctly labelled as post hoc. The RNA–RNA/DNA–RNA comparison added in this document is
> post hoc on the same already-run data and carries the same label. The change earns its
> pre-registered status only for Phase 3 onward.
>
> Task F is re-specified for the primary set: positives are compounds binding ≥1 RNA
> quadruplex, negatives compounds binding none, both drawn from the complete-case set over the
> 21 non-G4 RNA targets plus the 6 RNA G4s — a backbone-matched fold axis. The 14-target Task F
> is retained as the secondary.

## 6. What does **not** change

- No Phase 1 or Phase 2 number is withdrawn or restated. They were run on a declared set and they
  stand.
- The project title and §2 claim stay about **quadruplexes**, not about RNA. The hypothesis
  ("discrimination is governed by contacts outside the conserved core") is a claim about the G4
  fold; narrowing the primary set narrows where it is *tested*, not what it says.
- §2's lay opening keeps KRAS and MYC. They remain the motivation and are now also the sharpest
  negative result in the work.
