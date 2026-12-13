# Phase 1 pre-registration

Written before any analysis was run. Timestamp of writing: 2026-12-13, before the first
execution of `phase1_overlap.py`.

## Targets

15 G-quadruplex columns, taken from `SMM_Sequence_Table_hit_rates.csv` where
`Structure Type == "G-quadruplex"`:

- DNA (9): KRAS, MTOR, MYB, MYC_Pu22, VEGF, RB1, BCL2, CKIT, MYCN
- RNA (6): NRAS, TERRA, EWSR1, AKTIP, Zika_NS5, Zika3PrimeUTR

## Pre-stated expectations

**E1 — strict-subset fraction.** Among compounds with a non-null call on all 15 and at least
one hit among the 15, I expect **> 95%** to hit a strict subset (i.e. not all 15). Published
per-target hit rates for these targets are 0.27–1.19%, so a compound hitting all 15 would be
extraordinary. This number alone is therefore nearly uninformative, and I state it only
because section 9 asks for it. The informative pre-statements are E2–E4.

**E2 — observed/expected overlap.** Under independence of the two marginal hit rates, O/E = 1.
I expect the median pairwise O/E across the 105 pairs to be **substantially above 1, in the
range 5–30**: compounds that hit one quadruplex are far more likely than chance to hit
another. Any median O/E < 2 would be a surprise and would argue that quadruplex binding is
already near-independent across targets.

**E3 — Jaccard.** I expect the median pairwise Jaccard index of hit sets to be **below 0.35**.
High O/E and low Jaccard are compatible and are the expected joint signature: strong
enrichment over chance, but still mostly non-shared hit sets.

**E4 — DNA vs RNA stratification.** I expect within-backbone pairs (DNA–DNA, RNA–RNA) to show
**higher** mean O/E than cross-backbone pairs (DNA–RNA). If the gap is large relative to the
spread of within-group pairs, the backbone separates hit sets more cleanly than the fold does,
which is outcome 3 in section 9 and reshapes section 2.

## Measurability threshold (stated before running)

Discrimination between quadruplexes is called **measurable** if both hold:

1. **Separation.** Median pairwise Jaccard < 0.50 — pairs share less than half their hits —
   and the permutation null (1000 degree-preserving draws) is rejected for a majority of the
   105 pairs at two-sided p < 0.05 after Benjamini–Hochberg correction, in either direction.
   A pair whose overlap is indistinguishable from the degree-preserving null carries no
   target-specific information.
2. **Sufficiency.** Section 9's floor: **≥ 50 compounds that hit one member of a pair and not
   the other**, for the pairs to be modelled; or, failing that, ≥ 50 after pooling
   discriminating compounds across pairs with pair identity as a feature.

If 1 holds and 2 fails, discrimination exists but the prediction arm is not powered, and
Phases 2–4b do not run. If 1 fails, quadruplex hit sets carry no target-specific structure
and the project's claim does not survive Phase 1.

Both outcomes are reported whichever way they fall.
