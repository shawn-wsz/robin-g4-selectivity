# Team brief — where this project actually stands

One page, written 2026-12-24. Every number here is checked against the committed tables; the long
version with sources for each is [`RESULTS_SUMMARY.md`](RESULTS_SUMMARY.md).

## The short version

**The project works, and it works as an audit rather than as an accuracy result.** The model
predicts whether a compound binds a G-quadruplex at AUROC 0.6969, which is a modest number, and
everything built on top of that number is unusually well controlled: the feature choice is nested
inside cross-validation and its cost is measured, the error bars are over scaffold partitions rather
than over seeds, every model comparison is a paired per-partition difference with a win count, and
five separate attempts to find a bigger signal were declared in advance and reported as failures.
The three claims the project can defend in front of a judge are all of that kind. The project
cannot defend a claim that it predicts *which* quadruplex a compound prefers, because it does not.

## Four results that matter

**1. An interpretable model matches and beats a fingerprint on fold selectivity, so
interpretability costs nothing here.** 207 named RDKit descriptors plus 17 shape terms, fitted with
an explainable boosting machine, reach **AUROC 0.6969 ± 0.0105 over 30 scaffold partitions** on the
backbone-matched primary fold cell, with the feature block chosen inside the cross-validation loop.
Selection is worth 0.0067 AUROC, measured. For reference, a 2026 benchmark that runs the leading
RNA–ligand models on this same screen puts **Boltz-2 at 0.530** `[INHERITED]`.

**2. Planarity is a readable curve, not a coefficient.** The plane-of-best-fit term ranks 5 of 224
by importance, its shape function is monotone at Spearman −0.923, and it crosses zero at
**0.758 Å** — flatter raises the predicted probability and more three-dimensional lowers it. One of
the other shape terms disagrees with that story, and the write-up says so.

**3. The decoy-receptor benchmark returns a clean negative, and that is the methodological
contribution.** Seven real quadruplex receptors against five non-quadruplex RNA decoys gives a win
rate of **0.5600 with a confidence interval of 0.3707 to 0.7333**, 39 of 44 cells have an interval
containing chance, four real receptors rank the screen's hits *below* its non-hits, and no gap
anywhere exceeds the width of its own cells' intervals. A 2026 review arrived at the same control
independently and calls it target swapping, which is the strongest external support the approach
has.

**4. Naming the parts of a quadruplex predicts nothing, and scrambling those names is free.**
Averaged over cells, a region-label permutation control scores at or above the observed model on 4
of 5 structural feature blocks. The cell that looked like the mechanism arm's best result has a
permuted null *above* its observed value. A frozen fingerprint that never sees the target beats all
45 hand-built physics terms, and receptor identity alone, as a one-hot, recovers most of the pooled
result.

## What is brutal about it

- **The headline accuracy is 0.70, and the within-fold task is at chance.** Median pairwise AUROC
  across the 91 target pairs is 0.5220, 35 of 91 pairs sit below 0.5, and only 15 clear their own
  permuted null. The original project pitch was about selectivity between quadruplexes, and that
  pitch does not survive the data.
- **The labels do not recover the field's own ligands.** Berberine, mitoxantrone and CX-5461 are in
  the screening library and the screen calls all three non-hits on every quadruplex it tested them
  against. A judge who knows the G-quadruplex literature will find that within a minute, so the
  write-ups say it first.
- **The docking gate failed.** On the TERRA cells the docking score ranks hits below non-hits at
  permutation p = 0.0010. On CKIT a heavy-atom count reproduces the docking AUROC to four decimal
  places. One of five rDock cells passes, and even that one does not separate from its own control
  by more than the controls' noise. A blind cavity probe explains why: there is no pocket on 2M18,
  3IBK or 7X8M, while the non-quadruplex control has a 1031 Å³ cavity, larger than five of the six
  docked quadruplexes.
- **The published seed error bars measured nothing**, because the fit is deterministic with early
  stopping off, so seed spread is exactly 0.0000 and the old bar was an internal validation split.
  That correction touches every error bar published before 2026-12-23.
- **Two bets cost real compute and returned nothing.** De-thresholding the label loses 0.0940 AUROC
  on the primary fold axis, and xTB electronic descriptors add −0.0021 on top of the 2D descriptors,
  so the headline must not be priced in xTB compute.
- **One figure in the repository reads as impressive and is not.** A ΔZ ranker scores 0.9004 against
  a label that is itself a threshold on the same measurement, so it restates how the label was built
  rather than measuring skill. It is never presented as performance, and anyone quoting it needs
  that sentence attached.

## What is left

Generated structures would add exactly one target, AKTIP, and nothing has been built because both
builders are web services with no API — the sequences are ready to paste at
`rerun_2026-12-23/structure_generation/f3_sequences_to_submit.md`. The applicability-domain section
of the README derives its threshold from the library's own distribution and cites no literature for
the rule families it compares against, so that citation check is outstanding. Phase 4x audit A4,
plan v5 §4 and §7, and the model-based half of Phase 5b have not been run.

## How to pitch it in two minutes

Lead with fold selectivity at 0.6969 from an interpretable model with a measured selection penalty,
show the planarity curve, then spend the rest of the time on the controls: the decoy benchmark's
negative, the region-scrambling control, the receptor one-hot, and the five predictions that were
declared in advance and failed. The accuracy number is the setup, and the audit is the result.
