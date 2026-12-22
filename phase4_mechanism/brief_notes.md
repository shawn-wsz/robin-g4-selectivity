# Phase 4 and 4b — the one-page version

Plain-language notes, one or two sentences each: what the experiment or graph describes, and
what it implies for where the project goes next. Every number, caveat and provenance tag is in
[`results.md`](results.md) and
[`../phase4b_physics_interaction_model/results.md`](../phase4b_physics_interaction_model/results.md);
nothing is qualified here.

Figures: `panels/phase4_panel_ablation.png`, `panels/phase4_panel_geometry.png`,
`../phase4b_physics_interaction_model/panels/phase4b_panel_rungs.png`. The CSV behind each panel
is named under it.

**The one thing to know:** naming the parts of a quadruplex and counting what a docked ligand
touches in each does not predict which compounds bind, and scrambling those names costs the
model nothing — so the mechanism headline has to be carried by what the structure makes
*impossible*, not by which pocket a ligand prefers.

---

## Experiment 1 — core versus loop ablation (E4-1)

**What it was.** Fitted six nested feature blocks per docked cell — ligand alone, core-tetrad
contacts alone, loop contacts alone, both, all structure, and everything — and fitted each
structural block again five times with the region labels randomly reassigned.
**What it means.** No structural block pulls clear of the plain ligand block on any of the five
cells, and on average the scrambled version scores slightly higher than the real one, which
says the descriptors are measuring how much contact there is rather than where it lands. The
project's mechanism claim cannot be "binders prefer the tetrad face", and the remaining honest
version of the claim is about shape and access rather than about site preference.

## Experiment 2 — where the top poses sit (E4-2)

**What it was.** For each receptor, the fraction of hits and of non-hits whose best pose sits on
the terminal tetrad, a loop, a flank or the backbone.
**What it means.** Hits and non-hits land in the same regions to within ten percentage points
everywhere, so the receptor decides where a ligand goes and the label does not, which closes
occupancy as a route to the headline and leaves the ligand-only axis as the one that works.

## Experiment 3 — loop contacts against the measured signal (E4-3)

**What it was.** Rank correlation between the fraction of a ligand's contacts falling on loop
residues and its measured binding signal, on every compound with a call.
**What it means.** Flat on all four cells (|ρ| under 0.03), so there is no weaker, graded
version of the loop effect hiding under the pass/fail labels either, and the project should stop
spending compute on loop-versus-core framings.

## Experiment 4 — the size confound (E4-4)

**What it was.** Every structural term ranked on its own, plotted against how strongly it
correlates with plain heavy-atom count.
**What it means.** On CKIT the best structural term is 88% ligand size wearing a geometric name,
which is the same trap Phase 3 found, but KRAS's best term is buried *fraction*, which is
size-normalised by construction and is the one geometric quantity in the phase worth a second
look.

## Experiment 5 — the rung ladder (Phase 4b, P1 to P4)

**What it was.** Four models of increasing freedom on the same pooled rows: 45 named physics
terms, the same terms with region labels scrambled, a frozen ligand fingerprint that never sees
the target, and the named terms plus a learned residual.
**What it means.** The fingerprint that cannot see the target beats the named physics by a wide
margin and the named physics sits at its own base rate, so for this dataset the chemistry of the
compound is the signal and the modelled interaction is not; the board should lead with the
ligand-side result and present the physics terms as the control that rules out the alternative.

## Experiment 6 — leave-one-target-out (Phase 4b)

**What it was.** Train on two targets, predict the third, for each rung.
**What it means.** The named terms do not transfer at all, which was predicted in writing before
the run and is the one prediction in the phase that held — a pre-registered failure that
strengthens rather than weakens the write-up.

## Experiment 7 — the receptor-identity control (Phase 4b, post hoc)

**What it was.** A model given nothing but a code for which receptor each row came from, on the
same pooled task as the full named-term model.
**What it means.** It recovers almost all of the full model's performance, so any pooled number
in this phase is mostly a per-assay base-rate lookup; every pooled result the project quotes
from here on needs this control beside it.

## Experiment 8 — the 2′-OH ablation (Phase 4b, pre-registered)

**What it was.** Removed every term involving the ribose 2′-OH — the one chemical difference
between an RNA and a DNA quadruplex — and refitted four read-outs.
**What it means.** Nothing changed, including a backbone read-out that is perfect with and
without the terms, so the sugar is not what the model uses to tell RNA from DNA and the fold-axis
backbone confound stays open; the fix remains the backbone-matched fold task already fitted in
Phase 2, not this ablation.

---

## Figure `phase4_panel_ablation.png`

**(a) Each feature block on each docked cell, with KRAS and MYC named.**
Describes: how well each block ranks that cell's hits, as AUPRC over the cell's own base rate,
with the spread across ten seeds.
Implies: every bar sits within seed noise of the ligand-only bar, so the structural descriptors
buy nothing, and the named empty slot for MYC states plainly that no structure of its construct
exists rather than hiding the gap.
CSV: `tables/phase4_cells.csv`

**(b) The same blocks against their own scrambled-label null.**
Describes: observed performance against the mean of five runs in which each residue's region
label was reassigned at random.
Implies: scrambling is free, and on one cell it helps, which is the single most decision-relevant
panel in the phase because it rules out the mechanism story the project had planned to tell.
CSV: `tables/phase4_cells.csv`

## Figure `phase4_panel_geometry.png`

**(a) Hit occupancy against non-hit occupancy, one point per receptor and region.**
Describes: the fraction of each class whose top pose sits in a given region, with the diagonal
marking no difference.
Implies: everything is on the diagonal within ten points, so there is no region that binders
prefer and non-binders avoid, and the two labelled outliers are the largest gaps the data
contains rather than effects.
CSV: `tables/phase4_occupancy.csv`

**(b) Every structural term, ranked alone, against how much of it is ligand size.**
Describes: each term's standalone AUROC plotted against its rank correlation with heavy-atom
count, with heavy-atom count itself marked.
Implies: the terms that rank best are the ones most correlated with size, which is the third
time this project has caught the same confound and is now worth stating as a standing check
rather than a per-phase discovery.
CSV: `tables/phase4_size_confound.csv`

## Figure `phase4b_panel_rungs.png`

**(a) The four rungs, cross-validated and held out by target.**
Describes: each rung's AUPRC over base rate under scaffold cross-validation and under
leave-one-target-out.
Implies: the frozen ligand fingerprint is the tallest bar under both and the named terms are at
the base-rate line under both, which is the result the board's mechanism section has to be built
around.
CSV: `../phase4b_physics_interaction_model/tables/phase4b_rungs.csv`

**(b) The 2′-OH ablation on four read-outs, with the receptor-identity control.**
Describes: each read-out fitted with and without the ribose terms, against a dotted line showing
what a model that knows only which receptor a row came from achieves on the pooled task.
Implies: the ablation moves nothing and the control nearly matches the full model, so the pooled
numbers are a base-rate lookup and the backbone confound is still open.
CSV: `../phase4b_physics_interaction_model/tables/phase4b_rungs.csv`
