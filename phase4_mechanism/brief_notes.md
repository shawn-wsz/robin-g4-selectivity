# Phase 4 and 4b — the plain version

Full numbers, caveats and provenance tags are in [`results.md`](results.md) and
[`../phase4b_physics_interaction_model/results.md`](../phase4b_physics_interaction_model/results.md).
Nothing is hedged here.

## What Phase 4 did

Phase 4 asked whether the place a ligand lands on a quadruplex explains which compounds bind
it. Five docking cells from Phase 3 were regenerated in full, those being KRAS on 7X8M, TERRA
on 3IBK, CKIT on 2O3M and on 4WO2, and the non-quadruplex RNA 1CSL as a control, and every
residue of every receptor was labelled as a terminal tetrad, an internal tetrad, a loop, a
flank, the backbone groove or a potassium ion. For each ligand's best pose the script then
counted what that pose touched in each region, together with hydrogen bonds separated by
whether they reach a base, a ribose 2′-OH or a phosphate, aromatic stacking overlap with the
tetrad face, and buried surface area. Six nested feature sets were fitted and compared, running
from ligand chemistry alone through core-tetrad contacts alone, loop contacts alone, the two
together, all structural terms, and everything at once. The control that decides the phase is a
permutation, because the same descriptors were recomputed five more times with each residue's
region label reassigned at random, which preserves the pose and the chemistry and destroys only
the question of which part of the structure a contact landed on.

Everything was fitted as a ranking problem with Murcko-scaffold GroupKFold over five folds and
ten random seeds, and no docked-pose score was used anywhere, because Phase 3's gate failure
forbids it.

## What Phase 4b did

Phase 4b pooled those rows across targets and asked whether named physics terms are the right
way to represent a ligand and a target together at all. Four models of increasing freedom were
fitted on the same 702 rows, those being the 45 named terms, the same terms with their region
labels scrambled, a frozen ligand fingerprint that never sees the target, and the named terms
plus a learned residual. Each was then tested again with an entire target held out, so that the
model had to predict a target it had never seen. The pre-registered 2′-OH ablation removed every
term involving the ribose hydroxyl, which is the one chemical difference between an RNA and a
DNA quadruplex, and refitted four read-outs to measure how much of the project's fold-axis
signal rides on the sugar backbone.

## The graphs, one sentence each

**`panels/phase4_panel_ablation.png` (a).** Every structural feature block sits within seed
noise of the plain ligand block on all four quadruplex cells, and MYC holds a named empty slot
because no structure of its own construct exists.

**`panels/phase4_panel_ablation.png` (b).** Averaged across cells, the same terms fitted to
randomly reassigned region labels score as well as or better than the real labels on four of
the five blocks, reaching 1.41 against the real 1.18 on CKIT 2O3M.

**`panels/phase4_panel_geometry.png` (a).** Hits and non-hits put their best pose in the same
regions on every receptor, since the largest gap anywhere is ten percentage points on the 3IBK
flank, and that gap is not caused by the channel potassiums.

**`panels/phase4_panel_geometry.png` (b).** The structural terms that rank best on their own are
largely the ones most strongly correlated with plain heavy-atom count, although KRAS's best
term is buried fraction, which is size-normalised by construction.

**`../phase4b_physics_interaction_model/panels/phase4b_panel_rungs.png` (a).** A frozen ligand
fingerprint that never sees the target outscores the 45 named physics terms under both scaffold
cross-validation and leave-one-target-out, while the named terms themselves sit at their own
base rate.

**`../phase4b_physics_interaction_model/panels/phase4b_panel_rungs.png` (b).** Removing the
2′-OH terms changes none of the four read-outs, and a model told nothing except which receptor
each row came from reaches 1.28 against the full named-term model's 1.39 on the pooled task.

CSVs behind the panels: `tables/phase4_cells.csv` for the ablation figure,
`tables/phase4_occupancy.csv` and `tables/phase4_size_confound.csv` for the geometry figure,
and `../phase4b_physics_interaction_model/tables/phase4b_rungs.csv` for the rung figure.

## What this means for the project

The mechanism headline can no longer be that binders prefer the tetrad face, because the model
performs the same when it is told which residues are the tetrad face and when it is told
nothing of the kind. The honest version of the headline is that the chemistry of the compound
carries the signal while the modelled interaction does not, and the permutation control is what
turns that from a weak result into a stated one.

Phase 4c is constrained by this before it starts, since §5 of Phase 4b's prereg said in advance
that if the scrambled model matched the real one then Phase 4c may not be built on the named
region terms, and the scrambled model did match. Whoever picks up Phase 4c therefore starts
from the ligand side rather than from the region vocabulary.

The fold-axis backbone confound is still open, because the 2′-OH ablation shows only that the
confound is not carried by the sugar terms specifically, and the read-out that tells RNA from
DNA is perfect with and without them. The fix for that remains the backbone-matched fold task
already fitted in Phase 2, which gives 1.45 times base rate.

For the board, a negative result that carries its own permutation control is a stronger exhibit
than a weak positive would have been, and it fits what Phases 1, 2 and 3 already found, because
each of them pointed at the ligand rather than at the target. KRAS and MYC both still appear by
name in the primary figure, as Amendment 2 requires. The one geometric quantity worth a second
look is buried fraction on KRAS, which ranks at AUROC 0.610 and is size-normalised rather than
being ligand size wearing a geometric name.
