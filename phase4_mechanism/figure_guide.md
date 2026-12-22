# Phase 4 and 4b — the figures, in detail

A walk through each of the six panels: what is plotted, how every quantity on the axes was
computed, and what the panel shows. Terms are defined where they first appear, and the
definitions hold for every later panel. The numbers themselves are in
[`results.md`](results.md) and
[`../phase4b_physics_interaction_model/results.md`](../phase4b_physics_interaction_model/results.md).

## Terms used in every panel

**Hit and non-hit.** ROBIN screened each compound against each target on a small-molecule
microarray and recorded a binary call, so a hit is a compound the screen called a binder for
that one target. Every model in these phases ranks compounds by how likely they are to be a hit
on one named target, so the labels never cross targets.

**Base rate.** The fraction of the compounds in a cell that are hits, which is the probability
of picking a hit at random from that cell. The base rate differs from cell to cell, being 0.3119
on CKIT, 0.3644 on KRAS, 0.3952 on TERRA and 0.0403 on the 1CSL control, so raw scores from
different cells cannot be compared directly.

**AUPRC.** The area under the precision–recall curve, which measures how well a ranking puts
hits near the top. The value depends on the base rate, because a cell with more hits scores
higher for the same quality of ranking.

**AUPRC ÷ base rate, also called lift.** The AUPRC divided by the base rate of the cell it was
measured on, which is the project's standard metric because it is comparable across cells with
different hit rates. A value of 1.0 means the ranking is no better than shuffling the compounds,
and the dashed red line on every panel marks that point. A value of 1.2 means the ranking
concentrates hits twenty percent better than chance.

**AUROC.** The area under the receiver operating characteristic curve, where 0.5 is no ranking
at all and 1.0 is perfect. The project's standing rule is that AUROC is never reported on its own
and always beside AUPRC with its base rate, because AUROC can look respectable while the top of
the list is mostly misses.

**Out-of-fold prediction.** Each compound is scored by a model that was never trained on it,
because the data is split into five parts and each part is predicted by a model fitted on the
other four. All reported numbers are out-of-fold, so none of them are training-set scores.

**Murcko scaffold and GroupKFold(5).** A Murcko scaffold is what remains of a molecule once its
side chains are stripped and only the ring systems and the linkers between them are kept.
GroupKFold(5) puts all compounds that share a scaffold into the same fold, so a model is always
tested on chemistry it has not seen, which is a harder and more honest split than splitting at
random.

**Seeds and the whiskers.** Every cell was fitted ten times with different random seeds, which
changes both the fold assignment and the model's own randomness. The bar height is the mean over
those ten runs and the thin vertical or horizontal whisker spans the lowest and highest of the
ten. Two bars whose whiskers overlap are not distinguishable in this data.

**Pose.** Docking returns nine candidate placements of a ligand in the receptor, ordered by the
program's own score. These phases use only the geometry of the best-scoring placement, called
the top pose, and never the score attached to it, because Phase 3's gate failure forbids using
docked-pose scores as evidence.

**Region.** Every residue of every receptor was labelled with one of terminal tetrad, internal
tetrad, loop, flank, groove or backbone, non-quadruplex, or cation. A tetrad is a layer of four
guanines held together in a square by hydrogen bonds, and a quadruplex is a stack of those
layers, so the terminal tetrads are the two exposed faces at the top and bottom of the stack and
the internal tetrads are the layers sandwiched between them. A loop is the stretch of
nucleotides that connects one G-run to the next, a flank is the unstructured sequence hanging off
either end, and a cation is a potassium or similar ion sitting in the channel down the middle of
the stack. The labels come from ElTetrado 1.12.4, which stands in for the licence-gated DSSR and
was validated against eleven published tetrad counts before use.

**Core.** Terminal tetrads and internal tetrads together, which is the part of the structure the
project's original hypothesis expected binders to prefer.

---

## Figure 1 — `panels/phase4_panel_ablation.png`

### Panel (a): each feature block on each docked cell

**What is on the axes.** The horizontal axis holds the five docked cells, labelled by target and
by the PDB entry of the structure used, and the vertical axis is AUPRC ÷ base rate measured on
that cell's own base rate. Within each cell there are six bars, one per feature block, and the
whiskers span the ten seeds.

**What a cell is.** One combination of a target, one solved structure of that target, and one
scoring function. CKIT appears twice because two structures of the same construct exist, those
being 2O3M and 4WO2, and Phase 3 found that pose placement does not transfer between two
structures of one target, which is why both are carried rather than one being chosen.

**What the six feature blocks contain.**

- *Ligand only* holds ten or eleven countable properties of the compound alone, such as heavy
  atom count, rotatable bonds and ring count, with no information about the target whatsoever.
  This block is the bar every other bar has to beat in order to justify the structural work.
- *Core only* holds the contacts, hydrogen bonds and buried surface that fall on terminal and
  internal tetrads.
- *Loop only* holds the same quantities restricted to loop residues.
- *Core plus loop* is the two together.
- *All structure* adds the remaining regions, the stacking overlap with the tetrad face, the
  cation terms and the pose-level totals.
- *Ligand plus structure* is everything at once.

**How the structural terms were computed.** A heavy-atom contact is any pair of non-hydrogen
atoms, one on the ligand and one on the receptor, within 4.0 Å of each other, and the counts are
partitioned by the region of the receptor atom. A hydrogen bond requires a donor-to-acceptor
distance of 3.5 Å or less and a donor-hydrogen-acceptor angle of at least 130 degrees, and the
bonds are counted separately by region and by what the acceptor chemically is, which is either a
base, a ribose 2′-OH or a phosphate. Stacking overlap is the area shared between the plane of a
ligand aromatic ring and the plane of the terminal tetrad, computed by clipping one polygon
against the other. Buried surface is the solvent-accessible area the ligand loses on binding,
computed by the Shrake–Rupley method with a 92-point sphere, again split by region.

**The MYC slot.** MYC_Pu22 carries an empty hatched bar with a note, because no structure of
ROBIN's own MYC construct exists and 6YY4 is a close sequence variant rather than the construct
itself. Amendment 2 requires KRAS and MYC to appear by name in every phase's primary figure, so
the gap is shown and labelled rather than left out.

**What the panel shows.** No structural block pulls clear of the ligand-only block on any cell,
because the three cells where a structural block is nominally ahead all have overlapping seed
whiskers, so the apparent gaps are smaller than the variation between one random seed and
another.

### Panel (b): the same blocks against scrambled region labels

**What the permutation is.** Each residue of the receptor keeps its position and its chemistry
and is given a region label drawn at random from the labels present on that receptor, after which
every descriptor is recomputed from scratch and the whole model is refitted. The pose does not
move, the number of contacts does not change, and the ligand is untouched, so the only thing
destroyed is the claim that a contact on a tetrad means something different from a contact on a
loop. Five independent draws were run, named perm1 to perm5.

**What is on the axes.** The vertical axis holds the five structural feature blocks and the
horizontal axis is AUPRC ÷ base rate averaged across cells. The blue bar is the model fitted to
the real region labels, the grey bar spans the lowest and highest of the five permuted draws, and
the black diamond marks their mean.

**Why this control decides the phase.** A descriptor set that genuinely measures where a ligand
binds must get worse when the regions are relabelled at random, because the relabelling makes the
regions meaningless. A descriptor set that merely counts how much contact there is will be
unaffected, since the total is preserved no matter how the labels are shuffled.

**What the panel shows.** The permuted mean equals or exceeds the real one on four of the five
blocks, and on CKIT 2O3M the ligand-plus-structure block reaches 1.408 when scrambled against
1.175 when real, so the region labels carry nothing and on that cell actively get in the way.

---

## Figure 2 — `panels/phase4_panel_geometry.png`

### Panel (a): hit occupancy against non-hit occupancy

**What one point is.** One receptor and one region, so the point for 3IBK and flank summarises
all 248 TERRA compounds docked into 3IBK. The horizontal position is the fraction of that
receptor's non-hits whose top pose sits in that region, the vertical position is the same
fraction among its hits, the colour and marker shape both encode the region, and the dashed
diagonal marks the line where the two fractions are equal.

**What "sits in" means.** Each top pose is assigned to the single region that holds the largest
share of its heavy-atom contacts, so a pose touching mostly loop residues counts once towards
loop and not at all towards anything else.

**Reading the panel.** A point on the diagonal means hits and non-hits occupy that region in
identical proportion, a point above means hits favour it, and a point below means hits avoid it.
The vertical distance from the diagonal is the effect size, quoted in percentage points, where
one percentage point is one hundredth of the compound set rather than one percent of the value.

**What the panel shows.** Every point lies on or very near the diagonal, since the largest
deviation anywhere is the 3IBK flank at ten percentage points and the next largest is the 2O3M
loop at seven. Phase 3's Addendum C predicted a bound of ten percentage points and the data
lands exactly on it. The 3IBK flank gap was checked separately against the obvious explanation,
which is that the flank of 3IBK is where its two channel potassiums sit, and the check came back
negative, because 24.5 percent of hits and 23.3 percent of non-hits have any cation contact at
all.

### Panel (b): every structural term against how much of it is ligand size

**What one point is.** One structural term on one cell, giving roughly 140 points in total. The
horizontal position is the absolute Spearman rank correlation between that term and the
compound's heavy-atom count, and the vertical position is the AUROC obtained by ranking every
compound by that term alone.

**Spearman rank correlation.** A measure of whether two quantities rise and fall together in
rank order, ranging from −1 to +1, where the absolute value is taken here because a term that
falls as size rises is just as confounded as one that rises with it. A heavy atom is any atom
other than hydrogen, so heavy-atom count is a plain measure of how big a molecule is.

**Univariate AUROC.** The AUROC obtained from a single column used as the score, with no model
fitted, so 0.5 means that term alone orders the compounds no better than chance and a value
below 0.5 means it orders them backwards. AUROC rather than lift is on this axis because 0.5 is
the natural no-information point for a single term, and the matching AUPRC and lift for every
point are in `tables/phase4_size_confound.csv` beside it.

**The orange diamonds.** Heavy-atom count itself, plotted at a correlation of exactly 1.0 by
definition, with one diamond per cell.

**What the panel shows.** The terms that rank best on their own cluster towards the right of the
plot, which is where the correlation with size is highest, so most of their apparent signal is
molecule size wearing a geometric name. On CKIT the best structural term correlates 0.88 with
heavy-atom count, although the exception is worth naming, because KRAS's best term is buried
fraction at AUROC 0.610, which is size-normalised by construction and correlates −0.61, making
it the one geometric quantity in the phase that is not simply size.

---

## Figure 3 — `../phase4b_physics_interaction_model/panels/phase4b_panel_rungs.png`

### Panel (a): the four rungs, cross-validated and held out by target

**What a rung is.** A pre-registered ladder in which each step adds exactly one thing to the
model, so that any change in performance can be attributed to that one thing. The rungs were
written down before any of them was fitted.

- *P1, named terms.* The 45 interpretable physics terms, pooled across the three targets that
  have one structure each, giving 702 rows and 252 positives at a base rate of 0.3590. A row is
  one ligand paired with one target, and the target enters only through the region tags on its
  own contacts, which is why this is not a cross-attention model and no such model was built.
- *P2, regions scrambled.* The same 45 terms with region labels permuted, exactly as in figure 1
  panel (b), carried into the pooled setting.
- *P3, frozen ECFP4.* An extended-connectivity fingerprint of radius 2, which encodes each atom
  together with the atoms within two bonds of it as a fixed-length bit vector, computed from the
  ligand alone and never updated during training, which is what "frozen" means. This rung sees no
  target information of any kind. It stands in for Uni-Mol, a pretrained three-dimensional
  molecular encoder, whose weights are served from hosts this container cannot reach, and the
  prereg named ECFP4 as the fallback in advance, so every output row carries the substitution in
  its name.
- *P4, named terms plus a learned residual.* The 45 named terms with the fingerprint added
  alongside, which tests whether the named physics contributes anything once a learned
  representation is present.
- *Thick.* P1 with a one-hot code for the target added, meaning one extra column per target
  holding 1 for rows of that target and 0 elsewhere, which at minimum hands the model each
  target's base rate.

**The two bars.** The blue bar is scaffold GroupKFold(5) over all three targets pooled, and the
hatched grey bar is leave-one-target-out, which trains on two targets and predicts the third, so
it measures whether anything learned on one quadruplex carries over to another. Its whisker spans
the three held-out targets rather than seeds.

**What the panel shows.** The frozen fingerprint that cannot see the target reaches 1.401 under
cross-validation and between 1.68 and 1.93 held out, while the 45 named physics terms sit at
1.069 and their held-out values sit at their own base rates, so the compound's chemistry carries
the signal and the modelled interaction does not. The scrambled rung at 1.129 is above the real
one, the thick model matches the thin one to four decimal places because a held-out target's
one-hot column is constant and the trees never split on it, and P4 at 1.359 sits below P3, which
means adding the named terms to the fingerprint makes the model slightly worse.

### Panel (b): the 2′-OH ablation, with the receptor-identity control

**What the 2′-OH is.** The hydroxyl group on the 2′ carbon of the ribose sugar, which RNA has and
DNA does not, making it the single chemical difference between an RNA quadruplex and a DNA one.
Amendment 2 made this the pre-registered test of the project's fold-axis backbone confound, which
exists because all 21 non-quadruplex ROBIN targets are RNA, so a model asked to recognise a DNA
quadruplex could succeed simply by learning to prefer DNA.

**What the ablation is.** Every term involving the 2′-OH, meaning both the hydrogen bonds to it
and the contacts with the ribose, is deleted and the whole model is refitted on what remains. The
blue bar is the model with those terms and the hatched grey bar is the same model without them.

**The four read-outs, each with its own base rate printed on the axis.**

- *Pooled hit task*, 950 rows at base 0.2758, which asks whether a compound is a hit, pooling
  four cells.
- *Is the target RNA?*, 950 rows at base 0.5221, which asks the model to say which backbone the
  receptor has and is the direct test of the confound.
- *Within RNA, both cells*, 496 rows at base 0.2177, restricted to the two RNA receptors, which
  are the 3IBK quadruplex and the 1CSL non-quadruplex control.
- *Within the RNA quadruplex alone*, 248 rows at base 0.3952, restricted to 3IBK.

**The dotted orange line.** A control added after the rungs were fitted and labelled post hoc
wherever it is quoted, in which the model is given nothing except a one-hot code for which
receptor each row came from, with no chemistry and no geometry at all. It reaches 1.282 on the
pooled task against the full named-term model's 1.394, so a lookup table of per-receptor hit
rates recovers most of the pooled result. The line is drawn only across the pooled row because
that is the only read-out it was computed on.

**What the panel shows.** No read-out moves when the 2′-OH terms are removed, and the backbone
read-out is a perfect AUROC of 1.000 with them and without them, which means the remaining terms
identify the backbone through everything else that differs between an RNA and a DNA receptor,
including residue counts and region vocabulary. The ablation therefore shows that the confound is
not carried by the sugar terms specifically rather than showing that the confound is absent, and
the prereg named that collinearity limit in advance. The two lower rows make the same point from
another direction, since the model is at its base rate within the RNA quadruplex alone at 1.04
and only reaches 1.78 once the non-quadruplex RNA cell joins the pool, so the 1.78 is the model
separating quadruplex rows from non-quadruplex rows rather than binders from non-binders.
