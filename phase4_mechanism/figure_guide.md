# Phase 4 and 4b — the figures, in detail

A walk through each of the six panels: what is plotted, how every quantity on the axes was
computed, what the panel shows, and the questions a reader of the write-up is likely to raise
about it. Terms are defined where they first appear and the definitions hold for every later
panel. The numbers themselves are in [`results.md`](results.md) and
[`../phase4b_physics_interaction_model/results.md`](../phase4b_physics_interaction_model/results.md).

---

## Part 1 — terms and conventions used in every panel

**Hit and non-hit.** ROBIN screened each compound against each target on a small-molecule
microarray and recorded a binary call, so a hit is a compound the screen called a binder for
that one target. Every model in these phases ranks compounds by how likely they are to be a hit
on one named target, so the labels never cross targets.

**Base rate.** The fraction of the compounds in a cell that are hits, which is the probability
of drawing a hit at random from that cell. The base rate differs from cell to cell, being 0.3119
on CKIT, 0.3644 on KRAS, 0.3952 on TERRA and 0.0403 on the 1CSL control, so raw scores from
different cells cannot be compared directly.

**AUPRC.** The area under the precision–recall curve, which measures how well a ranking puts
hits near the top. The value depends on the base rate, because a cell with more hits scores
higher for the same quality of ranking.

**AUPRC ÷ base rate, also called lift.** The AUPRC divided by the base rate of the cell it was
measured on, which is the project's standard metric because it is comparable across cells with
different hit rates. A value of 1.0 means the ranking is no better than shuffling the compounds,
and the dashed red line on every panel marks that point.

**AUROC.** The area under the receiver operating characteristic curve, where 0.5 is no ranking at
all and 1.0 is perfect. The project's standing rule is that AUROC is never reported on its own and
always beside AUPRC with its base rate, because AUROC can look respectable while the top of the
list is mostly misses.

**Out-of-fold prediction.** Each compound is scored by a model that was never trained on it,
because the data is split into five parts and each part is predicted by a model fitted on the
other four. All reported numbers are out-of-fold.

**Murcko scaffold and GroupKFold(5).** A Murcko scaffold is what remains of a molecule once its
side chains are stripped and only the ring systems and the linkers between them are kept.
GroupKFold(5) puts every compound sharing a scaffold into the same fold, so a model is always
tested on chemistry it has not seen.

**Seeds and whiskers.** Every cell was fitted ten times with different random seeds, which
changes both the fold assignment and the model's own randomness. A bar is the mean over those ten
runs and the thin whisker spans the lowest and highest of them, so two bars whose whiskers
overlap are not distinguishable in this data.

**Pose.** Docking returns nine candidate placements of a ligand in the receptor, ordered by the
program's own score. These phases use only the geometry of the best-scoring placement, called the
top pose, and never the score attached to it.

**Region.** Every residue of every receptor carries one of terminal tetrad, internal tetrad,
loop, flank, groove or backbone, non-quadruplex, or cation. A tetrad is a layer of four guanines
held in a square by hydrogen bonds and a quadruplex is a stack of such layers, so the terminal
tetrads are the two exposed faces at the top and bottom of the stack while the internal tetrads
are the layers sandwiched between them. A loop connects one G-run to the next, a flank is the
unstructured sequence hanging off either end, and a cation is a potassium or similar ion sitting
in the channel down the middle of the stack. The labels come from ElTetrado 1.12.4.

**Core.** Terminal tetrads and internal tetrads together, which is the part of the structure the
project's original hypothesis expected binders to prefer.

### Questions a reader will ask about the conventions

**How does one number per compound turn into an AUROC or an AUPRC.** Each compound carries a
binary label and one continuous score, whether that score is a docking affinity, a single
descriptor or a model's output. Sorting the compounds by that score from best to worst produces a
ranking, and walking down the ranking while counting how many hits have been met gives a curve
whose area is the AUROC or the AUPRC. No threshold is ever chosen and no compound is ever
declared a binder, which is why these phases talk about rankers rather than classifiers and why
accuracy and F1 never appear. An affinity of −8.2 kcal/mol is therefore never interpreted as a
prediction about that one compound, since only its position relative to the other compounds
matters.

**Why heavy-atom count is the comparator everywhere.** Docking affinities and almost every
contact-based descriptor grow mechanically with molecule size, because a larger molecule makes
more contacts and buries more surface whatever it is binding to. A model can therefore look
informative while only measuring size, and the test that separates the two cases is whether plain
heavy-atom count reproduces the same ranking. Phase 3 found that atom count matches or beats the
docking score on every target, and Phase 4 carries the same comparator forward for the same
reason, so a structural term only counts as structural once its correlation with size is shown.

**Why lift rather than a raw AUPRC.** Four cells with base rates between 0.04 and 0.40 cannot be
compared on raw AUPRC, since a cell where two compounds in five are hits will score higher than
one where one in twenty-five is, at identical ranking quality. Dividing by the base rate puts
every cell on the same scale, where 1.0 is chance regardless of how common hits are in that cell.

**Why scaffold splitting rather than a random split.** A random split lets close analogues of the
same molecule sit in both the training and the test half, which lets a model succeed by
recognising chemistry it has already seen. Grouping by Murcko scaffold removes that route, and
Phase 2 measured the cost at 0.019 to 0.026 AUROC, so the scaffold split is harder without being
so hard that it hides real signal.

**Why the whiskers are a minimum and a maximum rather than a confidence interval.** The quantity
that varies between runs is which scaffolds landed in which fold, and that variation is not
normally distributed. Reporting the full span of ten runs makes no distributional assumption and
is deliberately less flattering than a standard error would be, since a standard error over ten
points would be roughly three times narrower and would imply a precision the experiment does not
have.

**Why poses are used when Phase 3 rejected docking.** Phase 3 tested two separate claims. The
scoring claim failed, because the affinity cannot rank these labels. The geometry claim partly
survived, because redocking put 47 of 48 top poses onto the deposited ligand's own region even
when the RMSD was poor. Phase 4 therefore uses where a pose sits and never what it scored, which
is the branch the Phase 3 prereg had written down in advance for exactly this outcome.

---

## Figure 1 — `panels/phase4_panel_ablation.png`

### Panel (a): each feature block on each docked cell

**What is on the axes.** The horizontal axis holds the five docked cells, labelled by target and
by the PDB entry of the structure used, and the vertical axis is AUPRC ÷ base rate measured on
that cell's own base rate. Within each cell there are six bars, one per feature block, with
whiskers spanning the ten seeds.

**What a cell is.** One combination of a target, one solved structure of that target, and one
scoring function. CKIT appears twice because two structures of the same construct exist, those
being 2O3M and 4WO2, and Phase 3 found that pose placement does not transfer between two
structures of one target, which is why both are carried rather than one being chosen.

**What the six feature blocks contain.**

- *Ligand only* holds ten or eleven countable properties of the compound alone, such as
  heavy-atom count, rotatable bonds and ring count, with no information about the target
  whatsoever. This is the bar every other bar has to beat in order to justify the structural work.
- *Core only* holds the contacts, hydrogen bonds and buried surface falling on terminal and
  internal tetrads.
- *Loop only* holds the same quantities restricted to loop residues.
- *Core plus loop* is the two together.
- *All structure* adds the remaining regions, the stacking overlap with the tetrad face, the
  cation terms and the pose-level totals.
- *Ligand plus structure* is everything at once.

**How the structural terms were computed.** A heavy-atom contact is any pair of non-hydrogen
atoms, one on the ligand and one on the receptor, within 4.0 Å of each other, with the counts
partitioned by the region of the receptor atom. A hydrogen bond requires a donor-to-acceptor
distance of 3.5 Å or less and a donor-hydrogen-acceptor angle of at least 130 degrees, and the
bonds are counted separately by region and by what the acceptor chemically is, which is either a
base, a ribose 2′-OH or a phosphate. Stacking overlap is the shared area between the plane of a
ligand aromatic ring and the plane of the terminal tetrad, computed by clipping one polygon
against the other. Buried surface is the solvent-accessible area the ligand loses on binding,
computed by the Shrake–Rupley method with a 92-point sphere and again split by region.

**The MYC slot.** MYC_Pu22 carries an empty hatched bar with a note, because no structure of
ROBIN's own MYC construct exists and 6YY4 is a close sequence variant rather than the construct
itself. Amendment 2 requires KRAS and MYC to appear by name in every phase's primary figure, so
the gap is shown and labelled rather than left out.

**What the panel shows.** No structural block pulls clear of the ligand-only block on any cell,
because the three cells where a structural block is nominally ahead all have overlapping seed
whiskers, so the apparent gaps are smaller than the variation between one random seed and another.

### Questions a reader will ask about panel (a)

**Why compare whole blocks instead of reading feature importances.** Feature importances are not
comparable between a gradient-boosted tree and a linear model, they are unstable across seeds, and
they describe the fitted model rather than the data. Holding out folds and measuring what a nested
block of features actually buys is a statement about the data, and nesting the blocks means the
difference between two bars has a single interpretation.

**Why two different models rather than one.** A gradient-boosted tree can represent interactions
and thresholds while an L2 logistic regression can only weight terms linearly, so agreement
between them indicates the conclusion is about the descriptors rather than about one model's
inductive bias. Both are reported, and they agree.

**Why the ligand-only block is allowed to see heavy-atom count at all.** The ligand block is the
null the structural work must beat, so making it as strong as honesty allows is the point. A
weaker comparator would manufacture a structural result.

**Why 1CSL is in the figure when it has only ten hits.** 1CSL is an actual ROBIN target that is
RNA and is not a quadruplex, so it tests whether these descriptors look informative on a receptor
with no tetrads at all. Its base rate of 0.0403 makes its seed range very wide, which is why it is
read as a control and is kept out of every headline number.

**Why the MYC bar is empty rather than filled with 6YY4.** Substituting a close sequence variant
and labelling it MYC would put a number in the table that does not describe the construct ROBIN
screened. The empty slot states the gap in the figure itself, where a reader will see it, rather
than in a footnote.

### Panel (b): the same blocks against scrambled region labels

**What the permutation is.** Each residue keeps its position and its chemistry and is given a
region label drawn at random from the labels present on that receptor, after which every
descriptor is recomputed from scratch and the whole model is refitted. The pose does not move,
the number of contacts does not change and the ligand is untouched, so the only thing destroyed
is the claim that a contact on a tetrad means something different from a contact on a loop. Five
independent draws were run, named perm1 to perm5.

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

### Questions a reader will ask about panel (b)

**Why permute the labels instead of simply deleting the region split.** Deleting the split would
change the number of columns and therefore the model's capacity, so any drop in performance could
be blamed on having fewer features. Permutation keeps the matrix the same shape, keeps every total
identical and keeps each column's correlation with molecule size intact, which leaves the meaning
of the labels as the only thing that changed. That makes it the tightest available control rather
than merely a convenient one.

**Why only five permutation draws.** Each draw requires recomputing every descriptor from the pose
files and refitting fifty models, so the cost is in hours rather than seconds. Five draws are
enough to show that the observed value falls inside the permuted range, which is the qualitative
claim being made, and no p-value is computed from five draws because five would not support one.

**How a scrambled model can beat the real one.** Nothing in the data distinguishes the two, so the
difference between them is noise, and noise is as likely to favour the scrambled draw as the real
one. The honest reading is that the two are indistinguishable rather than that scrambling helps,
and the CKIT 2O3M figure is quoted because it is the largest such excursion rather than because it
means scrambling is beneficial.

**Whether a negative result is simply a failed experiment.** The permutation changes the statement
from an absence of evidence into evidence of absence for this particular descriptor family, since
a real region effect would have had to survive it. A result of that kind constrains what the next
phase may build on, which a merely inconclusive result would not.

---

## Figure 2 — `panels/phase4_panel_geometry.png`

### Panel (a): hit occupancy against non-hit occupancy

**What one point is.** One receptor and one region, so the point for 3IBK and flank summarises
all 248 TERRA compounds docked into 3IBK. The horizontal position is the fraction of that
receptor's non-hits whose top pose sits in that region, the vertical position is the same fraction
among its hits, colour and marker shape both encode the region, and the dashed diagonal marks the
line where the two fractions are equal.

**What "sits in" means.** Each top pose is assigned to the single region holding the largest share
of its heavy-atom contacts, so a pose touching mostly loop residues counts once towards loop and
not at all towards anything else.

**Reading the panel.** A point on the diagonal means hits and non-hits occupy that region in
identical proportion, above means hits favour it and below means hits avoid it. The vertical
distance from the diagonal is the effect size, quoted in percentage points, where one percentage
point is one hundredth of the compound set rather than one percent of the value.

**What the panel shows.** Every point lies on or very near the diagonal, since the largest
deviation anywhere is the 3IBK flank at ten percentage points and the next is the 2O3M loop at
seven. Phase 3's Addendum C predicted a bound of ten percentage points and the data lands on it.
The 3IBK flank gap was checked against the obvious explanation, which is that the flank of 3IBK is
where its two channel potassiums sit, and the check came back negative, because 24.5 percent of
hits and 23.3 percent of non-hits have any cation contact at all.

### Questions a reader will ask about panel (a)

**Why fractions rather than counts.** The cells hold 218, 236 and 248 compounds with different
numbers of hits, so counts would be incomparable between receptors and between the two classes
within a receptor.

**Why each pose is assigned to one region rather than split across several.** Both were computed,
and the fractional version is in the term tables as the per-region contact counts that feed every
model in figure 1. The single-region assignment is used here because the question the panel asks
is where a ligand predominantly goes, and a stacked fractional version of the same plot is harder
to read without changing the answer.

**Why a ten-point gap counts as no difference.** The bound of ten percentage points was written
into Phase 3's addendum before these numbers existed, which makes it a pre-registered threshold
rather than one chosen to suit the result. The gap is also reported as the largest in the data
rather than being described as absent, so the claim is that nothing exceeds a small
pre-specified bound.

**Why the potassium check was necessary.** The 3IBK flank is physically where the channel ions
sit, so a difference there has an obvious alternative explanation that has nothing to do with
ligand preference. Testing that explanation directly and reporting the negative result is what
stops the single largest number in the panel from being over-read.

### Panel (b): every structural term against how much of it is ligand size

**What one point is.** One structural term on one cell, giving roughly 140 points. The horizontal
position is the absolute Spearman rank correlation between that term and the compound's
heavy-atom count, and the vertical position is the AUROC obtained by ranking every compound by
that term alone.

**Spearman rank correlation.** A measure of whether two quantities rise and fall together in rank
order, ranging from −1 to +1, with the absolute value taken here because a term that falls as size
rises is just as confounded as one that rises with it. A heavy atom is any atom other than
hydrogen, so heavy-atom count is a plain measure of how big a molecule is.

**Univariate AUROC.** The AUROC obtained from a single column used directly as the score, with no
model fitted, so 0.5 means that term alone orders the compounds no better than chance and a value
below 0.5 means it orders them backwards. AUROC rather than lift sits on this axis because 0.5 is
the natural no-information point for a single term, and the matching AUPRC and lift for every
point are in `tables/phase4_size_confound.csv` beside it.

**The orange diamonds.** Heavy-atom count itself, plotted at a correlation of exactly 1.0 by
definition, with one diamond per cell.

**What the panel shows.** The terms ranking best on their own cluster towards the right of the
plot, which is where the correlation with size is highest, so most of their apparent signal is
molecule size wearing a geometric name. On CKIT the best structural term correlates 0.88 with
heavy-atom count, although the exception is worth naming, because KRAS's best term is buried
fraction at AUROC 0.610, which is size-normalised by construction and correlates −0.61.

### Questions a reader will ask about panel (b)

**Why points below 0.5 are kept in the plot.** A term with an AUROC of 0.38 orders the compounds
backwards, which is as much a departure from no-information as 0.62 is, and removing the
below-0.5 half would make the cloud look systematically positive. Keeping both halves also shows
that the cloud is roughly centred on 0.5, which is the honest summary.

**Why this panel uses AUROC when the project's rule says AUROC never travels alone.** The rule
exists so that a headline number is never quoted without its base rate, and nothing in this panel
is a headline number, since each point is a one-column diagnostic rather than a model. The AUPRC
and the lift for every point are in the CSV named under the panel, and the panel's axis is AUROC
because 0.5 is a fixed reference that does not move between cells while a lift of 1.0 requires
knowing which cell a point came from.

**Why buried fraction is treated differently from the other terms.** Buried fraction is the buried
surface divided by the ligand's own total surface, so the size term cancels in the ratio by
construction rather than by accident. Its negative correlation with size confirms that, which is
why it is the one term named as worth a second look while the rest are described as size.

**Whether picking the best term after looking at 140 of them is a fair thing to report.** It is
not a fair thing to report as a finding, which is why the write-up labels it as a hypothesis
generated after the fact. The panel shows the whole cloud rather than the winners, so a reader can
see how many terms were examined.

---

## Figure 3 — `../phase4b_physics_interaction_model/panels/phase4b_panel_rungs.png`

### Panel (a): the four rungs, cross-validated and held out by target

**What a rung is.** A pre-registered ladder in which each step adds exactly one thing to the
model, so that any change in performance can be attributed to that one thing. The rungs were
written down before any of them was fitted.

- *P1, named terms.* The 45 interpretable physics terms, pooled across the three targets that have
  one structure each, giving 702 rows and 252 positives at a base rate of 0.3590. A row is one
  ligand paired with one target, and the target enters only through the region tags on its own
  contacts, which is why this is not a cross-attention model and no such model was built.
- *P2, regions scrambled.* The same 45 terms with region labels permuted, exactly as in figure 1
  panel (b), carried into the pooled setting.
- *P3, frozen ECFP4.* An extended-connectivity fingerprint of radius 2, which encodes each atom
  together with the atoms within two bonds of it as a fixed-length bit vector, computed from the
  ligand alone and never updated during training, which is what "frozen" means. This rung sees no
  target information of any kind. It stands in for Uni-Mol, a pretrained three-dimensional
  molecular encoder whose weights are served from hosts this container cannot reach, and the
  prereg named ECFP4 as the fallback in advance, so every output row carries the substitution in
  its name.
- *P4, named terms plus a learned residual.* The 45 named terms with the fingerprint alongside,
  which tests whether the named physics contributes anything once a learned representation is
  present.
- *Thick.* P1 with a one-hot code for the target added, meaning one extra column per target
  holding 1 for rows of that target and 0 elsewhere, which at minimum hands the model each
  target's base rate.

**The two bars.** The blue bar is scaffold GroupKFold(5) over all three targets pooled, and the
hatched grey bar is leave-one-target-out, which trains on two targets and predicts the third, so it
measures whether anything learned on one quadruplex carries over to another. Its whisker spans the
three held-out targets rather than seeds.

**What the panel shows.** The frozen fingerprint that cannot see the target reaches 1.401 under
cross-validation and between 1.68 and 1.93 held out, while the 45 named physics terms sit at 1.069
with held-out values at their own base rates, so the compound's chemistry carries the signal and
the modelled interaction does not. The scrambled rung at 1.129 is above the real one, the thick
model matches the thin one to four decimal places, and P4 at 1.359 sits below P3, which means
adding the named terms to the fingerprint makes the model slightly worse.

### Questions a reader will ask about panel (a)

**How leave-one-target-out can score higher than cross-validation.** The two numbers are measured
on different data and answer different questions. The pooled cross-validated task mixes three
assays with three different base rates into one evaluation set, so a model must rank across that
mixture, whereas each held-out evaluation is a single clean target. A ligand-only model such as P3
is therefore in an easier position when held out, and the comparison that matters is between rungs
within a column rather than between the two columns.

**Why the thick model is identical to the thin one rather than merely similar.** Under
leave-one-target-out the held-out target's one-hot column takes the same value for every row being
predicted, so it is a constant, and a tree can gain nothing by splitting on a constant. The two
models therefore produce the same predictions exactly, which is why the figures agree to four
decimal places rather than approximately. The prereg had predicted the thick model would win, and
that prediction is reported as contradicted.

**Whether a fingerprint standing in for Uni-Mol invalidates the comparison.** The rung exists to
answer whether a ligand-only representation can beat the named physics terms, and a fingerprint
answers that question on its own terms, since it is ligand-only by construction. What the
substitution costs is any claim about Uni-Mol specifically, so the write-up never makes one and
the output rows name the substitution so that it travels with the number.

**Why a model that ignores the target is allowed to compete at all.** Beating a target-blind model
is the minimum any interaction model has to do, because a representation of a ligand and a target
together that cannot outperform the ligand alone is not adding information about the target. P3 is
therefore a control rather than a proposal, and its winning is the finding.

**Why pooling three targets is legitimate when the targets differ.** Pooling is what makes the
question a single-model question rather than three separate ones, and the control in panel (b)
exists precisely because pooling creates a route for a model to succeed by learning which assay a
row came from. The two have to be read together.

### Panel (b): the 2′-OH ablation, with the receptor-identity control

**What the 2′-OH is.** The hydroxyl group on the 2′ carbon of the ribose sugar, which RNA has and
DNA does not, making it the single chemical difference between an RNA quadruplex and a DNA one.
Amendment 2 made this the pre-registered test of the project's fold-axis backbone confound, which
exists because all 21 non-quadruplex ROBIN targets are RNA, so a model asked to recognise a DNA
quadruplex could succeed simply by learning to prefer DNA.

**What the ablation is.** Every term involving the 2′-OH, meaning both the hydrogen bonds to it
and the contacts with the ribose, is deleted and the model is refitted on what remains. The blue
bar is the model with those terms and the hatched grey bar is the same model without them.

**The four read-outs, each with its base rate printed on the axis.**

- *Pooled hit task*, 950 rows at base 0.2758, which asks whether a compound is a hit, pooling four
  cells.
- *Is the target RNA?*, 950 rows at base 0.5221, which asks the model to say which backbone the
  receptor has and is the direct test of the confound.
- *Within RNA, both cells*, 496 rows at base 0.2177, restricted to the two RNA receptors, which are
  the 3IBK quadruplex and the 1CSL non-quadruplex control.
- *Within the RNA quadruplex alone*, 248 rows at base 0.3952, restricted to 3IBK.

**The dotted orange line.** A control added after the rungs were fitted and labelled post hoc
wherever it is quoted, in which the model is given nothing except a one-hot code for which
receptor each row came from, with no chemistry and no geometry at all. It reaches 1.282 on the
pooled task against the full named-term model's 1.394, so a lookup table of per-receptor hit rates
recovers most of the pooled result. The line is drawn only across the pooled row because that is
the only read-out it was computed on.

**What the panel shows.** No read-out moves when the 2′-OH terms are removed, and the backbone
read-out is a perfect AUROC of 1.000 with them and without them, which means the remaining terms
identify the backbone through everything else that differs between an RNA and a DNA receptor. The
ablation therefore shows that the confound is not carried by the sugar terms specifically rather
than showing that the confound is absent, and the prereg named that collinearity limit in advance.
The two lower rows make the same point from another direction, since the model is at its base rate
within the RNA quadruplex alone at 1.04 and only reaches 1.78 once the non-quadruplex RNA cell
joins the pool.

### Questions a reader will ask about panel (b)

**How an AUROC of exactly 1.000 can be legitimate.** The backbone read-out asks which backbone a
receptor has, and every row of a given receptor carries the same answer, so the question is
whether the descriptors identify the receptor rather than whether they predict anything about a
compound. A perfect score is the expected outcome and is the point of the read-out, since it
demonstrates that backbone identity is fully recoverable from the remaining terms and therefore
that the ablation cannot isolate the sugar. Reading it as a predictive success would be a
misreading, which is why the panel places it beside the three read-outs that are predictive.

**Why removing features sometimes improves a number slightly.** Fewer columns means slightly less
opportunity to overfit, and the changes here are in the third decimal place, which is well inside
the seed spread. The correct reading of 1.3942 against 1.3952 is that nothing happened.

**Why the receptor-identity control is placed on only one row.** It was computed on the pooled hit
task alone, so drawing it across the whole panel would imply it applies to read-outs it was never
measured on. Restricting the line to its own row keeps the figure true of every row it crosses.

**Whether a control added after the fact can be trusted.** It is labelled post hoc everywhere it
appears, and the direction of the risk is stated, since a post-hoc control added in a phase whose
convenient answer was a strong pooled number cuts against that number rather than supporting it.
The project's standing practice is to record such additions in a dated note on the prereg rather
than to fold them in silently.

**Why the confound is described as still open when the ablation was pre-registered and clean.** A
pre-registered test that returns a null answers only the question it asked, which was whether the
sugar terms carry the backbone signal. The broader confound remains because the other terms
recover the backbone perfectly, and the remedy named in the write-up is the backbone-matched fold
task already fitted in Phase 2 rather than anything in this phase.
