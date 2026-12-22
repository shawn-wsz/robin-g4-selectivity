# The model for the revised Phase 4, and what can be adapted rather than built

Written 2026-12-22 as part of the Phase 2 to 4 re-run plan. Read
[`diagnosis_and_plan.md`](diagnosis_and_plan.md) first: the three measured causes it names are what
this design answers.

Provenance tags as in the repository's rules. Published work is **[INHERITED]**; a paper cited
without a full read is marked at the citation.

---

## 1. What "more capable than the 45 named terms" can honestly mean

Phase 4b's ladder rules out the obvious reading. Adding capacity over the same features gave P4 at
lift 1.359, below the frozen ligand fingerprint's 1.401 and barely above the learned
representation it was supposed to improve on [VERIFIED, `../phase4b_physics_interaction_model/results.md`].
A bigger model on 45 extensive, region-pooled terms reproduces the ligand-only control under a
heavier name, and on 702 pooled rows with 252 positives there is no capacity argument that
survives leave-one-target-out.

Capability can only be added in three places, and all three change what the model is shown rather
than how much it can fit.

**Finer features.** Four region sums per interaction class discard atom-type resolution, and
§8b measured that the four sums are close to a receptor-fixed split of one size-driven total. An
atom-pair-resolved representation holds information the pooling destroyed, and each of its
features is still a sentence a judge can be told.

**Better geometry.** Covered by Phase 3's ensemble arm. The published comparison says this is
worth more than anything downstream of it: on HIV-1 TAR, affinity correlation ran at R = 0.13 for a
single apo structure, 0.39 for twenty naive molecular-dynamics snapshots and 0.66 for a
twenty-member ensemble selected against residual dipolar couplings, against 0.71 for the known
bound structure ([Stelzer 2011](https://doi.org/10.1038/nchembio.596)) [INHERITED].

**A model class whose non-linearities are readable.** The P1 rung used L2 logistic regression and a
small gradient-boosting machine, which are the two ends of a spectrum with nothing useful in
between: the first cannot fit a threshold or an optimum in a distance term, and the second fits
them invisibly.

---

## 2. The proposed model, in three layers

### Layer 1 — features: atom-pair interaction fingerprints, intensive, region-free

ProLIF over all retained poses of all ensemble members, at full atom-type resolution rather than
pooled into regions: ligand atom type crossed with nucleotide atom type crossed with interaction
class, covering π-stacking, hydrogen bonds, cation–π with distance to the K⁺ channel axis, and
hydrophobic contact ([Bouysset 2021](https://doi.org/10.1186/s13321-021-00548-6)) (not read in
full). This is the engine the project already specified in §5b of the session context, used at the
resolution it was built for.

Two normalisations are applied before anything is fitted, each answering one diagnosed cause.
Counts are divided by ligand heavy atoms, which removes Cause A at the feature level rather than by
regressing size out afterwards. Features are then standardised within receptor, which removes
Cause B by making the receptor's own distribution the origin, and which is what turns the
receptor-one-hot control into a real test instead of a formality.

### Layer 2 — a knowledge-based prior, as features rather than as a verdict

Distance-binned atom-pair potentials derived from known nucleic-acid–ligand complexes are the
field's actual physics-informed object, and three exist for exactly this setting:
DrugScoreRNA ([Pfeffer 2007](https://doi.org/10.1021/ci700134p)) (not read in full), ITScore-NL,
which extends the iterative-potential construction to both DNA and RNA
([Feng 2020](https://doi.org/10.1021/acs.jcim.0c00974)) (not read in full), and LigandRNA
([Philips 2013](https://doi.org/10.1261/rna.039834.113)) (not read in full), with
RLDOCKScore the most recent addition ([Zhou 2025](https://doi.org/10.1021/acs.jctc.5c00981)) (not
read in full).

Each term of such a potential is one observed-over-expected log-odds for one atom-pair type at one
distance, so the family is both physical and legible, and it is **per-pair, which is to say
intensive** — the property the 45 named terms lacked. The adaptation is to supply pair-type
occupancy as features and let the model learn their weights on this data, rather than to derive a
new potential, because 702 rows cannot support deriving one and the published potentials were
fitted on orders of magnitude more complexes.

The honest limit is that none of these potentials was parameterised on quadruplexes, where a
tetrad is not a Watson–Crick pair and the stacking geometry is four-fold rather than two-fold.
Their atom types still apply; their reference-state statistics may not. That is stated as a
limitation rather than tested, because testing it would need a quadruplex–ligand complex set that
does not exist.

### Layer 3 — the model class: an explainable boosting machine

A generalised additive model of per-feature shape functions plus a bounded number of automatically
detected pairwise interactions, fitted by gradient boosting restricted to one feature at a time in
round-robin order at a low learning rate, which is the GA²M construction
([Lou 2013](https://doi.org/10.1145/2487575.2487579)) (not read in full) as implemented in
InterpretML ([Nori 2019](https://doi.org/10.48550/arXiv.1909.09223)) [INHERITED].

Three properties make it the right class here. Each term is a plotted curve rather than a
coefficient or an attribution score, which is what the frame plan's panel 7 has always wanted and
what a judge can interrogate directly by asking what the model says about hydrogen-bond distance.
The round-robin cycling at a low learning rate is reported to reduce the effect of collinearity,
which matters on features that are all contact counts of one molecule. And the published
comparison shows it holding up on small tables: on a 303-row, 13-feature set it reached AUROC 0.916
against 0.864 for LightGBM, 0.890 for random forest and 0.895 for logistic regression
([Nori 2019](https://doi.org/10.48550/arXiv.1909.09223)) [INHERITED], which is the regime this
project is in. Those are defaults on one small table with no variance reported, so they are read as
an indication that the class does not collapse at small n rather than as a performance claim.

It also fits in seconds on 702 rows, so it costs nothing to add beside the existing P1 models, and
the comparison between a logistic regression, an explainable boosting machine and an unconstrained
gradient-boosting machine on identical features becomes a reportable measurement of how much of the
signal is non-linear.

---

## 3. What exists in other contexts, and what of it transfers

### The closest adaptable system is RNAmigos2, and part of it must not be adapted

RNAmigos2 is structure-based RNA virtual screening built on a graph of the binding site in which
nodes are nucleotides carrying a language-model embedding and edges are base pairs classified by
Leontis–Westhof geometry, with two decoders: a compatibility classifier separating a site's native
ligand from decoys, trained on experimental complexes, and a regressor on rDock's inter-atomic
docking term. It was trained on 1,740 binding sites covering 264 unique ligands, reaches mean
AUROC 0.972 on its own test set against rDock's 0.959, and runs roughly four orders of magnitude
faster than docking ([Carvajal-Patiño 2025](https://doi.org/10.1038/s41467-025-57852-0))
[INHERITED].

Three things transfer and one does not.

The **target-shuffle control transfers, and is the strongest external support this project has for
its own design.** Those authors shuffled which site each compound was scored against and reported
the compatibility head losing 41.7 AUROC points, rDock 7.8 and the docking-score regressor 2.0.
That is the same experiment as this project's receptor one-hot and the published target-swapping
re-benchmark of GerNA-Bind, run by the field's own leading structure-based method on itself.

The **external yardstick transfers.** RNAmigos2 was validated on ROBIN itself, on four riboswitch
pockets, reaching AUROC up to 0.66 and enrichment factors up to 5.09. This project's ligand-only
ECFP4 reaches AUROC 0.674 on its fold task [VERIFIED], so a state-of-the-art structure-based RNA
method performs at about the level this project's ligand-only baseline does on the same screen.
That sentence is defensible on a board and it reframes the project's modest numbers as the
screen's ceiling rather than the project's shortfall.

The **stated limitation transfers.** Those authors list unmodelled binding-site flexibility as a
limitation of their method, which is independent evidence that Cause C is the field's open problem
and not this project's oversight.

What does **not** transfer is the docking-score regressor. It is trained on rDock's inter-atomic
term, and Phase 3's re-run measured that rDock cannot rank ROBIN's quadruplex labels on four of
five gate cells, with the decoy receptor winning on three of five pairs [VERIFIED]. Training a
surrogate on a signal this project has already measured to be uninformative on its own targets is
the one adaptation its own data forbids. Separately, RNAmigos2 was never tested on a quadruplex,
and its graph is built from base-pair geometry, so representing a tetrad would need real work
rather than a configuration change.

### The critique literature is the project's ally, not its competition

A re-benchmark of six machine-learning scoring functions retrained on PDBBind found that
bias-only baselines match or beat them: ligand descriptors alone reached Pearson R = 0.76 on
CASF-2016 and pocket amino-acid counts alone 0.75, against 0.82 for RFScore and 0.82 for
OnionNet-2, with the concatenation of both biases at 0.85 and the highest of all. Correlation with
measured affinity survived docking into the wrong protein and poses displaced by 25 to 30 Å, and
most of the functions were insensitive to severe steric clashes. The recommendation is that
bias-only baselines be reported as the yardstick a new model has to clear
([Durant 2023](https://doi.org/10.1101/2023.10.30.564251)) [INHERITED]. The dataset-bias case is
made from other directions by [Kanakala 2023](https://doi.org/10.1021/acsomega.2c06781) (not read
in full) and [Graber 2025](https://doi.org/10.1038/s42256-025-01124-5) (not read in full).

This project independently computed the equivalent control and found receptor identity alone
recovering lift 1.2817 of the full 45-term model's 1.394 [VERIFIED, post hoc], so the right move is
to cite this literature as the reason that control is the correct one and to adopt its naming. The
project's position is then that it ran the field's recommended diagnostic on its own model and
reported the answer, which is a stronger claim than a higher number would have been.

### Nothing published does quadruplex-versus-quadruplex, and one standing question closes

G4-QuadScreen predicts G-quadruplex interaction, stabilisation, selectivity and cytotoxicity with
multi-task linear-discriminant and random-forest models over PaDEL descriptors, trained on G4LDB
data across hTel, cMYC, KRAS, cKIT1 and cKIT2 ([Bhat-Ambure 2023](https://doi.org/10.3390/cancers15153817))
[INHERITED]. **Its selectivity endpoint is quadruplex over duplex DNA**: the framing throughout is
selectivity over duplex, and the experimental comparator is the ds26 duplex. Target sequence and
oncogene enter as model inputs, so one model covers several quadruplexes, although that is
multi-target coverage rather than a label for preference between quadruplexes.

That answers the frame plan's standing open question, and the answer should be written into the
Phase A method table: **no published quadruplex method has a between-quadruplex selectivity
endpoint**, which is the narrow claim the project has always rested on. It also carries a
methodological warning worth stating beside it, since feeding target sequence in as a descriptor is
the construction this project's own receptor-one-hot control shows can present itself as
recognition.

The other quadruplex comparator, AGAPE, predicts binding affinity rather than between-target
preference ([D'Anna 2024](https://doi.org/10.1101/2024.11.14.623389)) (not read in full, preprint).

### The RNA-specific deep models remain out of domain, and that has not changed

GerNA-Bind ([Xia 2025](https://doi.org/10.1101/2025.02.15.638393)) (not read in full, preprint) and
SMRTnet ([Fei 2026](https://doi.org/10.1038/s41587-025-02942-z)) (not read in full) are both
RNA-specific, so the eight DNA quadruplexes sit outside their training domain, and the published
re-benchmark that swapped targets between compound pairs reports GerNA-Bind's AUROC falling from
0.967 to 0.728 ([arXiv 2512.15645](https://doi.org/10.48550/arXiv.2512.15645)) (not read in full).
Adopting either architecture would mean adopting the failure mode the project was positioned
against, on 702 rows and four targets, and the session context's standing rule that no architecture
is copied already rules it out. They stay Phase A comparators.

---

## 4. What this adds up to

Nothing in the design is built from scratch. The interaction engine is ProLIF, the physics is the
published nucleic-acid pair-potential family supplied as features, the model class is InterpretML's
explainable boosting machine, the region partition is deleted under the Phase 4b prereg, the
geometry comes from receptor ensembles on the published precedent, and the controls are the ones
the field's own critique literature recommends. The two genuinely new things are the within-receptor
standardisation, which exists to make the receptor-identity control honest, and the requirement
that the decisive threshold be met under leave-one-target-out rather than cross-validation.

The claim the design can support, if T4.1 holds, is that atom-pair-resolved intensive interaction
terms carry fold selectivity that pooled region terms did not, with per-term curves saying which
contacts and at what distance. The claim it cannot support in any configuration is where on the
quadruplex a compound binds, because §6 of the plan bounds that from the labels.
