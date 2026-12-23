# Generating quadruplex structures, and proving they can be trusted

Written 2026-12-22 for the decoy-receptor benchmark in plan v5 §2, which needs receptors for
targets that have no solved structure. Nothing here has been run. The acceptance criterion in
§3 is a draft for pre-registration, to be fixed in writing before any generated structure is
docked.

---

## 1. What to generate structures with

### Deep-learning co-folding models are the wrong instrument

The methods that would be the obvious choice are the ones that measurably fail on this exact
class of target. Ten structure predictors, AlphaFold3, Boltz-1, Chai-1, HelixFold3, NuFold,
RhoFold+, RoseTTAFoldNA, trRosettaRNA, DRfold and DeepFoldRNA, were run on 79 monomeric RNAs
and 158 complexes released after each method's training cutoff, with near-duplicates removed by
sequence and structure similarity, and **small G-quadruplexes ranked among the worst-predicted
folds in the set**; the authors conclude that these methods "recognize recurring motifs rather
than generalize to novel RNA folds" ([Ludaic & Elofsson 2026](https://doi.org/10.1093/nar/gkag813)).
Accuracy fell from the easy to the hard similarity stratum on every method and every metric,
and fewer than a third of all models were highly accurate.

A second consideration points the same way on this project's hardware. The local RTX 5080 is
Blackwell `sm_120` and needs CUDA 12.8 builds that are not installed, so every co-folding model
is also the part of the stack that cannot run tonight. Both the scientific and the practical
argument select against them, which is a comfortable position to be in.

### Knowledge-based builders, which need no GPU

Two are worth the time, and both construct a quadruplex from an explicit topology rather than
inferring one.

**3D-NuS-Qplex** builds energy-minimised DNA and RNA quadruplex models from a selected motif
template, covering monomers, dimers, trimers and tetramers, with optional overhangs and
non-G-quartet residues, and its documentation gives a library of roughly 200 motifs with a
larger count quoted elsewhere on the site
([Rathinavelan & Sundaresan 2026](https://doi.org/10.1093/bib/bbag252)) (not read in full).
It is a web service that deletes stored models after a month, so it suits fifteen targets
prepared deliberately and does not suit a scripted batch.

**G4Composer**, with its command-line sibling `quadro`, is topology-guided build-up from the
RNApolis group, the same group whose ElTetrado this project already depends on
([Zok et al. 2020](https://doi.org/10.1186/s12859-020-3385-1)). It assembles ideal tetrads,
stacks them by signed rise and twist, builds the molecule residue by residue in torsion space,
refines in Cartesian space, and builds the mirror image on every run so that handedness is
decided by energy rather than assumed. The local tool carries a hard blocker: it needs
**CYANA 2.1, a commercial licence**, which is the same trap as the licence-gated DSSR that
Phase 4 already worked around. The free web G4Composer runs the same stack server-side and is
the usable route unless a CYANA licence is already available.

### The parallel-default claim is not yet a published result

A benchmark titled "Co-folding models default to parallel G-quadruplexes" exists as archived
data and code, released 17 December 2026 and marked as submitted to *NAR Genomics and
Bioinformatics* ([Gray & Bochman, data and code](https://doi.org/10.5281/zenodo.25341626))
(not read in full). The archive links no article DOI, PubMed indexes nothing, and its repository
could not be read here, so the claim in the title is an unpublished assertion rather than
evidence. It should not be cited in the write-up. It does, however, name precisely the failure
mode that §3's topology gate is built to catch, which is the right way to use it.

## 2. Assigning topology without trusting a predictor

The builders above need to be told which of the eight topologies to construct, and that
question has a published, rule-based answer that needs no model at all. From 353 intramolecular
quadruplex structures in the PDB, reduced to 218 non-redundant sequences and classified with
ASC-G4, loop lengths determine topology with few exceptions
([Granzhan & Mouawad 2026](https://doi.org/10.1093/nar/gkag435)). Two loops of one nucleotide
give a parallel fold whatever the third loop does, and the four counterexamples all carry
modified guanines forcing *syn* configurations. With the first and third loops at two
nucleotides, the middle loop decides: one or two nucleotides gives parallel, two or three gives
antiparallel-chair, and four or five gives antiparallel-basket. Diagonal loops need at least
four nucleotides and only three of the eight topologies can host one.

This matters because **Phase 4x already computed the tract and loop structure of all fifteen
constructs**, so the expected topology of every target follows from a table the project holds,
and any generated structure can be checked against it independently of whatever produced it.

Two caveats travel with the rules. They were derived from solved structures, with
NMR-unconfirmed sequences deliberately excluded, so applying them to an unsolved sequence is an
extrapolation rather than a measurement. And the paper reports that non-parallel RNA
quadruplexes are overwhelmingly two-tetrad, 28 of 34 in its set, usually stabilised by a duplex
or by dimerisation, which lands directly on this project's primary RNA stratum and on the
Phase 4x finding that TERRA is at least bimolecular.

## 3. The acceptance criterion, drafted for pre-registration

### Why the reference set has to be widened

Every experimental quadruplex structure this project holds, across CKIT, KRAS, TERRA and NRAS,
is of the parallel class. A generator that emitted parallel folds unconditionally would
therefore score perfectly on the project's own structures and still be untrustworthy in
general. **The validation set must include non-parallel references drawn from the PDB**, which
ONQUADRO indexes ([Zok et al. 2021](https://doi.org/10.1093/nar/gkab1118)), or the topology gate
has no power to fail and the exercise measures nothing.

The same fact cuts the other way and is worth stating plainly, because it is favourable: the
loop-length rules predict that most of this project's fifteen targets are parallel, which is
the topology every builder handles best, so generated receptors are more defensible for this
target set than they would be for a telomere-heavy one.

### Three gates, each declared before the first build

Models are generated from sequence alone, blind to the deposited coordinates of the reference.

**Gate 1, topology, categorical and primary.** The generated model's topology, classified by
the project's existing ElTetrado, must match the deposited structure's topology for every
reference, reported as a fraction correct and broken out by topology class. The non-parallel
references carry this gate; a pass driven only by parallel references does not count.

**Gate 2, core geometry, continuous.** Heavy-atom RMSD over the tetrad core, G residues only
with loops excluded, since loops are the part no method predicts well. The threshold is
declared in advance rather than read off the results, and a value near 2.0 to 2.5 Å on the core
is defensible for a knowledge-based build.

**Gate 3, docking invariance, the one the benchmark actually rests on.** Re-run an existing
rDock cell against the *generated* model of a target whose *experimental* structure was already
docked, and require the AUROC to land within that cell's own confidence width, about 0.15, of
the experimental run. This is the only gate that tests the property the decoy benchmark
depends on, namely that swapping a model in for an experimental receptor does not by itself
move the score. CKIT and KRAS qualify immediately and TERRA gives a third.

### Declared failure branches

If Gate 1 fails on the non-parallel references, generated receptors do not enter the benchmark
as real receptors at all. They may still enter as an additional decoy class, which costs
nothing and is informative. If Gate 3 fails while 1 and 2 pass, the benchmark reports
experimental receptors only and the generated arm becomes a stated limitation rather than a
silent ingredient.

Whatever passes, real and generated receptors stay separate strata on every panel, and Phase 3's
standing E-grade rule continues to apply, so no predicted-structure score becomes a headline
number.

### Why a wrong model damages this benchmark less than it looks

The benchmark's claim is that structure-based scoring cannot distinguish real quadruplex
receptors from decoys. A generated receptor that behaves like a decoy is consistent with that
claim rather than a confound. The confound bites in one direction only, where a generated
receptor loses to a decoy because the model is wrong rather than because scoring is blind, and
Gate 3 is what separates those two readings.

---

Coverage: the repository behind the unpublished parallel-default benchmark was rate-limited on
two attempts by the fetch service rather than refused by the site, so its models, metrics and
results are unread and only its archive record and title are reported above. The two *Nucleic
Acids Research* papers were read through PubMed Central's full-text pages as a tool's account
rather than as publisher text, so an exact number should be checked in the paper before reuse,
and the Granzhan page was truncated at roughly 100,000 of 119,000 characters.

Free in PubMed Central: [Ludaic & Elofsson 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13501138/),
[Granzhan & Mouawad 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13183678/).
