# Plan v5 — organised by dependency, not by calendar

Supersedes `plan_v4.md`. No schedule, no headcount. Ordered by what blocks what, and by what can
run unattended.

One distinction governs everything below. **Items cut for time are back. Items cut for validity
are not, at any amount of compute**, because the failures are in what the instrument and the
labels can support, not in how finely they were sampled. §7 keeps that list with its causes.

Not read when this was written: `chemistry_workstream.md`, `local_run.md`.

---

## 0. The question that reorders the project

**The ΔZ refit.** Everything else is scoped by its answer, and it needs no compute at all.

`[VERIFIED]` ROBIN ships a continuous Z — 36 `_Z_final` columns over 24,572 rows, 337,458
quadruplex measurements, 13,000–15,600 distinct values per target. Every phase so far trained on a
binary threshold applied to it. Within-fold is currently a discordant-pair binary leaving 94–222
compounds per RNA–RNA pair `[VERIFIED]`; on the Z scale the target becomes ΔZ over every compound
screened against both members, which is thousands per pair.

Fold axis as a ranking target on `_Z_final`; within-fold as ΔZ. Binary fit kept alongside so the
comparison is visible. **Pre-registered threshold: ΔZ must beat the binary by more than the seed
spread.** Failure branch is that thresholding cost nothing and the binary stands — which is itself
reportable, and converts the 0.522 bound from a possible artefact into a measurement.

**If it opens**, the project's headline becomes *selectivity between individual quadruplexes is
predictable, and it was hidden by the field's own thresholding convention*. That is the largest
claim available here, and the only experiment that can produce it costs nothing.

## 1. The spine — needs no compute, must exist regardless

**The licence.** `[VERIFIED]` 207 named RDKit descriptors match ECFP4 on the backbone-matched
primary fold task: 0.6653 (seeds 0.6358–0.6837) against 0.6744 (0.6595–0.6896), a 0.009 difference
inside overlapping seed ranges. On the larger declared variant the fingerprint is genuinely ahead
at lift 3.486 against 2.607, and both are reported. State this *before* the model — it is what
makes "a model you can read" a result rather than a concession.

**The fold model.** The descriptor block refit as an explainable boosting machine, so there is one
curve per named property rather than a coefficient or an attribution bar. Intensive shape and
planarity terms added, with heavy-atom count as the floor they must clear. Fit on the 19,035-row
variant, checked on the 438-row backbone-matched primary.

**Ligand-only is correct here, for a reason.** The fold label is "the target is a quadruplex rather
than another structured RNA." Any target feature strong enough to help — tetrad count first — is
the label restated through the target side. `[VERIFIED]` The leak that creates was measured at
1.2817 of a 1.394 pooled result in the earlier pair model. Target features belong on the
within-fold axis and nowhere else.

**The controls.** Receptor one-hot, size-only, leave-one-target-out, permutation null. Reported as
retention percentages. These are not optional and they are not background work.

**The counterfactual planarity probe.** Matched variants that break planarity at constant
heavy-atom count, scored by the fitted model to test whether its planarity curve responds in the
direction the mechanism claims. Run in both directions, not only breaking hits. Every variant
checked against the 0.4 Tanimoto applicability gate before its prediction is read. Written up as a
probe of the model, not as evidence about reality.

## 2. Background compute — runs unattended, none of it blocks the spine

**Run GerNA-Bind and SMRTnet yourselves.** Each turned into a preference predictor by scoring both
members of a pair and taking the difference, both reported under target swap. Reproducing the swap
collapse on your own data is worth more than citing `[INHERITED]` 0.967 → 0.728 ± 0.037. The
comparison is clean on the six RNA quadruplexes only — these methods are RNA-specific, which is
itself a coverage finding for the nine DNA targets.

**The decoy-receptor benchmark.** `[VERIFIED]` A non-quadruplex decoy receptor beat the real one on
three of five rDock pairs. Run it systematically: N decoy receptors against all 15 real targets on
the same compound set, reporting how often the decoy wins and by how much. This converts the
docking failure from a limitation into a measured statement — *structure-based scoring functions
cannot distinguish G-quadruplex receptors from decoys on this task* — and it is the same class of
analysis as `[INHERITED]` Durant 2023, where ligand-only and protein-only bias baselines matched or
beat six retrained scoring functions on CASF-2016. This is the best use of heavy compute in the
plan, because it is the one place where more sampling makes a negative result *stronger*.

**The capacity control.** A large pretrained encoder — frozen Uni-Mol, or a ChemBERTa-class model —
fit on the same splits. `[VERIFIED]` ECFP4, 207 descriptors and a 31.8k-parameter graph network
already land within 0.02 AUROC of one another, which is a signal ceiling rather than a capacity
ceiling. Adding a pretrained model makes that four representations including a large one, and
turns "you didn't try a big model" from an objection into a panel.

**GFN2-xTB electronic descriptors**, for the quantities governing π-stacking. A declared bet with
its own threshold, because `[VERIFIED]` the existing 12-term 3D geometry block underperformed the
2D descriptors at 0.597 against 0.6653. Electronic structure is a genuinely different information
class from geometry or topology, which is why it is a bet rather than a dead item.

**Pair potentials as features** — DrugScoreRNA, ITScore-NL. Distance-binned log-odds, intensive by
construction, which is what the 45 extensive terms lacked. Both papers were unreadable in the
earlier search, so implementation risk is the constraint rather than compute. They enter as
features only; no re-derivation.

**Replication at scale.** Fifty seeds rather than ten, several scaffold-split realisations, nested
cross-validation for any tuned hyperparameter. Pure rigour, zero risk, and it answers "did you tune
on the test set" before it is asked.

**One flexible-receptor re-dock** on the single cell that passed, as a stated limitation on the
rigid-receptor choice. `[INHERITED]` Stelzer's TAR series — 0.13 single apo, 0.39 naive MD
snapshots, 0.66 NMR-restrained, 0.71 bound — bounds what an unrestrained ensemble can buy, and
those gains were measured on a system whose baseline was positive rather than inverted.

## 3. Conditional on §0 opening — the within-fold model

Ligand terms crossed with a **thin physical target representation**: tetrad count, loop type and
length, strand orientation, groove width, G-run spacing. Ten to fifteen dimensions.

**Loop length and base composition read straight off the fifteen sequences**, so this needs no
structures, no docking and no coverage gate. DSSR and ElTetrado topology layer on only where
deposited structures already exist.

Thin on purpose: fifteen targets means a high-dimensional target embedding gets fifteen vectors to
memorise and maps each to its base rate. Leave-one-target-out is what detects that, and it is run
before any number is quoted. Report per-target held-out performance, never a pooled figure.

With compute free, also run the thick-target comparison — the same model with a high-dimensional
target embedding. If it wins pooled and loses leave-one-target-out, that is a direct demonstration
of memorisation and a result in its own right.

## 4. The highest-value optional arm — external validation

Whether the fold model transfers to a second, independent G4-ligand dataset. This is the single
thing that separates a reanalysis from a contribution, and `[VERIFIED]` no CBIO First Award across
2025 and 2026 was a reanalysis.

Sourcing is the hard part, not computing. G4LDB is the candidate to check first `[INFERRED, not
verified]`. Failing a dataset, literature-curated ligand series with measured affinities are the
only legitimate source of *measurements* as opposed to predictions.

## 5. What the board asserts

**The thirty-second opening.** Two of the genes behind the most cancer deaths, KRAS and MYC, make
proteins with no pocket a drug can grab. The workaround is to target the DNA instead: the switch
that turns each gene on folds into a four-stranded structure, and a molecule that locks it shut
silences the gene. Every drug built on that idea and taken into trials failed the same way — it
bound everything, not just the target. So the question is what makes a molecule prefer these
structures at all. We answer it with a model you can read, rather than one you have to trust.

Get the published genome-wide count of G4-forming sequences; it belongs in the second sentence and
is this project's only human-scale number.

**Panels.** What a quadruplex is, and fold versus within-fold · coverage, the nine DNA
oncogene-promoter targets no RNA-specific method addresses · the bound on the continuous Z with its
promiscuity-controlled null · **the licence** · **the leak** — receptor one-hot and size-only
against the full model, beside GerNA-Bind's collapse · the per-term curves · enrichment and
compounds-to-screen · the decoy-receptor benchmark · §0's branch result or the counterfactual probe
· the published ligands on the continuous Z, with the colour-artefact caveat printed on the panel
· the failure modes.

**A live demo.** Paste a SMILES, return a fold-selectivity score and the per-term reasons for that
molecule. It runs on a laptop beneath the flagship panel and converts a described tool into one a
judge can use.

Utility is always stated as enrichment and compounds-to-screen, never as AUROC.

## 6. On compute, so this is not relitigated

Compute buys sampling and throughput. It does not create measurements, and the three things
blocking this project are label resolution, scoring-function validity, and the assay's lack of
site resolution. None of those is a sampling problem.

`[VERIFIED]` Ten times the search moved CKIT from 0.4501 to 0.4862 against a bar of 0.6286 — about
0.036 of a 0.18 gap. `[VERIFIED]` Heavy-atom count reproduced CKIT's docking AUROC to four decimal
places, so the score was a molecular-size proxy you already hold for free. `[VERIFIED]` TERRA
ranked hits *below* non-hits at p = 0.0010 over 2,000 shuffles — an inversion, where more sampling
samples the wrong sign more precisely. `[INHERITED]` GerNA-Bind is a large pretrained multimodal
model and on this screen 0.967 becomes 0.728 once target identity is removed, so the big-model
experiment has been run here and what it bought was leakage.

The correct response to a broken instrument is to measure how broken it is — §2's decoy benchmark —
not to run it more times.

## 7. Validity-cut: dead whatever the hardware

- **Atom-pair interaction features from docking scores.** The signal is inverted, not weak.
- **Target features on the fold axis.** Label leakage, per §1.
- **Molecular dynamics as an energetics arm.** The assay has no site resolution, so nothing
  validates it against the labels. MD as a pose generator for the single re-dock only.
- **Data augmentation.** `[VERIFIED]` Signal ceiling, not sample size; SMILES enumeration helps
  sequence models and none of these is one; ROBIN screened the whole library, so there is no
  unlabelled pool.
- **Any claim about where on a quadruplex a compound binds.** The ceiling on the entire structural
  arm is "consistent with", and that phrase appears wherever structure does.
- **Any claim of beating GerNA-Bind on its own benchmarks.** Different data, different task.

## 8. Standing checks

Seed range on every number. Pre-registration dated before the runs it covers. The negative reported
before anyone asks. Every "first" checked against the method table in `model_and_prior_art.md`.

Verify against publisher text rather than a fetch tool's rendering: RNAmigos2's reported AUROC,
Durant 2023's CASF-2016 result, Stelzer's ensemble correlations, the genome-wide G4 count. Check
the units on the "1.04 within the RNA quadruplex" figure — an AUROC cannot exceed 1, so if it is a
lift, label it as one.

Before submission, name the experiment whose result could embarrass us. The ΔZ threshold, the
receptor one-hot, leave-one-target-out, the capacity control, the counterfactual probe and the
decoy benchmark all qualify. If none has produced an unwelcome result that was published, re-read
them: either no real test was run, or one was softened.

**Two questions for any external reviewer of this plan, including me.** What label is that number
computed on? And what survives of the component you just cut?
