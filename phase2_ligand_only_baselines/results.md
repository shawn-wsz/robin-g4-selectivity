# Phase 2 results — ligand-only baselines

Every number below is `[VERIFIED]` — computed in this session from the raw ROBIN repository
(`github.com/ky66/ROBIN`, cloned fresh) by the scripts in `scripts/` — unless it carries another
tag. No derived file from `~/robin` was available to this session and none was used.
Expectations and the decision threshold were written to [`prereg.md`](prereg.md) and committed
**before** the first model was fitted (commit `f0f3abb`).

## 1. What was run

Three ranking tasks — fold selectivity (F), within-fold per target (W-target), within-fold per
pair (W-pair) — across four ligand-only representations, under one protocol: 5-fold
`GroupKFold` on Bemis–Murcko scaffold, 10 seeds, out-of-fold predictions pooled before each
metric. 442 tabular cells plus 106 GNN cells, with a permuted-label null, a scaffold-versus-
random-split control and a promiscuity control. No target information of any kind enters any
model in this phase.

## 2. Columns and row counts confirmed

Re-derived from the raw files, not inherited:

| quantity | Phase 2 `[VERIFIED]` | Phase 1 `[VERIFIED]` |
|---|---|---|
| G4 targets after dropping MYCN | 14 (8 DNA, 6 RNA) | 14 |
| compounds with a non-null call on all 14 | **19,190** | 19,190 |
| compounds with ≥1 G4 hit | **759** | 759 |
| SMILES that parse and desalt | 19,190 / 19,190 | — |
| compounds with a usable ETKDG + MMFF conformer | **19,187** / 19,190 | — |
| distinct Bemis–Murcko scaffolds (the split groups) | **9,693** | — |

Targets and per-target hit counts in the complete-case set, DNA block then RNA block:

| DNA | BCL2 | CKIT | KRAS | MTOR | MYB | MYC_Pu22 | RB1 | VEGF |
|---|---|---|---|---|---|---|---|---|
| hits | 79 | 68 | 86 | 49 | 70 | 59 | 86 | 97 |

| RNA | AKTIP | EWSR1 | NRAS | TERRA | Zika3PrimeUTR | Zika_NS5 |
|---|---|---|---|---|---|---|
| hits | 171 | 237 | 92 | 98 | 150 | 136 |

Feature widths: ECFP4 2048 bits (Morgan r = 2, desalted with `LargestFragmentChooser`), 207
usable RDKit 2D descriptors, 12 3D geometry descriptors, GINE graph input 19 node features and
4 bond features. Every modelled compound is a library member, so the applicability-domain gate
(standing rule 4) excludes nothing in this phase; it becomes live again in Phase 5b.

## 3. Numbers

Seed ranges are the minimum and maximum over the 10 seeds of the pooled out-of-fold metric.
`EF10` is the enrichment factor in the top-ranked 10%. `screen for 10` is how many compounds a
screener would have to take off the top of the ranked list to recover 10 actives.

### 3.1 Task F — fold selectivity (the reference task)

19,190 compounds, 759 positives, base rate 3.96%.

| representation | AUROC (seed range) | AUPRC | AUPRC lift | EF10 | screen for 10 | permuted-label null |
|---|---|---|---|---|---|---|
| ECFP4 | **0.672** (0.658–0.684) | 0.110 | 2.78× | 3.13× | 28 | 0.501 |
| RDKit 2D descriptors | 0.661 (0.648–0.673) | 0.094 | 2.37× | 2.79× | 37 | 0.498 |
| 3D geometry (12 terms) | 0.555 (0.548–0.562) | 0.048 | 1.22× | 1.38× | 161 | 0.490 |
| 2D GNN (GINE, 31,809 params) | 0.667 (0.650–0.677) | 0.101 | 2.55× | 2.98× | 42 | not run |

**Scaffold versus random split**, same features, same 10 seeds: ECFP4 0.672 scaffold against
**0.692** random; descriptors 0.661 against 0.687. The scaffold penalty is **0.019 and 0.026
AUROC** — small.

### 3.2 Task W-target — which quadruplex, among compounds that bind one

759 G4 binders; one task per target; base rate is that target's share of the binders.

| | ECFP4 | 2D descriptors | 3D geometry | 2D GNN | permuted |
|---|---|---|---|---|---|
| median AUROC over the 14 targets | **0.533** | 0.523 | 0.506 | 0.536 | 0.490 |
| range over targets | 0.436–0.601 | 0.429–0.574 | 0.433–0.591 | 0.466–0.578 | 0.458–0.508 |
| median EF10 | 1.23× | 1.26× | 0.95× | — | — |
| median screen for 10 | 61 | 55 | 72 | — | — |

Per target (ECFP4): CKIT 0.601, NRAS 0.588, AKTIP 0.571, VEGF 0.571, EWSR1 0.563, BCL2 0.536,
Zika_NS5 0.534, MYB 0.532, Zika3PrimeUTR 0.530, KRAS 0.526, TERRA 0.519, RB1 0.515,
MYC_Pu22 0.453, MTOR 0.436. Full table with seed ranges in
[`tables/phase2_target_auroc.csv`](tables/phase2_target_auroc.csv).

**Promiscuity control.** Repeating W-target on the **monogamous subset** — the 474 binders that
hit exactly one of the 14 quadruplexes, where ranking promiscuous compounds high cannot help —
gives a median AUROC of **0.493** across the 11 targets with enough positives (3 skipped as
underpowered; range 0.353–0.614). The modest W-target signal is therefore mostly a model
learning *which compounds bind many quadruplexes*, not which quadruplex a compound prefers.

### 3.3 Task W-pair — A or B, the 91 pairs

Per pair, the compounds that hit one member and not the other (median 167 compounds, range
61–329), labelled by which one they hit.

| | ECFP4 | 2D descriptors | 3D geometry | 2D GNN | permuted |
|---|---|---|---|---|---|
| median AUROC over 91 pairs | **0.522** | 0.541 | 0.490 | 0.538 | 0.486 |
| range over pairs | 0.330–0.709 | 0.364–0.712 | 0.269–0.641 | 0.373–0.713 | 0.426–0.524 |
| median EF10 | 1.03× | 1.13× | 0.87× | — | — |

**Pairs clearing the permuted-label null** (seed-range minimum above the null's seed-range
maximum), ECFP4: **15 of 91**. Pairs reaching the pre-registered 0.60: 18 of 91.

### 3.4 The gap — the primary statistic

| comparison, ECFP4 | value | pre-registered expectation |
|---|---|---|
| Task F AUROC − median W-pair AUROC | **0.150** | ≥ 0.15 — held, by 0.0003 |
| Task F AUROC − median W-target AUROC | **0.140** | ≥ 0.10 — held |

### 3.5 Backbone stratification of W-pair (post-hoc, not pre-registered)

Phase 1 found the DNA/RNA backbone separates binders more cleanly than any individual pair does
(`[VERIFIED]`). Splitting the 91 per-pair AUROCs the same way was **not** in `prereg.md` and is
reported as a post-hoc stratification:

| stratum | pairs | median AUROC | mean | max | pairs clearing the null |
|---|---|---|---|---|---|
| DNA–DNA | 28 | **0.461** | 0.469 | 0.623 | 1 |
| RNA–RNA | 15 | 0.567 | 0.556 | 0.636 | 5 |
| DNA–RNA | 48 | 0.547 | 0.552 | 0.709 | 9 |

DNA–DNA pairs against all others, Mann–Whitney U = 330, one-sided **p = 1.1 × 10⁻⁶**.

Added 2026-12-16, same data, same post-hoc status. **RNA–RNA against DNA–DNA gives
p = 5.3 × 10⁻⁴** (Mann–Whitney, **two-sided** — note the 1.1 × 10⁻⁶ above is one-sided), and
RNA–RNA sits 0.072 above its own permuted null. Since RNA–RNA pairs share a backbone, a model
cannot be reading the backbone to separate them, so the three strata do not rank "same-backbone
hard, cross-backbone easy"; they rank **DNA–DNA alone at the bottom**. §5 is corrected
accordingly.

RNA–RNA against DNA–RNA gives p = 0.75, two-sided. That is reported for completeness and
nothing rests on it: with 15 pairs against 48, a non-significant result cannot establish that
the two strata are alike, and the argument above does not need it.
The eight highest-AUROC pairs are VEGF|NRAS 0.709, BCL2|EWSR1 0.708, KRAS|NRAS 0.675,
KRAS|EWSR1 0.675, VEGF|EWSR1 0.665, MYC_Pu22|NRAS 0.645, BCL2|NRAS 0.642 — all cross-backbone —
and Zika3PrimeUTR|Zika_NS5 0.636.

## 4. Pre-registered outcomes, scored

| | pre-stated | measured | verdict |
|---|---|---|---|
| E1 | Task F ECFP AUROC 0.70–0.85 | 0.672 | **failed low** |
| E2 | median W-pair AUROC 0.50–0.60 | 0.522 | held |
| E3 | mean W-target AUROC 0.55–0.65, EF10 < 2× | 0.534 mean, EF10 1.23× | **failed low** on AUROC, held on EF10 |
| E4 | F − W-pair ≥ 0.15, F − W-target ≥ 0.10 | 0.150, 0.140 | held |
| E5 | representations within 0.03 AUROC | ECFP4, descriptors and the GNN agree within 0.02 on all three tasks; 3D geometry 0.117 **below** ECFP on Task F | held for 1, 2 and 4; failed for the 3D leg, downward |

**Decision threshold** (median W-pair AUROC ≥ 0.60 and a majority of pairs clearing the null):
median 0.522, 15 of 91 pairs. **Ligand-only within-fold discrimination is called absent or
negligible**, which is the outcome `prereg.md` labels "absent or negligible".

E1 and E3 failing low matter and are not softened here: the ligand-only models in this phase are
weaker than this project expected them to be, on the reference task as well as the within-fold
ones. The F − W gap is therefore a gap between a mediocre number and a near-chance one, not
between a strong number and a near-chance one, and the write-up must say so.

## 5. What these mean for section 2

- **Ligand structure says whether a compound binds quadruplexes; it does not say which one.**
  A ranker given nothing but the molecule recovers quadruplex binders at 3.1× enrichment in the
  top 10% of a 19,190-compound library (28 compounds screened per 10 binders found, against 253
  at the base rate). The same ranker, asked which of two quadruplexes a discriminating compound
  prefers, sits at 0.522 AUROC across 91 pairs with 15 of 91 distinguishable from shuffled
  labels. The information that distinguishes one quadruplex from another is not carried by the
  ligand alone, so a model that predicts within-fold selectivity has to be told something about
  the target. That is the floor Phase 4b has to beat and the empirical justification for
  building it. It does **not** show that contacts outside the core are the mechanism — only that
  the ligand by itself is not enough.
- **The two selectivity axes behave differently under the same model, which is the first direct
  test of the two-axis framing in §2.** Fold selectivity is partly a ligand property (0.672);
  within-fold selectivity is not (0.522, 0.533). Section 2 predicted exactly this asymmetry and
  it survives — at a smaller absolute level than expected on both axes.
- **The little within-fold signal the ligand does carry is confined to the RNA quadruplexes.**
  Telling one DNA quadruplex from another runs at **0.461**, at or below chance, with 1 of 28
  pairs clearing the null. Telling one *RNA* quadruplex from another runs at **0.567**, the
  highest of the three strata, with 5 of 15 pairs clearing the null. Both counts are on the same
  criterion, from the §3.5 table; a third of a stratum against a twenty-eighth is the honest
  size of the contrast. This tightens the problem Phase 4b
  inherits: the hard case is the DNA–DNA pairs, which is where KRAS, MYC_Pu22, BCL2 and VEGF —
  the targets the project's lay framing is built on — all sit.

  > **Correction, 2026-12-16.** This bullet previously read "is backbone signal, not fold
  > signal", arguing from DNA–RNA (0.547) against DNA–DNA (0.461). That argument does not hold.
  > It cannot separate "the model detects the backbone" from "DNA quadruplexes are mutually
  > indistinguishable", and the RNA–RNA stratum decides between them: those pairs are
  > *same-backbone*, so no backbone shortcut is available to the model, yet they still score
  > highest. That is the whole argument, and it does not need a test between strata. Against
  > DNA–DNA, RNA–RNA gives **p = 5.3 × 10⁻⁴** (two-sided, `[VERIFIED]` 2026-12-16); against
  > DNA–RNA it gives p = 0.75, which at n = 15 against n = 48 is too weak to show the two are
  > alike and is not relied on here. The signal is not a backbone
  > artifact; it is real within-fold discrimination that exists among RNA quadruplexes and not
  > among DNA ones. No measured value changes — only the reading of them. See
  > [`scope_decision.md`](scope_decision.md).
- **Core stacking as a ligand property is consistent with the fold number, and the model is a
  weak one.** 0.672 AUROC with a 0.019 scaffold penalty is a real but modest effect: a quadruplex
  binder is chemically recognisable, not obviously so.
- **The scaffold split is not what is holding the models back.** Random-split AUROC exceeds
  scaffold-split AUROC by 0.019–0.026. Published ligand-only performance on ROBIN cannot be
  explained away as scaffold memorisation at this magnitude, and conversely our low numbers are
  not a split artifact.

## 6. Contradicting section 2 or section 3 — reported unsoftened

1. **The per-target within-fold signal is promiscuity, not preference.** On all 759 binders the
   median W-target AUROC is 0.533; restricted to the 474 compounds that hit exactly one
   quadruplex it is **0.493** — chance. Any later claim that a ligand-only model "partly
   predicts which quadruplex" has to carry this number beside it. Phase 1 made the same
   correction to the overlap statistics (O/E 32.6 against 0.93 under a both-margins null); this
   is the modelling counterpart of that correction and it was found by the control, not despite
   it.
2. **The GNN ties, exactly as §3 predicts, and that is worth stating as a result rather than a
   non-result.** A 31,809-parameter GINE on the molecular graph reaches 0.667 on Task F against
   ECFP4's 0.672, 0.536 median on W-target against 0.533, and 0.538 median on W-pair against
   0.522 — every comparison inside 0.02 AUROC. Session-context §3 bans scaling ligand-only
   models on the same molecular information on the grounds that they see the same graph; this
   phase tested that with a different model class and it held. Its training budget was cut for
   time (20 epochs on Task F, 25 on W-target, 40 on W-pair, batch 256/64, Adam 10⁻³, no
   per-task tuning), so it is a probe and not a ceiling: a tuned GNN could move these by some
   amount, and nothing here bounds how much.
3. **3D ligand geometry is not merely a tie — it is worse.** The 12 conformer-derived shape terms
   reach 0.555 on Task F against ECFP4's 0.672, and 0.490 on W-pair, at or below the null.
   Session-context §3 predicts that representations of the same molecular graph tie; the 3D leg
   does not tie, it loses, and E5 is scored as partly failed for that reason. The honest reading
   is that a single ETKDG conformer of a flexible drug-like molecule carries less usable
   information than its topology, not that 3D structure is uninformative in principle — Phase 3
   is where 3D information enters properly, as a complex rather than a free ligand.
4. **Task F came in below its pre-stated range.** E1 said 0.70–0.85; ECFP4 gives 0.672. The
   project's expectation of how readable quadruplex binding is off the ligand was too high.
5. **35 of the 91 per-pair AUROCs (38%) fall below 0.5**, some as low as 0.330, and the DNA–DNA
   stratum's median is 0.461. Values below chance under a scaffold split are not evidence of
   inverted chemistry; they are what a near-zero-signal task looks like when whole scaffold
   families are held out together, and they are reported rather than clipped. But they also mean
   the DNA–DNA within-fold task carries no usable ligand-only signal at all, which is a stronger
   negative than "near chance".
6. **The 0.150 margin on E4 is 0.0003 above the pre-registered threshold.** It is reported as
   held because the threshold was fixed in advance, and it should be treated as a boundary case,
   not a comfortable pass.

## 7. Phase 1, Phase 1b and Phase 2 — one paragraph each

**Phase 1 (gate, complete).** Of 24,572 ROBIN compounds, 19,190 have a call on all 14
quadruplexes once MYCN is dropped as a screening-depth confound, and 759 of them hit at least
one; 758 hit a strict subset. Median pairwise Jaccard of hit sets is 0.107, so two quadruplexes
share about a tenth of their binders. The apparent 32.6× co-binding enrichment over marginal
independence collapses to 0.93 against a null preserving both compound and target margins — the
enrichment is compound-level promiscuity, not shared recognition. All 91 pairs clear the
50-compound sufficiency floor with ≥25 in each direction, so the gate passed and the prediction
arm is powered. The largest single structure in the matrix is the DNA/RNA backbone: dual-backbone
binders come out at O/E 0.80, p = 0.002, and 17 of 43 within-backbone pairs still deviate from a
null that holds the backbone and all margins fixed. `[VERIFIED]` in Phase 1.

**Phase 1b (complete).** Among 996 quadruplex binders, the off-target rate across the 21 non-G4
targets is 4.83% against 0.37% for non-binders — a 13× elevation — yet 62.3% of quadruplex
binders hit no hairpin, pseudoknot, junction or triple helix at all. The fold selectivity index
is positive for 90.2% of binders (median +0.071) and within-fold selectivity, as a Gini over the
quadruplex Z-scores, is 0.691 for binders against 0.622 for non-binders. The two axes correlate
at Spearman −0.263, so they are not independent as §2 assumed. The library contains no validated
G4 ligand above the project's 0.4 Tanimoto applicability threshold (BRACO-19 0.358, pyridostatin
0.328, TMPyP4 0.238), so no in-library reference ligand can anchor a prediction. `[VERIFIED]` in
Phase 1b.

**Phase 2 (this phase, complete).** With the same compounds and a scaffold-split, 10-seed
protocol, ligand-only rankers reach 0.672 AUROC and 3.1× top-decile enrichment on whether a
compound binds any quadruplex, and 0.522 median AUROC across the 91 pairs on which quadruplex it
prefers — a gap of 0.150, with 15 of 91 pairs distinguishable from shuffled labels and the
pre-registered threshold of 0.60 not met. ECFP4, 207 RDKit descriptors and a 2D GNN agree within
0.02; a 12-term 3D conformer geometry representation is worse than all of them; the scaffold
split costs only 0.019–0.026 AUROC against a random split. The per-target within-fold signal
disappears (0.533 → 0.493) when promiscuous binders are removed, and what survives in the
pairwise task is cross-backbone, not within-backbone: DNA–RNA pairs median 0.547 against DNA–DNA
0.461 (p = 1.1 × 10⁻⁶). Ligand structure answers the fold question weakly and the within-fold
question not at all, which is the floor Phase 4b's target-aware model has to beat.
`[VERIFIED]` here.

## 8. Panels

| panel | what it shows |
|---|---|
| [`panels/panel4_task_vs_representation.png`](panels/panel4_task_vs_representation.png) | the gap: AUROC by task and representation, with the permuted-label null |
| [`panels/panel5_pair_auroc.png`](panels/panel5_pair_auroc.png) | all 91 per-pair AUROCs against the null, and the backbone stratification |
| [`panels/panel6_target_auroc.png`](panels/panel6_target_auroc.png) | per-target within-fold AUROC, all binders against the monogamous subset; all 15 targets given a slot, MYCN greyed as not powered |

## 9. Scripts (re-runnable)

```
prereg.md                        pre-registration, committed before the first fit
scripts/phase2_featurize.py      labels, desalting, scaffolds, ECFP4, 2D descriptors, 3D geometry
scripts/phase2_baselines.py      the three tasks x three tabular representations, plus controls
scripts/phase2_gnn.py            the 2D GNN leg, same folds and seeds
scripts/phase2_aggregate_panels.py   summary tables and the three panels
```

```bash
git clone https://github.com/ky66/ROBIN.git data/ROBIN                      # once
cd phase2_ligand_only_baselines
OMP_NUM_THREADS=4 python3 -I scripts/phase2_featurize.py        ../data/ROBIN ../.cache 4
OMP_NUM_THREADS=1 python3 -I scripts/phase2_baselines.py        ../.cache tables 4
OMP_NUM_THREADS=1 python3 -I scripts/phase2_gnn.py              ../.cache tables W-target,W-pair,F 4
python3 -I scripts/phase2_aggregate_panels.py                   tables panels
```

Needs `rdkit`, `scikit-learn`, `pandas`, `numpy`, `scipy`, `matplotlib`, and for the GNN leg
`torch` and `torch_geometric`. Featurisation takes about 4 minutes on 4 cores, the tabular
baselines about 32 minutes, the GNN leg about 2 hours.

Tables: [`tables/phase2_cells.csv`](tables/phase2_cells.csv) (every cell, one row per
task × representation × unit × label-state), `phase2_gnn_cells_*.csv`,
[`tables/phase2_task_summary.csv`](tables/phase2_task_summary.csv),
[`tables/phase2_pair_auroc.csv`](tables/phase2_pair_auroc.csv),
[`tables/phase2_target_auroc.csv`](tables/phase2_target_auroc.csv),
[`tables/phase2_summary.json`](tables/phase2_summary.json).

## 10. What Phase 2 does not settle

Phase 2 stops at the ligand by construction, so it bounds nothing about *why* a quadruplex
prefers one compound. Nothing here tests whether contacts outside the core are the mechanism;
that is Phases 3, 4 and 4b. The one question this phase raises for the next prereg, recorded
here rather than acted on (`prereg.md` scope lock): the DNA–DNA stratum is where ligand-only
information is absent entirely, so a target-aware model that cannot separate DNA–DNA pairs has
not beaten this baseline where it matters.

---

## 11. Version-2 metrics and the primary fold task (added 2026-12-19)

Two things changed after the first pass, both from `panels_v2_spec.md`:

1. **The reporting metric.** Every cell is now reported as **AUPRC with its base rate** (or a
   lift over that base rate) with **AUROC beside it**. AUROC is prevalence-invariant, so ROBIN's
   imbalance does not bias it, but at a 4% base rate it flatters a weak ranker. Enrichment
   factors at the top 1%, 5% and 10% are reported as the plain-language companion. `[VERIFIED]`
2. **The primary fold cell, which did not previously exist.** Amendment 1 re-specified the fold
   task as the **6 RNA quadruplexes against the 21 non-G4 RNA targets** — backbone-matched — and
   made that the primary fold axis, but no cell for it had been fitted. The "2.78× enrichment"
   quoted elsewhere in this document is the **secondary**, backbone-mixed, 14-target task.

### 11.1 The two fold tasks side by side `[VERIFIED]`

| | primary (backbone-matched) | secondary (backbone-mixed) |
|---|---|---|
| positives | RNA-G4 binders | binders of any of the 14 G4s |
| negatives | binders of the 21 non-G4 RNA targets that hit no quadruplex | the rest of the library |
| n / positives | 438 / 143 | 19,190 / 759 |
| base rate | 0.326 | 0.040 |
| ECFP4 AUROC | **0.674** (10 seeds 0.66–0.69) | 0.672 (0.658–0.684) |
| AUPRC | 0.474 | 0.110 |
| AUPRC ÷ base rate | **1.45×** | **2.78×** |
| EF at top 1 / 5 / 10% | 2.14 / 1.70 / 1.59 | 5.91 / 4.08 / 3.13 |
| top-decile precision | 0.520 | 0.124 |
| permuted ECFP4 | AUROC 0.494, lift 1.02 | AUROC 0.499, lift 1.00 |

**The primary fold task is not weaker than the secondary one in discriminative power** — the two
AUROCs are the same to within seed noise. Its **lift is much smaller**, and that is arithmetic,
not a loss of signal: the primary task's base rate is eight times higher, and a lift measured
against a higher floor is smaller for the same ranker. The honest statement of what the primary
model buys is the top-decile precision: **52% binders against a 33% base rate**.

Compounds that bind only DNA quadruplexes are excluded from both classes of the primary task, so
the backbone confound established in Phase 1 cannot re-enter through the negative pool. The
negative pool is restricted to the 3,837 compounds with a complete call on all 21 non-G4 RNA
targets, which is why n is 438 and the seed range is wide.

A declared variant, **F-RNA-vs-silent** — RNA-G4 binders against every compound hitting no
quadruplex, n = 19,035, base rate 0.032 — gives AUROC 0.703 and lift 3.49×. It is reported
beside the primary task, not in place of it: its negative pool is not backbone-matched.

### 11.2 Within-fold tasks on the new metric `[VERIFIED]`

| task | units | median base rate | median lift | median AUROC | permuted median lift |
|---|---|---|---|---|---|
| per target | 14 | 0.117 | 1.164 | 0.533 | 1.031 |
| per target, monogamous only | 11 | 0.040 | 1.134 | 0.493 | n.d. |
| per pair | 91 | 0.393 | 1.083 | 0.522 | 1.012 |

Per-pair strata (post hoc; `prereg.md` contains no backbone stratification): DNA–DNA median lift
0.976 (AUROC 0.461), RNA–RNA 1.088 (0.567), DNA–RNA 1.169 (0.547).

**62 of 91 pairs sit above lift 1.0, and that is not evidence**: the permuted-label series has a
median lift of 1.012, so the comparison is against the null band, not against 1.0. The count that
matters is still 15 of 91 pairs clearing the permuted null. The pre-registered decision threshold
is unchanged and still not met.

### 11.3 Scripts and files added

```
OMP_NUM_THREADS=1 python3 -I scripts/phase2_baselines.py     ../.cache v2out 4
OMP_NUM_THREADS=1 python3 -I scripts/phase2_fold_primary.py  ../data/ROBIN ../.cache v2out 4
python3 -I scripts/phase2_panels_v2.py                       v2out panels
```

`phase2_baselines.py` now computes AUPRC lift and EF at 1/5/10% for every cell, saves out-of-fold
scores for the fold tasks, and **checkpoints after each cell** so a container restart resumes
instead of losing the run. `phase2_fold_primary.py` is the backbone-matched primary fit.
`phase2_panels_v2.py` draws panels 4–7 version 2.

Tables: [`tables/phase2_cells_v2_metrics.csv`](tables/phase2_cells_v2_metrics.csv) (456 cells,
every metric), [`tables/phase2_fold_primary_cells.csv`](tables/phase2_fold_primary_cells.csv),
[`tables/phase2_summary_v2.json`](tables/phase2_summary_v2.json). The per-compound out-of-fold
score files (`phase2_fold_task_scores.csv.gz`, 11 MB, and
`phase2_fold_primary_scores.csv.gz`, 3.5 MB) are not committed; they are in
`/mnt/project-files/phase2/tables/` and are regenerated by the two commands above.

A report-ready bullet summary of this phase is in [`annex_b.md`](annex_b.md); Phase 1's is in
[`../phase1_discrimination_gate/annex_a.md`](../phase1_discrimination_gate/annex_a.md).
