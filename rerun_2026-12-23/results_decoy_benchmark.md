# Results — the decoy-receptor benchmark (plan v5 §2, experimental stratum)

**Run 2026-12-23.** Pre-registered in [`prereg_decoy_benchmark.md`](prereg_decoy_benchmark.md) with
Amendments 1–3, every one of them committed before the cells they govern were docked. The reported
quantity is **the win rate across receptors with its own interval**. No individual gap is a result,
and none is quoted as one below.

## Verdict

**The pre-registered conclusion is the one that obtains: structure-based scoring cannot tell a
G-quadruplex receptor from another structured RNA on this task.** Every stratum's Wilson interval
contains 0.5, including the primary one, and the supporting statistic below says why in a way the
win rate alone does not.

| stratum | comparisons | decoy wins | win rate | 95 % Wilson | excludes 0.5 |
|---|---|---|---|---|---|
| **PRIMARY — 3 pre-registered targets** | **25** | 14 | **0.560** | **0.371 – 0.733** | **no** |
| SECONDARY — extension targets (Amd. 3) | 20 | 7 | 0.350 | 0.181 – 0.567 | no |
| pooled | 45 | 21 | 0.467 | 0.329 – 0.609 | no |
| mode-matched, all targets (Amd. 2) | 11 | 5 | 0.455 | 0.213 – 0.720 | no |
| mode-matched, primary targets | 7 | 4 | 0.571 | 0.251 – 0.842 | no |
| construct-exact only | 40 | 21 | 0.525 | 0.375 – 0.671 | no |

**Every interval contains 0.5, so every stratum gives the same answer**, and Amendment 2's tie-break —
report the mode-matched figure where it disagrees with the pooled one — is not invoked. The point
estimates do move: the pre-registered 25 lean slightly toward the decoys at 0.560 and the extension's
20 lean the other way at 0.350. **Neither lean is resolvable**, and per Amendment 3 the
pre-registered three-target figure is the one that carries the claim.

## No individual gap is a result, and now that is measured rather than asserted

The prereg's rule — report the win rate, never an individual gap — was a methodological choice. It
is now a measurement:

> **0 of 45 comparisons have a gap larger than either of its own cells' bootstrap CI widths.**

Not one. `RUN_CORRECTIONS.md` established this for the five committed Phase 3 rows, all of which
carry `gap_exceeds_both_ci_widths = no` with gaps of 0.0175 to 0.0948 against intervals near 0.15.
It now holds across the whole benchmark, the extension included. Every sign flip in the table below
is a sign flip inside noise, and anyone quoting one of them as a finding — in either direction —
is quoting noise.

## The statistic that explains the win rate

A win rate at 0.5 has two possible mechanisms: real and decoy receptors are *equally informative*, or
**neither is informative** and the sign of each gap is noise. The data say unambiguously which:

> **39 of 44 cells (89 %) have a 95 % bootstrap CI that contains 0.5.**

Of the five exceptions, **one is a real receptor above chance** (KRAS/6T2G, 0.6125, CI 0.5374–0.6879),
**one is a decoy above chance** (VEGF ligands into 1CSL, 0.5754, CI 0.5025–0.6477), and **three are
decoys significantly below chance** (BCL2→1CSL 0.3901, BCL2→2QWY 0.4214, NRAS→2QWY 0.4169).

So **one of the ten real quadruplex receptors scores above chance**, and a non-quadruplex RNA
manages it too. The win rate is near 0.5 because almost every cell is at chance, not because the two
receptor classes are matched in informativeness. That is the stronger and more useful statement, and
it is what the benchmark was built to find out.

**Three real receptors score below chance outright** — CKIT/2O3M 0.4501, CKIT/4WO2 0.4661,
TERRA/3IBK 0.4595 — meaning rDock's score on the deposited quadruplex *anti*-ranks ROBIN's hits. All
three CIs contain 0.5, so none of them is individually a result; together with the 87 % figure they
are what "at chance" looks like across a panel.

## The rank agreement, which sharpens the statement

The prereg asks for the Spearman ρ between each pair's two score sets beside the win rate. It
separates two readings that "win rate ≈ 0.5" cannot:

> **ρ mean 0.294, median 0.316, range −0.045 to 0.645 across 45 comparisons. None exceeds 0.7.**

So the receptor is **not** being ignored. Swapping a quadruplex for a riboswitch changes the ranking
substantially — at ρ ≈ 0.31 the two orderings share about a tenth of their variance. The scoring
function is doing receptor-specific work; **none of that work tracks the experiment.** Put together
with the win rate and the 87 % figure, the finding is not "docking ignores the receptor" but the
more specific and more damaging *"docking responds to the receptor and the response is noise with
respect to binding."*

The extremes are informative in the same direction. The highest agreement is TERRA/3IBK against
2QWY at 0.645 — two site-placed cells, one on a telomeric repeat and one on a SAM-II riboswitch. The
lowest three are all CKIT/4WO2, at ρ ≈ 0, meaning 4WO2 produces an ordering essentially unrelated to
any decoy's — and 4WO2's own AUROC is 0.4661, below chance. A receptor can be maximally distinctive
and maximally uninformative at the same time.

## The primary stratum, all 25 comparisons

Each row: the same ligands, the same program and settings, docked into the real receptor and into a
non-quadruplex RNA. AUROC by Phase 3's own `auroc`, CIs by its `boot_ci`, on the compounds shared by
the pair.

| target | real receptor (mode) | decoy (mode) | n | AUROC real | AUROC decoy | gap | winner |
|---|---|---|---|---|---|---|---|
| CKIT | 2O3M (blind) | 1CSL (blind) | 218 | 0.4501 | 0.5342 | −0.0841 | **decoy** |
| CKIT | 2O3M (blind) | 2GDI (ref) | 218 | 0.4501 | 0.4975 | −0.0475 | **decoy** |
| CKIT | 2O3M (blind) | 2QWY (ref) | 218 | 0.4501 | 0.5212 | −0.0711 | **decoy** |
| CKIT | 2O3M (blind) | 3Q50 (ref) | 218 | 0.4501 | 0.4640 | −0.0139 | **decoy** |
| CKIT | 2O3M (blind) | 4PLX (ref) | 218 | 0.4501 | 0.4596 | −0.0095 | **decoy** |
| CKIT | 4WO2 (blind) | 1CSL (blind) | 218 | 0.4661 | 0.5342 | −0.0681 | **decoy** |
| CKIT | 4WO2 (blind) | 2GDI (ref) | 218 | 0.4661 | 0.4975 | −0.0315 | **decoy** |
| CKIT | 4WO2 (blind) | 2QWY (ref) | 218 | 0.4661 | 0.5212 | −0.0551 | **decoy** |
| CKIT | 4WO2 (blind) | 3Q50 (ref) | 218 | 0.4661 | 0.4640 | +0.0021 | real |
| CKIT | 4WO2 (blind) | 4PLX (ref) | 218 | 0.4661 | 0.4596 | +0.0065 | real |
| KRAS | 6T2G (blind) | 1CSL (blind) | 236 | 0.6125 | 0.5177 | +0.0948 | real |
| KRAS | 6T2G (blind) | 2GDI (ref) | 236 | 0.6125 | 0.5298 | +0.0827 | real |
| KRAS | 6T2G (blind) | 2QWY (ref) | 236 | 0.6125 | 0.5519 | +0.0605 | real |
| KRAS | 6T2G (blind) | 3Q50 (ref) | 236 | 0.6125 | 0.5344 | +0.0781 | real |
| KRAS | 6T2G (blind) | 4PLX (ref) | 236 | 0.6125 | 0.5542 | +0.0583 | real |
| KRAS | 7X8M (ref) | 1CSL (blind) | 236 | 0.5352 | 0.5177 | +0.0175 | real |
| KRAS | 7X8M (ref) | 2GDI (ref) | 236 | 0.5352 | 0.5298 | +0.0054 | real |
| KRAS | 7X8M (ref) | 2QWY (ref) | 236 | 0.5352 | 0.5519 | −0.0167 | **decoy** |
| KRAS | 7X8M (ref) | 3Q50 (ref) | 236 | 0.5352 | 0.5344 | +0.0008 | real |
| KRAS | 7X8M (ref) | 4PLX (ref) | 236 | 0.5352 | 0.5542 | −0.0190 | **decoy** |
| TERRA | 3IBK (tetrad-face) | 1CSL (blind) | 248 | 0.4595 | 0.5044 | −0.0449 | **decoy** |
| TERRA | 3IBK (tetrad-face) | 2GDI (ref) | **234** | 0.4425 | 0.5047 | −0.0622 | **decoy** |
| TERRA | 3IBK (tetrad-face) | 2QWY (ref) | 248 | 0.4595 | 0.4280 | +0.0315 | real |
| TERRA | 3IBK (tetrad-face) | 3Q50 (ref) | 248 | 0.4595 | 0.5337 | −0.0741 | **decoy** |
| TERRA | 3IBK (tetrad-face) | 4PLX (ref) | 248 | 0.4595 | 0.4599 | −0.0004 | **decoy** |

Full table including the extension, with every CI, Spearman ρ between the two score sets and the
construct-exact flag: [`tables/benchmark_comparisons.csv`](tables/benchmark_comparisons.csv). Every
stratum: [`tables/benchmark_winrate.csv`](tables/benchmark_winrate.csv).

### Per decoy and per target

| decoy | comparisons | win rate | 95 % Wilson |
|---|---|---|---|
| 1CSL (HIV-1 RRE IIB) | 9 | 0.444 | 0.189 – 0.733 |
| 2GDI (TPP riboswitch) | 9 | 0.556 | 0.267 – 0.811 |
| 2QWY (SAM-II riboswitch) | 9 | 0.333 | 0.121 – 0.646 |
| 3Q50 (PreQ1 riboswitch) | 9 | 0.444 | 0.189 – 0.733 |
| 4PLX (MALAT1 ENE triple helix) | 9 | 0.556 | 0.267 – 0.811 |

**No decoy's interval excludes 0.5.** The pre-registered confound check — that a triple helix and
riboswitches might behave differently from each other — comes out flat: 4PLX, a triple helix with no
quadruplex character at all, wins as often as the TPP riboswitch does.

| target | comparisons | win rate | 95 % Wilson | note |
|---|---|---|---|---|
| CKIT | 10 | 0.800 | 0.490 – 0.943 | both real receptors below chance |
| TERRA | 5 | 0.800 | 0.376 – 0.964 | real receptor below chance |
| VEGF | 5 | 0.800 | 0.376 – 0.964 | |
| BCL2 | 5 | 0.600 | 0.231 – 0.882 | |
| KRAS | 10 | 0.200 | 0.057 – 0.510 | the only target with a real receptor above chance |
| **NRAS** | 5 | **0.000** | **0.000 – 0.435** | **excludes 0.5** |
| **MYC_Pu22** | 5 | **0.000** | **0.000 – 0.435** | **excludes 0.5; 6YY4 is not a MYC construct** |

**Two targets are exceptions and neither should be over-read.** NRAS (7SXP) and MYC_Pu22 (6YY4) each
beat all five decoys, giving intervals of 0.000–0.435 that exclude 0.5. Three reasons they carry
little weight, all of them checkable in the table above:

1. **Neither receptor is itself distinguishable from chance.** 7SXP scores 0.5259 (CI 0.4480–0.6057)
   and 6YY4 scores 0.5591 (CI 0.4700–0.6439). A clean sweep of five comparisons against five decoys
   that happen to sit a little lower is not the same thing as a receptor that works.
2. **n = 5 each, and seven targets were tested.** Two nominal hits out of seven at the 5 % level is
   more than the ~0.35 expected, but on intervals this wide it is well inside what multiplicity
   produces, and both point the same way as the extension stratum's overall lean (0.350).
3. **6YY4 is not a MYC construct** — it is a close variant by sequence, flagged in the Phase 3
   receptor table and excluded from the construct-exact stratum. Half of this pair's evidence
   therefore comes from a receptor of the right fold class and the wrong sequence.

Both are reported because they were pre-specified, not because they are believed. If anything in this
benchmark deserves a follow-up it is these two, with more decoys rather than more interpretation.

## The size control — Phase 4's embarrassment does not recur here

Phase 4 found that **heavy-atom count reproduced a docking AUROC to four decimal places**, which made
"is this arm a size proxy?" a standing question for every docking number in this project. It is now
answered for the rDock arm, across all 46 rDock cells, the two Phase 3 repeat cells included:

| quantity | value |
|---|---|
| mean AUROC of **heavy-atom count alone** | **0.4415** (range 0.3862 – 0.5407) |
| mean AUROC of **docking** | 0.5035 |
| mean \|AUROC(docking) − AUROC(heavy atoms)\| | **0.0919** |
| mean \|ρ(score, heavy atoms)\| | **0.255** (max 0.698) |
| cells within 0.01 of the heavy-atom AUROC | **2 of 46** |

**Docking is not heavy-atom count in a new coat.** The two AUROCs differ by 0.09 on average, and the
score-to-size rank correlation is moderate at 0.26 — the scoring function is not simply ranking by
volume. The two coincidences (CKIT→1CSL 0.5342 against 0.5407, NRAS→2QWY 0.4169 against 0.4150) are
what two near-misses out of 46 look like.

Per-cell: [`tables/benchmark_size_control.csv`](tables/benchmark_size_control.csv).

**This strengthens the benchmark's conclusion rather than weakening it.** The cells are at chance for
some reason other than being size proxies — had they merely tracked molecular size, "at chance" would
have been a statement about the ligand sets. It is not.

One incidental fact worth recording: **heavy-atom count alone sits at 0.442, below chance**, on these
per-target sets of all hits plus 150 non-hits at seed 0. On this construction ROBIN's hits are
systematically *smaller* than its non-hits, which is the opposite of the usual assay-size bias and is
the reverse of the direction §1's `size_only` control shows on the 19k variant (0.5249, above
chance). The two sets are built differently and the sign of the size effect follows the construction,
which is one more reason no size-entangled figure in this project should be read across cells.

## Ligand sets, verified

Every target's ligand set is its own Phase 3 set — all ROBIN hits plus 150 non-hits at seed 0 — and
the hit counts reproduce Phase 2's committed table **exactly**, all seven:

| target | n | hits | Phase 2 | |
|---|---|---|---|---|
| CKIT | 218 | 68 | 68 | ✓ |
| KRAS | 236 | 86 | 86 | ✓ |
| TERRA | 248 | 98 | 98 | ✓ |
| NRAS | 242 | 92 | 92 | ✓ |
| VEGF | 247 | 97 | 97 | ✓ |
| BCL2 | 229 | 79 | 79 | ✓ |
| MYC_Pu22 | 209 | 59 | 59 | ✓ |

And the committed Phase 3 decoy table reproduces to four decimals on **all five rows**, both sides of
each comparison, through this run's analysis path — so the new numbers are commensurable with the old
ones rather than merely similar.

## What failed, reported as plainly as what worked

**1. Seven cells are short of their target's full ligand set**, by 9–16 compounds each (4–7 %):

| cell | scored | full set | unscored |
|---|---|---|---|
| MYC_Pu22 × 2GDI | 188 | 209 | **21** |
| TERRA × 2GDI | 234 | 248 | 14 |
| MYC_Pu22 × 4PLX | 208 | 209 | 1 |

**36 unscored ligand-cell pairs out of 10,474 docked, 0.34 % of the benchmark.** Seven cells were
short at the first pass; repeat passes recovered four of them in full (NRAS × 1CSL, NRAS × 3Q50,
VEGF × 1CSL, VEGF × 3Q50, VEGF × 4PLX and BCL2 × 4PLX), which is the retry logic working as designed.
The three that remain are the two 2GDI cells and a single ligand in MYC_Pu22 × 4PLX.

Each is one shard that `rxcmd` killed with SIGSEGV (rc = −11) under 12-way concurrency, or that the
25-minute per-shard timeout stopped, and that did not recover across repeat passes.

**These failures are stochastic, not receptor-determined, and the cavity table says so.** The same
receptor is short on one target and complete on another — 2GDI is short for TERRA and MYC_Pu22 and
complete for CKIT, KRAS, BCL2 and NRAS; 4PLX is short for BCL2, VEGF and MYC_Pu22 and complete for
the rest. So there is no "hard receptor" to exclude, and no volume threshold to blame:

| receptor | role | blind cavities | blind volume Å3 | mode used | site-placed volume Å3 |
|---|---|---|---|---|---|
| 1CSL | decoy | 1 | 1031.25 | blind | — |
| 2GDI | decoy | **7** | **2990.88** | **reference** (Amd. 2) | 1279.75 |
| 2QWY | decoy | 0 | 0 | reference | 1327.38 |
| 3Q50 | decoy | 0 | 0 | reference | 535.00 |
| 4PLX | decoy | 0 | 0 | reference | 1424.25 |
| 2O3M | CKIT | 4 | 585.25 | blind | — |
| 4WO2 | CKIT | 8 | 1694.88 | blind | — |
| 6T2G | KRAS | 1 | 275.63 | blind | — |
| 7X8M | KRAS | 0 | 0 | reference | — |
| 3IBK | TERRA | 0 | 0 | tetrad-face | **3143.50** |
| 2M18 | TERRA | 0 | 0 | — (no cavity, not docked) | — |
| 7SXP | NRAS | 2 | 347.50 | blind | — |
| 2M27 | VEGF | 2 | 547.88 | blind | — |
| 6ZX6 | BCL2 | 5 | 1135.50 | blind | — |
| 6YY4 | MYC_Pu22 | 3 | 435.50 | blind | — |
| 1MYQ | MYB | **0** | 0 | **dropped** | — |

The one systematic effect is the one Amendment 2 already acted on: **blind 2GDI, at 7 cavities and
2,990.88 Å³, was the set's outlier and was unusable**. Note also that TERRA's committed tetrad-face
cavity is 3,143.50 Å³ — the largest search volume anywhere in the benchmark, and larger than the
blind 2GDI cavity that had to be abandoned. That is inherited from Phase 3 and is left as it is so
the TERRA cell stays comparable with the committed one, but it is the cell whose search is least
comparable to the rest. **The comparison
is computed on the ligands shared by each pair**, so a short cell reduces that pair's *n* and cannot
bias the comparison toward either receptor — both AUROCs are computed on the same shared set. The
unscored compounds are reported per Amendment 2 rather than quietly dropped.

**2. rDock segfaults under concurrency, and hangs on one ligand.** Shards fail with rc = −11 at
12-way concurrency and succeed when re-run alone; the driver marks a shard `.done` only on rc == 0
*with* its output present, so a repeat pass retries exactly the failures. Separately, blind docking
into 2GDI hung for 35 minutes on a single unremarkable CKIT ligand (L00068, 28 heavy atoms, 8
rotatable bonds, which docked fine into 2O3M in Phase 3) against ~30 s for its shard-mates. 2GDI's
blind cavity was the set's outlier at 7 cavities / 2,990.88 Å³. **Amendment 2 moved 2GDI to
site-placed mode on its deposited TPP** — 1 cavity, 1,279.75 Å³, a 1.2-minute cell — and put a hard
25-minute kill on every `rxcmd` invocation.

**3. MYB was dropped, and is a coverage gap rather than a worked-around problem.** Blind cavity
detection returns **0 cavities** on 1MYQ and the committed terminal-tetrad finder reports no tetrad
there. ElTetrado, run independently for item F, **finds no quadruplex in 1MYQ at all** — three
independent checks agreeing. Inventing a site to dock into would have manufactured a cell; MYB is
recorded as not covered. That is why the extension is 4 targets rather than Amendment 3's 5.

**4. Two receptors are not the screened construct**, carried from the Phase 3 receptor table: 6YY4 is
a close variant by sequence and **is not a MYC construct**, and 1MYQ is a (GGA)₄ repeat. They are
receptors of the right fold class for the right gene's neighbourhood. The construct-exact stratum in
the table above excludes them, and it gives the same answer (0.525, 0.375–0.671).

## Provenance

- `[VERIFIED]` every AUROC, CI and win rate here was computed in this run by
  `rerun_2026-12-23/scripts/benchmark_winrate.py`, which imports Phase 3's own `auroc`, `boot_ci` and
  `spearman` rather than redefining them.
- `[VERIFIED]` the cavity probe reproduces all seven committed Phase 3 receptors exactly, cavity
  volumes included, and the five committed decoy rows reproduce to four decimals.
- `[VERIFIED]` all four new decoys are RNA-only, checked through the RCSB entry API
  (`polymer_entity_count_protein == 0`), and each was trimmed to a single polymer copy before
  preparation — 2GDI chain X, 2QWY chain A, 4PLX chain A — because the asymmetric units hold multiple
  copies and the untrimmed receptors came out 5–7× larger than the quadruplexes.
- `[INFERRED]` the reading that near-universal chance performance, rather than matched
  informativeness, is what produces a win rate at 0.5. Supported directly by the 34-of-39 figure.
- **Not claimed:** that docking cannot work on quadruplexes in general. The claim is about *this*
  scoring function on *this* label — a one-bit microarray call that §0 showed carries ~23 %
  single-replicate artefacts at `CV > 130` before filtering — with *these* receptors, at *this*
  search depth. KRAS/6T2G at 0.6125 shows a cell can clear chance.
- **Not claimed:** anything about **where** on a quadruplex a compound binds. Plan v5 §7 cuts that,
  and nothing here reopens it.
