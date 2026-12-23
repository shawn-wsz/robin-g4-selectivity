# Running the re-run locally — hardware, software, jobs, runtimes, tiers

Written 2026-12-22 for the machine described in `ROBIN_session_context.md` §5. Runtimes are
**[INFERRED]** estimates scaled from measurements made in the cloud container, and the scaling
arithmetic is shown so that a wrong estimate can be corrected rather than merely distrusted.

---

## 1. Hardware, and what actually constrains it

Ryzen 7 9800X3D, 8 cores and 16 threads, 64 GB, RTX 5080, Pop!_OS, Python 3.10, venv at
`~/robin/.venv` [INHERITED].

The binding constraint for everything in Tiers 1 and 2 is **core count, not memory and not the
GPU**. Docking is embarrassingly parallel and single-threaded per ligand, so eight physical cores
against the cloud container's four is roughly a 2× speed-up, with perhaps another 20 to 30 % from
simultaneous multithreading on a throughput-bound queue [INFERRED]. 64 GB is ample; the only known
memory trap in this codebase is `n_jobs=-1` on the 614k-row pair matrix, which must stay `n_jobs=1`
with `OMP_NUM_THREADS` set before scikit-learn is imported [INHERITED].

**The RTX 5080 is not needed by any job in Tiers 1 or 2**, and the one job that would use it is
blocked on a toolchain problem rather than on capability. The card is Blackwell `sm_120`, which
needs CUDA 12.8 builds; torch cu128 wheels are not installed [INHERITED], and an OpenMM build
without `sm_120` kernels will either fall back to the CPU platform silently or fail at context
creation. So the molecular-dynamics arm (J12) is specified as optional and is the only place the
GPU appears.

---

## 2. Software

Already present and sufficient: rdkit 2026.9.2, pandas 2.3.3, numpy 2.2.6, scipy 1.15.3,
scikit-learn 1.7.2, ViennaRNA [INHERITED].

To install, with the versions this project has already checked in a container:

| package | install | note |
|---|---|---|
| `interpret` | `pip install interpret` | the explainable boosting machine; pure CPU, no GPU path |
| `prolif` + `MDAnalysis` | `pip install prolif` | smoke-test on one quadruplex entry before the first cell, as the session context requires |
| `eltetrado` | `pip install eltetrado` (1.12.4 verified) | DSSR stays licence-gated; ElTetrado matched 10 of 11 published tetrad counts [VERIFIED, Phase 4] |
| Open Babel | `pip install openbabel-wheel` | [VERIFIED working, Phase 4] |
| smina | the static build from `sourceforge.net/projects/smina/files/smina.static/download` | the exact 15 Oct 2019 build Phases 3 and 4 used [VERIFIED] |
| rxdock | bioconda under micromamba, binary `rxcmd` | needs `LD_LIBRARY_PATH=<prefix>/env/lib` and `RBT_ROOT=<prefix>/rbtroot` with `rbtroot/data` symlinking `env/share/rxdock`, or it aborts reading its own parameter files [VERIFIED] |
| OpenMM | optional, Tier 3 only | see the `sm_120` problem above |

Not needed: torch and torch_geometric, because Uni-Mol cannot be fetched and the declared ECFP4
substitution applies [VERIFIED, Phase 4b], and because no architecture in this plan is a neural
network.

Three gotchas that cost time before and will again. numpy 2.x removed the two-dimensional case of
`np.cross`, so an explicit `cross2(a, b)` is needed [VERIFIED]. `phase2_baselines.py` cannot be
imported, because it reads `sys.argv` and loads a cache at module level, so its `metrics()` has to
be parsed out with `ast` rather than imported [VERIFIED]. And `<PDB>_heavy.pdb` is **not**
hydrogen-stripped — it is the receptor before re-protonation, and NMR entries deposit their own
hydrogens, so every atom must be kept with a `heavy` mask [VERIFIED].

---

## 3. The job list, in priority order

Per-ligand docking cost is anchored on one measurement: rDock at `-n 50` cost 12.5 min per ligand
and about 13 h per cell on four cores [VERIFIED, Phase 3 re-run], which for a 236-ligand cell is
49 core-hours. Everything below scales from that figure on eight cores.

### Tier 1 — no structures, no docking (about half a day)

| # | job | what it settles | runtime |
|---|---|---|---|
| **J1** | desalt and build intensive shape descriptors on all 24,572 compounds: ETKDG conformer, MMFF, then NPR1, NPR2, plane-of-best-fit deviation, aromatic fraction, fused-ring size over heavy atoms, rotatable bonds over heavy atoms, aromatic over total SASA | the feature table every other Tier 1 job reads | ≈ 0.4 s per compound single-core → 2.7 core-h → **20–45 min** |
| **J2** | the L0/L1/L2 ladder on the backbone-matched primary fold task (n = 438) and on F-RNA-vs-silent (n = 19,035), 10 seeds, scaffold `GroupKFold(5)` | **T2.1 and T2.2** — whether planarity beats size, and how close it gets to ECFP4 | **minutes** |
| **J3** | the partial-effect test: regress heavy-atom count out, refit L1 | **T2.3**, the threshold that can embarrass the project | **minutes** |
| **J4** | chemistry strata S1–S4 by the committed quantile rules, hit rate per stratum per target, curveball null holding both margins fixed | **TC.1 and TC.2** | curveball on the 19,190 × 14 matrix is the slow part → **30–60 min** |
| **J5** | anchor placement: berberine, mitoxantrone, CX-5461, BRACO-19 — Tanimoto to the library and stratum membership | the applicability-domain statement, reported before any aggregate | **minutes** |

### Tier 2 — structures and the model (one to two days, mostly overnight)

| # | job | what it settles | runtime |
|---|---|---|---|
| **J6** | ensemble preparation: every deposited model of the NMR entries, re-protonated at pH 7.4, coordinating K⁺ retained, waters and additives removed | the input to J7 | compute is minutes; **a few hours of careful setup** |
| **J7** | re-dock each existing cell into every ensemble member at `-n 5` | **T3.1 and T3.2** — whether flexibility was the constraint, and whether loop contacts reproduce at all | `-n 5` on one receptor ≈ 4.9 core-h → **≈ 40 min**, so an ensemble costs ≈ 40 min × its model count. **The deposited model counts of 2M18 and 7X8M were not checked when this was written**, and the estimate scales linearly with them: ten models is ≈ 6 h a cell and four cells an overnight run, twenty is twice that. Read `NUMMDL` off each entry before budgeting a night |
| **J8** | ProLIF atom-pair fingerprints over all retained poses of all ensemble members, normalised per heavy atom and standardised within receptor | the feature table for J9 | **10–30 min per cell**, dominated by trajectory parsing |
| **J9** | fit logistic regression, explainable boosting machine and an unconstrained GBM on identical features; cross-validation and leave-one-target-out, 10 seeds | **T4.1**, the threshold that decides the phase | **seconds to minutes** on 702 rows |
| **J10** | the three controls: heavy-atom reproduction, receptor one-hot after within-receptor standardisation, frozen ECFP4 | **T4.2 and T4.3** | **minutes** |
| **J11** | report the gate statistic three ways on every cell: raw score, ligand efficiency, size-removed score | **T3.4** | **minutes**, the poses already exist |

### Tier 3 — convergence and coverage (several days, changes no verdict)

| # | job | what it buys | runtime |
|---|---|---|---|
| **J12** | `-n 50` on the cavity-bearing cells, 6T2G, 2O3M and 4WO2, single structure | **T3.3**, and removes the "`-n 5` is a limitation" caveat | **≈ 5–6 h per cell** |
| **J13** | restrained-dynamics ensembles for the crystal-only receptors | the weaker ensemble arm for receptors with no NMR models | 100 ns of ~25k atoms needs the GPU: **5–8 h per receptor if `sm_120` works**, and **impractical on CPU** at roughly 10–20 days |
| **J14** | the five unrun E2+ docking cells still in `phase3_dock.py`'s job list: NRAS, VEGF, BCL2, MYC_Pu22, MYB | more targets, which Phase 3 §7 names as a stated limitation | **≈ 40 min per cell at `-n 5`**, more with ensembles |
| **J15** | `-n 50` across a full ensemble on the one passing cell | the strongest single statement the docking arm can make | **≈ 60 h**, one cell only |

---

## 4. What each tier buys, so the decision is about compute and not about faith

**Tier 1 alone changes the board.** It settles the aromaticity and planarity question on the axis
where there is an effect, it delivers the per-compound chemistry arm with its anchors, and it
either supports the flat-face narrative or kills it. It needs no structure, no docking program and
no GPU, and it finishes inside a working day. If T2.1 and T2.3 both fail, the narrative that
motivates all of Tier 2 is gone and Tier 2's design should change before it runs, which is the
reason for the ordering.

**Tier 1 and 2 together give the mechanism arm its answer.** Tier 2 is what tests whether
rigid-receptor modelling was the binding constraint, and it is what produces a model with per-term
curves and a leave-one-target-out threshold. Either it clears T4.1, in which case there is a
physics-informed interpretable model that beats both the ligand-only control and the receptor
one-hot where a lookup cannot help, or it does not, in which case Phase 4's negative is confirmed
with the cause identified rather than guessed, which is a better write-up than the current one.

**Tier 3 buys caveat removal, not verdicts.** Nothing in it can overturn a Tier 2 result; it
removes the three sentences that currently qualify the docking arm — that the search was cut to
`-n 5`, that only four cells were run, and that the ensembles were unrestrained. On a board those
three sentences cost less than the time Tier 3 takes, so it is the first thing to drop if the
calendar tightens.

**Recommended order:** run Tier 1, read it, then commit to Tier 2. Running Tier 2 before reading
Tier 1 risks spending a day of docking in service of a narrative Tier 1 may have already
falsified.

---

## 5. Two operational rules carried from earlier phases

Every long job checkpoints per unit of work and resumes, because an uncheckpointed 45-minute run
was lost to a container restart on 2026-12-14 and a second one at 350 of 451 cells on 2026-12-19
[VERIFIED]. On a local machine the failure mode is a reboot or a full disk rather than a container
restart, and the remedy is the same.

Every result reproduces the previous phase's committed table exactly before a new descriptor is
trusted. That stop condition is what caught both of Phase 4's silent-failure bugs — the
hydrogen-stripping error and ElTetrado's unlabelled metal atoms — and in this codebase the
dangerous bugs have been the silent ones every single time.
