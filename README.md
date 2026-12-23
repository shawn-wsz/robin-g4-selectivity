# Machine learning the structural basis of G-quadruplex ligand selectivity

Working title. Target: SSEF 2027, then ISEF — Computational Biology and Bioinformatics.

**Question.** Small molecules that bind one G-quadruplex often bind others. Is there structural
information in a ligand that says *which* quadruplex it binds, and can a model learn it?

**Data.** The ROBIN small-molecule microarray screen (public,
[github.com/ky66/ROBIN](https://github.com/ky66/ROBIN)), 15 G-quadruplex targets — 9 DNA, 6 RNA.
The raw data is cloned, never committed: see [`data/README.md`](data/README.md). From Phase A
onward a small **external, unlabelled** target set joins it — the three KRAS 5′ UTR RNA
quadruplexes — specified in
[`phase5b_external_validation/prereg.md`](phase5b_external_validation/prereg.md).

## Where the project stands

Phases 1, 1b and 2 are done. Four findings shape everything downstream, all `[VERIFIED]`:

1. **The gate passed.** All 91 target pairs clear the floor of 50 discriminating compounds with
   at least 25 in each direction, so the prediction arm is powered.
2. **Pairwise co-binding enrichment is promiscuity, not shared recognition.** Median pairwise
   observed/expected overlap is 32.6 against marginal independence but **0.93** against a null
   that preserves both margins. The naive enrichment is a compound-level effect, so 32.6 never
   appears without 0.93 beside it.
3. **The DNA/RNA backbone separates binders more than any target pair does.** Dual-backbone
   binders come out at O/E 0.80, p = 0.002. Fold-level structure does survive with the backbone
   held fixed — 17 of 43 within-backbone pairs at q < 0.05.
4. **Ligand structure alone answers the fold question and not the within-fold one.** 0.672 AUROC
   for "does this compound bind any quadruplex", 0.522 median across the 91 pairs for "which
   one" — a gap of 0.150, and the floor Phase 4b has to beat. What within-fold signal the ligand
   carries sits **among the RNA quadruplexes**: RNA–RNA pairs run at 0.567, DNA–DNA at 0.461, at
   or below chance (p = 5.3 × 10⁻⁴, two-sided). RNA–RNA pairs share a backbone, so this is not
   backbone detection. These are **per-pair** numbers; per target the two backbones are much
   closer (medians 0.529 and 0.548) and no figure should use the per-target panel to carry the
   per-pair claim.

**Scope, as of 2026-12-16.** Two amendments, both to
[`phase2_ligand_only_baselines/prereg.md`](phase2_ligand_only_baselines/prereg.md). Read both
before starting any new phase. Phases 1, 1b and 2 were run on the 14-target set and stand as run.

- [Amendment 1](phase2_ligand_only_baselines/prereg.md#amendment-1--scope-2026-12-16) — the
  **within-fold** statistics are RNA-primary, the 8 DNA quadruplexes a declared secondary
  stratum, never pooled into a headline. Reasoning in
  [`scope_decision.md`](phase2_ligand_only_baselines/scope_decision.md).
- [Amendment 2](phase2_ligand_only_baselines/prereg.md#amendment-2--the-gene-set-is-first-class-2026-12-16)
  — **the gene is the unit, not the ROBIN construct. KRAS and MYC appear by name in the primary
  table or figure of every phase from Phase A onward.** KRAS is carried in both backbones —
  ROBIN's promoter DNA quadruplex plus the three external 5′ UTR RNA quadruplexes — and MYC by
  its promoter DNA quadruplex, because **no MYC RNA quadruplex is known**; the MYC 5′ UTR's
  structured element is the IRES, which is not a quadruplex and is not substituted for one.
  Amendment 2 narrows Amendment 1 to the within-fold axis rather than revoking it, and declares
  the fold-axis backbone confound: all 21 non-G4 ROBIN targets are RNA, so a DNA quadruplex's
  fold task can be solved by preferring DNA. External targets carry **no ROBIN labels and never
  enter an AUROC, AUPRC or enrichment table** — see
  [`phase5b_external_validation/prereg.md`](phase5b_external_validation/prereg.md).

Two data facts to know before touching the screen: **MYCN was screened on only 5,756
compounds** against 21k–24.5k for the others, so it alone caps the complete-case set and the
14-target run is the powered primary analysis; and **three published G-quadruplex ligands are
in the library — berberine, mitoxantrone and CX-5461 — and the screen calls all three non-hits
on every quadruplex it tested them against** (11 of 15 each, KRAS and MYC_Pu22 included).
BRACO-19 is the nearest neighbour above the project's 0.4 Tanimoto applicability floor, at
0.413. See [`phase5b_external_validation/results.md`](phase5b_external_validation/results.md)
§4, which **corrects an earlier claim here** that the library held no validated G4 ligand above
0.4. The Phase 1 figures of BRACO-19 0.358, pyridostatin 0.328 and TMPyP4 0.238 came from
structures and fingerprint settings that were never committed. Two of the three do not
reproduce (BRACO-19 0.413, TMPyP4 0.189), and **pyridostatin's 0.328 reproduces exactly when
the salt is left on** — it is 0.364 once the trifluoroacetate is stripped — so quote a
fingerprint number in this project only with its salt handling stated. Prefer the committed
values, which are the salt-stripped parents.

## Phases

One directory per phase. A phase marked **gate** decides whether later phases run at all.

| phase | directory | what it settles | status |
|---|---|---|---|
| 0 | [`phase0_foundation`](phase0_foundation) | raw data is what the project assumes | not started |
| **1** | [`phase1_discrimination_gate`](phase1_discrimination_gate) | **gate** — is there discrimination to model, and enough compounds to model it | **complete** |
| **1b** | [`phase1b_cross_fold_offtargets`](phase1b_cross_fold_offtargets) | promiscuity and cross-fold off-target axes | **complete** |
| **2** | [`phase2_ligand_only_baselines`](phase2_ligand_only_baselines) | how far ligand structure alone gets you | **complete** |
| A | [`phaseA_published_method_comparison`](phaseA_published_method_comparison) | published methods on the same splits, and on the external KRAS rG4s | not started |
| **4x** | [`phase4x_binding_site_verification`](phase4x_binding_site_verification) | **gate** — does the evidence support "the ligand binds the quadruplex", per target | **partly run** |
| 3 | [`phase3_structures_docking`](phase3_structures_docking) | **gate** — do structures and docking add signal | blocked on 4x |
| 4 | [`phase4_mechanism`](phase4_mechanism) | which interactions distinguish the targets | blocked on 4x |
| 4b | [`phase4b_physics_interaction_model`](phase4b_physics_interaction_model) | physics terms vs the learned model | not started |
| 4c | [`phase4c_atom_attribution`](phase4c_atom_attribution) | which atoms carry the signal | not started |
| 5 | [`phase5_library_composition`](phase5_library_composition) | what the library contains, and the applicability domain | not started |
| 5b | [`phase5b_external_validation`](phase5b_external_validation) | does it hold outside ROBIN — **external target set is specified here and used from Phase A onward** | **part 1 run**; the model-based half waits on 4b |
| 6 | [`phase6_linker_series`](phase6_linker_series) | a designed linker series | not started |
| 7 | [`phase7_prereg_and_benchmark`](phase7_prereg_and_benchmark) | frozen pre-registration, splits, benchmark deposit | not started |

**Headline, decided 2026-12-16.** The mechanism leads, as a declared case study on the targets
whose structures are solved. Its primary dependent variable is fold selectivity — "binds a
quadruplex rather than a hairpin, stem or groove" — and not within-fold preference, which Phase 2
put at 1.08× and which is reported as the bounded negative on the solved targets. The chemistry
of promiscuity stays a report paragraph.

**The published 2.78× is the backbone-mixed number, and the primary one has not been run.** The
AUPRC lift of 2.78 over a 0.0396 base rate comes from Task F as Phase 2 ran it: all 14 powered
quadruplexes as positives against ROBIN's 21 non-quadruplex targets, every one of which is RNA.
Amendment 1 made the **backbone-matched** fold task (6 RNA quadruplexes against the 21 non-G4 RNA
targets) primary and demoted that one to secondary, and no cell for the backbone-matched task
exists in `phase2_ligand_only_baselines/tables/phase2_cells.csv` — its only fold unit is
`any_G4`. Until that task is fitted, **quote 2.78× with "14 targets, backbone-mixed" attached**,
and do not present it as the primary fold-selectivity result.

**Phase 4x, added 2026-12-16, runs before Phase 3.** Docking cannot show that a ROBIN hit bound
the quadruplex rather than a flank of the same oligonucleotide: feed a docking program a
quadruplex and it returns a quadruplex pose for nearly anything. Phase 4x grades, per target,
the independent evidence that the construct folds and that the class of ligand engages the
tetrad — and the first audit finds that **7 of the 15 declared quadruplex constructs fall short
of a canonical three-tetrad intramolecular quadruplex as written**, four of them in the RNA
primary set. Three of those seven still satisfy the two-tetrad geometry, so the stronger sentence
"cannot fold the structure it is named for" holds only for RB1, MYCN, TERRA and EWSR1. A1 is a
filter, not a folding test, and an A1 failure is not an E0 grade. Read
[`phase4x_binding_site_verification/results.md`](phase4x_binding_site_verification/results.md)
before planning any docking or quoting the seven.

## Working on a phase

```bash
git clone https://github.com/ky66/ROBIN.git data/ROBIN          # once
python3 -I <phase>/<script>.py data/ROBIN <phase>               # scripts take repo path + out dir
```

Needs Python 3 with numpy, pandas, scipy and matplotlib; Phase 2 also needs rdkit and
scikit-learn, and its GNN leg needs torch and torch_geometric.

Each phase folder holds, at a minimum, a `README.md` saying what the phase settles, a
`prereg.md` written **before** anything is run, and a `results.md` written after. Put scripts,
tables and figures straight in the phase folder; split them into `scripts/`, `tables/` and
`panels/` only once there are too many to scan, as Phase 1 did. Scripts take the raw repo path
as an argument and never hard-code a path.

## Rules for anything committed here

These are the project's standing rules, not suggestions. They govern what may be written in any
`results.md`, table, or figure caption.

**1. Provenance tags. Every number in every results file carries one of three tags**, including
numbers inside tables and captions:

| tag | meaning |
|---|---|
| `[VERIFIED]` | computed in this repository from the raw ROBIN data, by a committed script, and reproducible by re-running it |
| `[INHERITED]` | taken from a publication, from the ROBIN authors' own files, or from a derived file this repository cannot rebuild |
| `[INFERRED]` | reasoned to, not computed — an estimate, an assumption, or a figure carried over without re-checking |

An untagged number is a bug. A `[VERIFIED]` number must be verified *here*: a figure from a
chat message, an earlier session, or a derived file not in this repository is `[INHERITED]` or
`[INFERRED]`, however confident its source was. If you cannot establish a number's tag, remove
the number rather than guess.

**2. Pre-register before running.** A phase's `prereg.md` states the expected outcomes and the
pass/fail threshold and is committed before the first run. A threshold invented or moved after
seeing a result is not a threshold. Both outcomes of a gate get the same write-up — a failed
gate is a result.

**2b. Metrics.** A ranking result is reported as AUPRC with the positive-class base rate beside
it, or as a lift over that base rate, with AUROC alongside — never AUROC alone, and never AUPRC
without its base rate. AUPRC is not comparable between units with different base rates, so
anything plotted across units is plotted as a lift. See
[`phase2_ligand_only_baselines/panels_v2_spec.md`](phase2_ligand_only_baselines/panels_v2_spec.md).

**3. Language.** Never "proves", never "first". No causal claim from an attribution or a
correlation. A prediction is labelled a prediction; nothing computational here is a validated
compound. Results files say what was run, what came out, and what it bounds — no essays, no
glossaries, no restating the background.

**4. Scope lock.** A phase does what its `prereg.md` says and stops. Work that occurs to you
mid-phase goes in the next phase's README as a question, not into the current run.

**5. Reproducibility.** Seeds fixed in the script (`numpy.random.default_rng(0)`), permutation
counts stated in the results file, nothing in `data/` committed.
