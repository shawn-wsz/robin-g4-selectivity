# What a human has to paste where, for item F

**Written 2026-12-23. Nothing here has been submitted.** Both usable quadruplex builders are web
services with no API and the local `quadro` needs a CYANA 2.1 commercial licence, so the build step
cannot be scripted from this machine. This file is the complete manual instruction set: every
sequence, which service takes it, what topology to select, and where the downloaded file must land
for [`../scripts/f3_score_gates.py`](../scripts/f3_score_gates.py) to score it.

Gates and thresholds are fixed in [`../prereg_f_structure_generation.md`](../prereg_f_structure_generation.md)
and were written before any model existed. Do not change a threshold after seeing a model.

---

## The two services

| service | URL | what it needs | note |
|---|---|---|---|
| **3D-NuS-Qplex** | `https://project.iith.ac.in/3dnus/` (Qplex module) | sequence + a motif template | Stored models are deleted after a month — download immediately. Handles monomers, dimers, trimers, tetramers. |
| **G4Composer (web)** | RNApolis group, same group as ElTetrado | topology descriptor + sequence | Builds the mirror image on every run and picks handedness by energy. The CLI sibling `quadro` needs CYANA 2.1. |

Build **each sequence on both services** where both accept it. Two independent builders on the same
sequence is the only cheap check on builder-specific failure, and the gate script scores whatever
files are present.

---

## Part 1 — the 24 reference sequences (Gates 1 and 2)

These are deposited structures. **Build each from its sequence alone; do not open the deposited
coordinates first.** Gate 1 asks whether the builder recovers the known topology, so looking first
destroys the measurement.

**Save each model as `<PDBID>.pdb` in one directory.** The expected-topology column is the answer
key and is *not* given to the builder — select the topology the builder asks for from its own
default or template library, or where a builder demands one, use `parallel` for all of them and
record that you did. The gate is scored against the deposited class.

Full table with chain sequences, tetrad counts and lengths:
[`f3_gate_sample.csv`](f3_gate_sample.csv).

### Parallel references (8)

| PDB | nt | sequence |
|---|---|---|
| 2KQH | 21 | `CGGGCGGGCGCGAGGGAGGGT` |
| 2KYP | 21 | `CGGGCGGGCGCTAGGGAGGGT` |
| 2L88 | 20 | `GGGGCGGGGCGGGGCGGGGT` |
| 2MB2 | 18 | `TTGGGGGGGGGGGGGGGT` |
| 2N3M | 28 | `TGGTGGTGGTTGTTGTGGTGGTGGTGGT` |
| 7KBV | 22 | `TGAGGGTGGGTAGGGTGGGGAA` |
| 8RZX | 24 | `TGGGCGGGGCACAGGTGGGCGGGG` |
| 9WIH | 19 | `AAGGGTGGGTGGGTGGGAA` |

### Hybrid references (8)

| PDB | nt | sequence |
|---|---|---|
| 2HY9 | 26 | `AAAGGGTTAGGGTTAGGGTTAGGGAA` |
| 2JPZ | 26 | `TTAGGGTTAGGGTTAGGGTTAGGGTT` |
| 2MFU | 21 | `TGGGTTTGGGTTGGGTTTGGG` |
| 5MTA | 34 | `CAGGGTTAAGGGTATAACTTTAGGGGTTAGGGTT` |
| 5ZEV | 24 | `GGGTACCCGGGTGAGGTGCGGGGT` |
| 6KVB | 28 | `TGGTGGTGGTGGTTGTGGTGGTGGTTGT` |
| 7EL7 | 29 | `AGGGAGAGGAGAGCTCTGGGTTGGGTGGG` |
| 8PSI | 22 | `GGGTAGGGCGGCGGGGCAGGGT` |

### Antiparallel references (8)

| PDB | nt | sequence |
|---|---|---|
| 1C32 | 15 | `GGTTGGTGTGGTTGG` |
| 1I34 | 20 | `GGTTTTGGCAGGGTTTTGGT` |
| 2KM3 | 22 | `AGGGCTAGGGCTAGGGCTAGGG` |
| 2M6V | 19 | `GGGTTGGGTTTTGGGTGGG` |
| 2M6W | 24 | `GGGGTTGGGGTTTTGGGGAAGGGG` |
| 2MFT | 21 | `GGGTTTTGGGTGGGTTTTGGG` |
| 6GZN | 20 | `GGGTAGGGAGCGGGAGAGGG` |
| 7OQT | 20 | `GGCTTAGGCTTAGGCTTAGG` |

### How this sample was chosen, and why it is 24 and not 138

Drawn by [`../scripts/f3_draw_gate_sample.py`](../scripts/f3_draw_gate_sample.py) at **seed 0, 8 per
topology class, before any model existed.** Three reductions, each with a stated reason:

1. **138 classified → 107 non-redundant by sequence.** The raw RCSB pull is 22 % redundant: 156D's
   `GGGGTTTTGGGG` bimolecular molecule alone appears **nine** times, so a sample drawn from the raw
   set would have scored one molecule nine times. Granzhan & Mouawad reduced 353 structures to 218
   non-redundant sequences for the same reason.
2. **107 → 52 buildable.** One polymer chain and no modified residues. Modified guanines are
   excluded on the published reason — they force *syn* configurations and are the counterexample
   class in the loop-length rules — so a builder given the unmodified string cannot be fairly
   scored on them.
3. **52 → 24 drawn**, 8 per class, which is a hand-sized paste budget and leaves **16 non-parallel
   references** carrying Gate 1. The parallel-everything baseline scores **0 of 16** on that subset,
   so a generator that has learned nothing fails decisively at the 0.50 threshold.

### The limitation this sample cannot fix, stated plainly

**Every one of the 24 is DNA.** Of the 107 non-redundant references only **two** are RNA — 1MY9 and
2M18 — and both are parallel *and* multi-chain, so neither enters the buildable population. On this
pull there is **no non-parallel RNA quadruplex reference at all.**

That is consistent with the published picture rather than an artefact of the search: non-parallel RNA
quadruplexes are reported as overwhelmingly two-tetrad, 28 of 34, usually stabilised by a duplex or
by dimerisation. But it means **Gate 1 is a DNA measurement, and it transfers to this project's RNA
stratum only by assumption.** Any write-up that uses a Gate 1 pass to license an RNA receptor must
say so in the same sentence.

### Supplement — nine RNA references, a declared secondary (Amendment 2)

Added after the reference set was widened to the full 399-entry pull. **Reported separately from the
24 above and never pooled with them**; two non-parallel RNA references cannot pass or fail a 0.50
threshold, so no gate verdict is computed on this set. Build them if there is time after Part 2.

| PDB | topology | tetrads | nt | sequence |
|---|---|---|---|---|
| 8U5J | hybrid | 2 | 36 | `GUACGAAGGAAGGUUUGGUAUGUGGUAGAUUCGUAC` |
| 9HRF | hybrid | 2 | 70 | `GGGCGCAUUUUGGUAGGUCGGUCGCUGCUUCGGCAGUGAGGGGUAGGCAUUGCUGGCCUAGGGUGCCCUU` |
| **7SXP** | parallel | 3 | 22 | `UGUGGGAUGGGCGGGUCUGGGA` |
| 7PS8 | parallel | 3 | 23 | `CAGGGAGGUGUGGCCUGGGCGGG` |
| 7Q48 | parallel | 3 | 22 | `GGGCCAUUGGGUGGGAUCUGGG` |
| 7Q6L | parallel | 3 | 22 | `GGGCCAUAGGGUGGGAUCUGGG` |
| 7QA2 | parallel | 3 | 22 | `GGGCCAUGGGGUGGGAGCUGGG` |
| 8Q4O | parallel | 3 | 23 | `CGGUAGCGGGUAUGGGUCCGGGU` |
| 8TNS | parallel | 3 | 24 | `GUGUGUGUGUGUGUGUGUGUGUGU` |

**Build 7SXP first.** It is NRAS's own receptor in the decoy benchmark, so its core RMSD against the
deposited coordinates is a direct Gate 2 test on a receptor the benchmark actually uses — the single
most informative structure in either list. Note its deposited sequence here differs slightly from the
ROBIN NRAS construct in Part 2; build the sequence in this table for the reference test and the Part 2
sequence for the receptor.

---

## Part 2 — the project's own targets (Gate 3, and the one coverage gain)

Only **four** of the fifteen ROBIN quadruplex targets can be assigned a topology by the published
loop rules, and **three of those already have a deposited receptor in the benchmark**. So the entire
coverage gain from structure generation is **AKTIP**. Build these four anyway: three of them are
Gate 3, which is the gate the benchmark actually rests on.

| target | build it? | topology to select | nt | sequence |
|---|---|---|---|---|
| **AKTIP** | **yes — the only new target** | **parallel** (rule R1) | 19 | `GGGGUGGGGCGGGGCGGGG` |
| **MYC_Pu22** | yes — Gate 3 cell vs 6YY4 | parallel (R1) | 18 | `AGGGTGGGGAGGGTGGGG` |
| **NRAS** | yes — Gate 3 cell vs 7SXP | parallel (R1) | 21 | `UGUGGGAGGGGCGGGUCUGGG` |
| **VEGF** | yes — Gate 3 cell vs 2M27 | parallel (R1) | 22 | `CGGGGCGGGCCGGGGGCGGGGT` |

AKTIP and NRAS are **RNA**; MYC_Pu22 and VEGF are **DNA**. Select the right chemistry — a builder
that silently returns DNA for an RNA sequence fails Gate 2 for the wrong reason.

**Save these as `<TARGET>_gen_<builder>.pdb`**, e.g. `AKTIP_gen_qplex.pdb`, `NRAS_gen_g4composer.pdb`.
The `_gen_` token is what the Gate 3 scorer matches on.

### Do not build these eleven

| targets | why |
|---|---|
| EWSR1, MYB, MYCN, RB1, TERRA, Zika3PrimeUTR, Zika_NS5 | **NOT BUILDABLE** — no intramolecular four-tract G3 solution exists in the sequence. |
| BCL2 (loops 1\|3\|5), CKIT (1\|4\|4), KRAS (6\|4\|4), MTOR (5\|4\|2) | **UNASSIGNED** — the loop pattern is outside rules R1 and R2. Pre-registered as not built on a guessed topology. |

**One caveat on the UNASSIGNED four, which is the sharpest finding of this item.** ElTetrado on the
deposited CKIT structure 2O3M shows real loops of **1, 1, 2** and a *non-contiguous* G-tract — DG10
together with DG21–22 — which a greedy sequence scan cannot find. Given the deposited tract
assignment the same rules call CKIT parallel by R1, which is what 2O3M is. So **the rules are
conservative rather than wrong; the weak link is the sequence-only tract scan.** Re-assigning tracts
by enumeration rather than greedy scan would likely move some of these four into `parallel`, and
would restore CKIT and KRAS as Gate 3 cells. That is a separate, dated amendment, not something to
do while pasting sequences.

---

## Part 3 — scoring, once the files exist

```
python3 -I rerun_2026-12-23/scripts/f3_score_gates.py topology \
    <models_dir> \
    rerun_2026-12-23/structure_generation/f2_reference_topologies.csv \
    /home/yangmoshi/robin/struct_cache_g4 \
    rerun_2026-12-23/tables
```

```
python3 -I rerun_2026-12-23/scripts/f3_score_gates.py docking \
    phase3_structures_docking rerun_2026-12-23/tables
```

Gate 3 additionally needs the generated receptors prepped and docked through the committed Phase 3
path, with every parameter identical to the experimental cell. The scorer reports
`no generated cell yet` until that is done, which is its correct state tonight.

**The scorer is verified in both directions.** Fed five deposited structures as their own models it
returns 5/5 topology matches and **0.000 Å** core RMSD over 176–432 core atoms; fed deliberately
mismatched structures it returns 0/2 topology matches and **3.47 Å**, failing both gates. So a pass
is not an artefact of the alignment convention and a failure is not an artefact of the parser.
