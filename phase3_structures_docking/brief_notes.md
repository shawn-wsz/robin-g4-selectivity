# Phase 3 re-run — the one-page version

Plain-language notes, one or two sentences each. Every number, caveat and provenance tag is in
`results.md`; nothing is qualified here.

Figures: `panels/phase3_panel_rdock.png`, `panels/phase3_panel_pose.png`,
`panels/phase3_panel_phase4b.png`. The CSV behind each panel is named under it.

**The one thing to know:** the gate still fails, but not cleanly — one of the five rDock gate cells passes,
and the thing that comes closest to passing everywhere is counting a molecule's atoms.

---

## Experiment 1 — rDock, the second scoring function

**What it was.** Re-ran the three docking targets with rDock, a program whose scoring function
was built for nucleic acids (the Vina family was not), keeping the original pass/fail bar.
**What it means.** Four of the five cells fail exactly as before, so the verdict is about docking and
not only about Vina — but **one cell passes** (KRAS on the mutant structure 6T2G), and the board
has to name it rather than claim a clean sweep. Preferring smaller molecules alone gets most of
the way to that same cell, which is the honest reading and is a better story than a clean
sweep would have been. Running that one cell again with a different random seed passes again,
so it is real and not a fluke of the search — but on the second seed "prefer smaller molecules"
scores the same as the docking score does.

### Figure `phase3_panel_rdock.png`

**(a) Cavity volume found on each structure.**
Describes: how much pocket rDock's own pocket-finder detects on each quadruplex, next to the
non-quadruplex control.
Implies: three of six quadruplexes have no detectable pocket at all, and the non-quadruplex
control has a bigger one than four of the six, which is the simplest explanation of why
pocket-based docking fails on these targets — and it is a positive finding the project can
lead with.
CSV: `rdock/phase3_rdock_cavity_probe.csv`

**(b) Do the two programs agree with each other, or with ligand size?**
Describes: rank correlation between rDock's and Vina's rankings, and between each and plain
heavy-atom count.
Implies: the two programs share at most a fifth of their variance and on CKIT point in opposite
directions, so "the docking score" is not one quantity — a useful cautionary slide, and the
reason the project does not rest anything on it.
CSV: `tables/phase3_rdock_agreement.csv`, `tables/phase3_rdock_controls.csv`

**(c) AUROC for every docking cell, against the bar it had to beat.**
Describes: how well each program's score separates ROBIN binders from non-binders, with the
ligand-only Phase 2 bar dashed, the chance band in grey, and an orange triangle for what you get
by simply preferring smaller molecules. The last three columns are the decoy receptor.
Implies: one gate cell of five clears the bar (KRAS/6T2G) and the rest sit in the chance band,
while the orange triangle clears the bar on TERRA where no docking score does — so docked-pose
scores stay out of Phase 4b as the working rule, with that one cell named as where a re-test
would start.
CSV: `tables/phase3_rdock_gate.csv`, `tables/phase3_score_validation.csv`

**(d) The same cells as enrichment over their own hit rate.**
Describes: how much better than random guessing each cell's top of the list actually is.
Implies: enrichment runs from 0.82× to 1.37×, and on two of the three targets the
non-quadruplex decoy beats the real receptor, so outside the one KRAS cell there is no version
of this where docking adds screening value.
CSV: `tables/phase3_rdock_gate.csv`

**Does the one passing cell survive a fake receptor?** Partly. The same KRAS compounds docked
into a non-quadruplex RNA score 0.518 against the real structure's 0.613 — the only pair in the
arm where the real quadruplex clearly wins — so the pass is not reproduced by docking into
something that is not a quadruplex. But the gap is still inside the error bar this phase set in
advance, and on CKIT and TERRA the decoy wins. Worth one sentence on the board, not a claim.
CSV: `tables/phase3_rdock_decoy.csv`

**Was the short search long enough?** Mostly. Running one cell with ten times the search gives
a slightly different order (correlation 0.78) and the same verdict, so the shortcut that made
this arm affordable is named as a limitation rather than brushed off.
CSV: `tables/phase3_rdock_replicates.csv`

**One sentence from the first run has to be narrowed.** Phase 3's sharpest line was "changing
what you dock into matters less than changing the scoring function". That is true of the Vina
programs and **not** of rDock, whose ranking changes a lot when the receptor changes — it just
still gets the answer wrong. The line now says "Vina", not "docking".

---

## Experiment 2 — does the pose hold up across structures?

**What it was.** Tagged where every ligand's best pose sits on each structure, then asked whether
two structures of the same target put the same ligand in the same place.
**What it means.** The pose half of Phase 3 is narrower than it looked: poses are consistent
*within* a structure, not *between* structures, so Phase 4b should build hypotheses from one
structure at a time and say so.

### Figure `phase3_panel_pose.png`

**(a) Where the top pose lands, per receptor.**
Describes: the share of each structure's ligands whose best pose contacts the tetrad face, a
loop, a flank or the backbone.
Implies: the receptor dictates the answer — 94% tetrad face on KRAS 7X8M, 0% on CKIT 4WO2 — so
any "ligands stack on tetrads" statement has to name the structure it came from.
CSV: `tables/phase3_region_occupancy.csv`

**(b) Agreement between two structures of the same target, against a shuffled control.**
Describes: how often the same ligand gets the same region tag on CKIT's two structures, beside
what you would get by shuffling which ligand is which.
Implies: 67% agreement versus a 68% shuffled baseline means the per-ligand placement carries no
information across structures, which is a prediction this project made in advance and reports as
failed.
CSV: `tables/phase3_pose_stability.csv`

---

## Experiment 3 — Phase 4b region tags

**What it was.** Compared where ROBIN's real binders are placed against where non-binders are
placed, on each validated structure — as a source of hypotheses, never as evidence.
**What it means.** Nothing about pose location distinguishes a binder from a non-binder, so
Phase 4b's leads have to come from the ligand chemistry or from real structural tools, not from
docked poses.

### Figure `phase3_panel_phase4b.png`

**Region occupancy, binders against non-binders.**
Describes: for each structure, the share of binders and of non-binders whose best pose sits in
each region, with the gap in percentage points.
Implies: the two classes land in the same places to within 10 points (0.2 points on KRAS), which
closes the cheapest route to a mechanism claim and points Phase 4b at the one odd gap, TERRA's
flank, with a proper tool.
CSV: `tables/phase3_region_occupancy.csv`
