# Phase 3 re-run — the one-page version

Plain-language notes, one or two sentences each. Every number, caveat and provenance tag is in
`results.md`; nothing is qualified here.

Figures: `panels/phase3_panel_rdock.png`, `panels/phase3_panel_pose.png`,
`panels/phase3_panel_phase4b.png`. The CSV behind each panel is named under it.

---

## Experiment 1 — rDock, the second scoring function

**What it was.** Re-ran the three docking targets with rDock, a program whose scoring function
was built for nucleic acids (the Vina family was not), keeping the original pass/fail bar.
**What it means.** The Phase 3 verdict is no longer "Vina can't do this" — it is "docking can't
do this", which is the stronger and more defensible claim for the board.

### Figure `phase3_panel_rdock.png`

**(a) Cavity volume found on each structure.**
Describes: how much pocket rDock's own pocket-finder detects on each quadruplex, next to the
non-quadruplex control.
Implies: three of six quadruplexes have no detectable pocket at all and the control has the
biggest one, which is the simplest explanation of why pocket-based docking fails on these
targets — and it is a positive finding the project can lead with.
CSV: `rdock/phase3_rdock_cavity_probe.csv`

**(b) AUROC for every docking cell, against the bar it had to beat.**
Describes: how well each program's score separates ROBIN binders from non-binders, with the
ligand-only Phase 2 bar as a dashed line and the chance band in grey.
Implies: no cell clears the bar and most sit inside the chance band, so the structural arm stays
closed to docking scores and Phase 4b keeps using geometry only.
CSV: `tables/phase3_rdock_gate.csv`, `tables/phase3_score_validation.csv`

**(c) The same cells as enrichment over their own hit rate.**
Describes: how much better than random guessing each cell's top of the list actually is.
Implies: the best cell is 1.12× and the decoy beats the real receptor, so there is no version of
this analysis where docking adds screening value — worth saying once, clearly, rather than
hedging.
CSV: `tables/phase3_rdock_gate.csv`

**(d) Do the two programs agree with each other, or with ligand size?**
Describes: rank correlation between rDock's and Vina's rankings, and between each and plain
heavy-atom count.
Implies: the two programs share at most a fifth of their variance and on CKIT point in opposite
directions, so "the docking score" is not one quantity — a useful cautionary slide, and the
reason the project does not rest anything on it.
CSV: `tables/phase3_rdock_agreement.csv`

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
