# QUADRANT — QUADRuplex selectivity by Additive Named Terms

An interpretable model of quadruplex-versus-other-fold selectivity, trained on an unbiased
screen. Paste a SMILES, get back where the compound ranks among the 24,572 screened compounds,
whether the model has any business scoring it at all, which named physical terms drove the
answer, and the compound's own flatness drawn against the curve the model learned.

Plan v7 T2 and T3. The name was chosen by the project owner on 2026-12-24 and is used in every
file and caption from here.

```bash
pip install -r tool/requirements.txt
cd tool
python3 -m quadrant app                                  # the interface, at 127.0.0.1:8765
python3 -m quadrant score "COc1ccc2cc3[n+](cc2c1OC)CCc1cc2c(cc1-3)OCO2"
python3 -m quadrant score "<smiles>" --figures out/      # the two renderings as PNGs
python3 -m quadrant batch compounds.smi -o ranked.csv    # a whole list, ranked
```

RDKit, NumPy and Matplotlib are the whole dependency list. The interface is Python's own
`http.server`, so there is no web framework to install, it listens on the loopback address only,
and nothing it computes leaves the machine. A laptop scores a compound in about a quarter of a
second, most of which is embedding the conformer.

---

## What it reports, and why it reports that

**A rank, not a probability.** The model is an explainable boosting machine, which is a sum of
one-dimensional step functions, so `rerun_2026-12-23/tables/s1_ebm_curves.csv` — copied here as
`model/curves.csv` — **is** the fitted model rather than a picture of it. Scoring a compound is
computing its 224 terms, looking each one up in its own curve, and adding the 224 numbers.
`tests/test_reconstruction.py` holds that lookup against `interpret`'s own `eval_terms` on a
freshly fitted model: every per-term contribution matches **exactly**, and the summed prediction
matches the model's `decision_function` to about 2 × 10⁻¹⁵, the two differing only in the order
the numbers are added.

The exported table carries no intercept, and the same test shows the intercept is not the
base-rate logit, so it cannot be reconstructed from what this repository holds. What the tool
computes is therefore the fitted log-odds **less one additive constant that is the same for every
compound**. Every ranking, percentile and term contribution is unaffected; only an absolute
calibrated probability is unavailable, and it is not guessed at. The tool reports a rank against
the screened library, which is what a screening tool ranks on anyway.

**The cell the curves come from.** The fit is the 19,032-row F-RNA-vs-silent cell, 604 positives,
base rate 0.0317 — the cell `s1_spine.py` exports curves from. The project's headline AUROC of
0.6969 belongs to the 438-row backbone-matched primary cell under nested block selection and is
a statement about that cell, not about this scorer.

**A refusal when the compound is out of domain.** The floor is the project's 0.4 Tanimoto rule
(README standing rules 6 and 7), which is permissive rather than strict: on the library's own
leave-one-out nearest-neighbour distribution 0.4 sits at the 8.7th percentile. Below it the tool
prints a refusal and no score. Of the nine published G-quadruplex ligands the project has
resolved SMILES for, four are in domain and five are refused.

**Named terms with their curves.** Each of the 224 terms has a plain-language reading in
`quadrant/glossary.py`, so a reader who has never met `PEOE_VSA7` is told it is the
solvent-accessible surface carried by atoms in the seventh partial-charge bin.

---

## The two renderings

**Planarity** (`figures.planarity_figure`) — the compound's own conformer projected face on and
edge on against its plane of best fit, every atom coloured by its signed distance from that
plane, and the compound's `pbf` value marked on the model's planarity curve against the 0.758 Å
crossing. Plan v7 chose this over per-atom sensitivity because it is exact rather than
attributed: `tests/test_planarity_plane.py` requires the mean absolute atom distance from the
drawn plane to equal RDKit's own `CalcPBF` to six decimal places, over molecules from fluorene to
cholesterol. The edge-on panel is drawn to scale, so a flat molecule looks flat.

The plane fit runs over **every atom including hydrogens**, which is what `CalcPBF` does and what
the fitted feature used; on cyclohexane the heavy-atom-only plane gives 0.226 Å against 0.573 Å,
so the convention is not cosmetic and the figure states it.

**The per-compound explanation** (`figures.explanation_figure`) — the three or four terms that
moved this compound's score most, each as its own curve with the compound's position on it, the
contribution in the panel title, and a note on the figure of how much of the total those terms
account for. Phase 4b's prereg §5 bars Phase 4c, and that bar covers attribution over docked
contact features, which are dead; these are ligand features and an exact decomposition of an
additive model rather than an attribution method, so nothing is being revived.

Both renderings take `preset="poster"` for print sizes.

---

## Layout

| path | what it is |
|---|---|
| `quadrant/terms.py` | the 224 named terms from a SMILES, formula for formula with the fitted features |
| `quadrant/model.py` | the curve table loaded as a working model |
| `quadrant/domain.py` | the applicability check and nearest-neighbour lookup |
| `quadrant/glossary.py` | a plain-language reading for every term |
| `quadrant/figures.py` | the two renderings |
| `quadrant/report.py` | one call per compound, used by both the CLI and the interface |
| `quadrant/app.py` | the interface |
| `model/curves.csv` | verbatim copy of `rerun_2026-12-23/tables/s1_ebm_curves.csv` |
| `model/library.npz` | the screened library: names, SMILES, ECFP4, scores, ROBIN calls |
| `scripts/build_library_reference.py` | rebuilds `model/library.npz` from the raw ROBIN repository |
| `tests/` | the reconstruction, the plane, and the whole tool on nine published ligands |

## Rebuilding the library reference

`model/library.npz` is the only generated artefact. It is rebuilt from the public ROBIN
repository and nothing else:

```bash
git clone https://github.com/ky66/ROBIN.git data/ROBIN
OMP_NUM_THREADS=1 python3 -I tool/scripts/build_library_reference.py data/ROBIN tool/model 4
```

About ten minutes on four cores, almost all of it conformer embedding. A compound whose
conformer fails still joins the applicability-domain reference, because refusing to score it is
no reason to pretend the screen never held it.

**Salt handling.** The largest fragment is taken on **both** sides before fingerprinting, which
is README standing rule 7. Phase 5b's committed table desalted the query ligand only and
fingerprinted the library as deposited; that moves BRACO-19 and pyridostatin, the two salt
entries among the published ligands, in the third decimal and changes no in-domain verdict.
Seven of the nine reproduce Phase 5b's Tanimoto exactly.

## Running the tests

```bash
python3 tool/tests/test_planarity_plane.py
python3 tool/tests/test_end_to_end.py
python3 tool/tests/test_reconstruction.py     # needs interpret-core, which the tool does not
```
