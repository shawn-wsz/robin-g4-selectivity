"""The 224 named terms the model reads, computed from a SMILES string.

207 of them are RDKit 2D descriptors, selected **by name** from `Descriptors.descList` so that
a newer RDKit (which ships more) still yields exactly the terms the model was fitted on. The
other 17 are the intensive shape and planarity terms of
`rerun_2026-12-23/scripts/s1_intensive_features.py`, reproduced here formula for formula;
`heavy_atoms` is carried alongside as the floor those terms must clear and is **not** a term.

Two conventions are load-bearing and are stated wherever a number from here is reported:

* **Salt handling** — the largest fragment is chosen before anything else (README standing
  rule 7). A multi-fragment SMILES is scored as its parent.
* **Conformer** — ETKDGv3 with `randomSeed = 0xC0FFEE` and up to 200 iterations, falling back
  to random coordinates, then MMFF94 optimisation for up to 200 steps. The same seed as the
  fitted features, so a compound scored here gets the conformer it would have got in the fit.
"""
from __future__ import annotations

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors, Descriptors3D, rdMolDescriptors, rdFreeSASA
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

CONFORMER_SEED = 0xC0FFEE

#: the intensive block, in the order `s1_intensive_features.py` writes it
INTENSIVE_NAMES = [
    "npr1", "npr2",
    "spherocity", "asphericity", "eccentricity",
    "pbf_per_heavy",
    "pbf",
    "aromatic_frac",
    "ring_frac",
    "largest_fused_frac",
    "rotb_per_heavy",
    "hbd_per_heavy", "hba_per_heavy",
    "sp3_frac",
    "aromatic_sasa_frac",
    "radius_gyr_per_heavy",
    "tpsa_per_heavy",
]
#: computed, reported, never scored
FLOOR_NAME = "heavy_atoms"

_chooser = rdMolStandardize.LargestFragmentChooser()
_DESC = {name: fn for name, fn in Descriptors.descList}


class TermError(ValueError):
    """A compound the term engine cannot describe — reported, never guessed at."""


def parent_mol(smiles: str):
    """Parse a SMILES and keep its largest fragment (README standing rule 7)."""
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        raise TermError("RDKit could not parse that SMILES")
    try:
        m = _chooser.choose(m)
    except Exception as exc:  # pragma: no cover - RDKit internal failure
        raise TermError(f"could not take the largest fragment: {exc}") from exc
    if m is None or m.GetNumHeavyAtoms() < 1:
        raise TermError("no heavy atoms after taking the largest fragment")
    return m


def embed(mol):
    """Return the molecule with explicit hydrogens and one optimised conformer."""
    mh = Chem.AddHs(mol)
    p = AllChem.ETKDGv3()
    p.randomSeed = CONFORMER_SEED
    p.maxIterations = 200
    if AllChem.EmbedMolecule(mh, p) != 0:
        p.useRandomCoords = True
        if AllChem.EmbedMolecule(mh, p) != 0:
            raise TermError("no 3D conformer could be embedded")
    try:
        AllChem.MMFFOptimizeMolecule(mh, maxIters=200)
    except Exception:
        pass
    return mh


def _largest_fused_fraction(m) -> float:
    rings = [set(r) for r in m.GetRingInfo().AtomRings()]
    if not rings:
        return 0.0
    merged: list[set] = []
    for r in rings:
        hit = [g for g in merged if g & r]
        for g in hit:
            merged.remove(g)
        new = set(r)
        for g in hit:
            new |= g
        merged.append(new)
    return max(len(g) for g in merged) / m.GetNumHeavyAtoms()


def intensive_terms(mol, mh) -> dict[str, float]:
    """The 17 intensive terms plus the heavy-atom floor, from a molecule and its conformer."""
    nh = mol.GetNumHeavyAtoms()
    pbf = rdMolDescriptors.CalcPBF(mh)
    arom = sum(1 for a in mol.GetAtoms() if a.GetIsAromatic())
    inring = sum(1 for a in mol.GetAtoms() if a.IsInRing())
    radii = rdFreeSASA.classifyAtoms(mh)
    total = rdFreeSASA.CalcSASA(mh, radii)
    arom_sasa = 0.0
    for a in mh.GetAtoms():
        if a.GetAtomicNum() > 1 and a.GetIsAromatic():
            try:
                arom_sasa += float(a.GetProp("SASA"))
            except KeyError:
                pass
    values = [
        Descriptors3D.NPR1(mh), Descriptors3D.NPR2(mh),
        Descriptors3D.SpherocityIndex(mh), Descriptors3D.Asphericity(mh),
        Descriptors3D.Eccentricity(mh),
        pbf / nh, pbf,
        arom / nh, inring / nh, _largest_fused_fraction(mol),
        rdMolDescriptors.CalcNumRotatableBonds(mol) / nh,
        rdMolDescriptors.CalcNumHBD(mol) / nh, rdMolDescriptors.CalcNumHBA(mol) / nh,
        rdMolDescriptors.CalcFractionCSP3(mol),
        (arom_sasa / total) if total > 0 else 0.0,
        Descriptors3D.RadiusOfGyration(mh) / nh,
        rdMolDescriptors.CalcTPSA(mol) / nh,
    ]
    out = {n: float(v) for n, v in zip(INTENSIVE_NAMES, values)}
    out[FLOOR_NAME] = float(nh)
    return out


def descriptor_terms(mol, names) -> dict[str, float]:
    """RDKit 2D descriptors, selected by name."""
    out = {}
    for n in names:
        fn = _DESC.get(n)
        if fn is None:
            raise TermError(
                f"this RDKit build has no descriptor named {n!r}; the model was fitted with it"
            )
        try:
            out[n] = float(fn(mol))
        except Exception:
            out[n] = float("nan")
    return out


def compute(smiles: str, names, mol=None, mh=None) -> dict[str, float]:
    """Every term in `names` for one SMILES, plus `heavy_atoms`.

    `names` is the model's own term list, so a term the model does not use is never computed
    and a term it does use is never silently missing.
    """
    mol = parent_mol(smiles) if mol is None else mol
    need_3d = any(n in INTENSIVE_NAMES for n in names)
    if mh is None and need_3d:
        mh = embed(mol)
    wanted = set(names)
    out: dict[str, float] = {}
    if need_3d:
        out.update({k: v for k, v in intensive_terms(mol, mh).items()
                    if k in wanted or k == FLOOR_NAME})
    else:
        out[FLOOR_NAME] = float(mol.GetNumHeavyAtoms())
    out.update(descriptor_terms(mol, [n for n in names if n not in INTENSIVE_NAMES]))
    missing = [n for n in names if n not in out]
    if missing:
        raise TermError(f"{len(missing)} terms could not be computed, first: {missing[0]}")
    bad = [n for n in names if not np.isfinite(out[n])]
    if bad:
        raise TermError(f"{len(bad)} terms came out non-finite, first: {bad[0]}")
    return out
