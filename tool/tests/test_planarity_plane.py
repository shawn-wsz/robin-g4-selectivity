"""The plane the tool draws is the plane the model's `pbf` term measures.

Plan v7 T2 chose the planarity rendering over per-atom attribution because it is exact rather
than attributed, and that only holds if the best-fit plane drawn in `figures.plane_of_best_fit`
is the one RDKit's `CalcPBF` averages distances from. This test requires the mean absolute atom
distance from the drawn plane to equal `CalcPBF` to six decimal places, over molecules spanning
flat aromatics to saturated rings — and records that the fit runs over every atom including
hydrogens, which is what `CalcPBF` does and is not obvious from its name.
"""
import os
import sys

import numpy as np
from rdkit.Chem import rdMolDescriptors

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from quadrant import terms as T  # noqa: E402
from quadrant.figures import plane_of_best_fit  # noqa: E402

CASES = {
    "fluorene": "c1ccc2c(c1)ccc1ccccc12",
    "anthraquinone": "O=C1c2ccccc2C(=O)c2ccccc21",
    "berberine": "COc1ccc2cc3[n+](cc2c1OC)CCc1cc2c(cc1-3)OCO2",
    "cyclohexane": "C1CCCCC1",
    "a flexible chain": "CCCCCCCCCCCC",
    "cholesterol-like": "CC(C)CCCC(C)C1CCC2C1(C)CCC1C2CC=C2CC(O)CCC12C",
}


def test_plane_matches_rdkit_pbf():
    for name, smi in CASES.items():
        mol = T.parent_mol(smi)
        mh = T.embed(mol)
        _, _, _, dist = plane_of_best_fit(mh)
        mine = float(np.abs(dist).mean())
        theirs = float(rdMolDescriptors.CalcPBF(mh))
        print(f"{name:18s} drawn plane {mine:.6f} Å   CalcPBF {theirs:.6f} Å")
        assert abs(mine - theirs) < 1e-6, (name, mine, theirs)


def test_pbf_counts_hydrogens():
    """Heavy atoms alone give a different number, so the convention has to be stated."""
    mol = T.parent_mol(CASES["cyclohexane"])
    mh = T.embed(mol)
    pos = mh.GetConformer().GetPositions()
    heavy = np.array([a.GetAtomicNum() > 1 for a in mh.GetAtoms()])
    p = pos[heavy] - pos[heavy].mean(0)
    n = np.linalg.svd(p, full_matrices=False)[2][-1]
    heavy_only = float(np.abs(p @ n).mean())
    all_atoms = float(rdMolDescriptors.CalcPBF(mh))
    print(f"cyclohexane: heavy atoms only {heavy_only:.4f} Å, every atom {all_atoms:.4f} Å")
    assert abs(heavy_only - all_atoms) > 0.1


if __name__ == "__main__":
    test_plane_matches_rdkit_pbf()
    test_pbf_counts_hydrogens()
    print("both pass")
