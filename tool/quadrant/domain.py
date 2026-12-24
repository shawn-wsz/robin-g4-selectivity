"""The applicability domain: when the tool refuses to score a compound, and why.

The floor is the project's 0.4 Tanimoto rule (README standing rules 6 and 7), which is
permissive rather than strict — on the library's own leave-one-out nearest-neighbour
distribution 0.4 sits at the 8.7th percentile, so it excludes only compounds further from
ROBIN's chemistry than 91.3 % of ROBIN is from itself. The reference is the whole 24,572-compound
library, fingerprinted as ECFP4 (Morgan r = 2, 2048 bits) on the largest fragment, which is the
convention every Tanimoto number in this project uses.

A verdict here does not change a score. It says whether the score should be believed, and the
tool prints the refusal rather than hiding it.
"""
from __future__ import annotations

import os
from dataclasses import dataclass

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator

from .model import MODEL_DIR

RDLogger.DisableLog("rdApp.*")

#: README standing rule 6
FLOOR = 0.4

_POPCOUNT = np.array([bin(i).count("1") for i in range(256)], dtype=np.uint16)
_gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


@dataclass
class Verdict:
    in_domain: bool
    nearest_tanimoto: float
    nearest_name: str
    nearest_smiles: str
    nearest_is_robin_hit: bool | None
    floor: float = FLOOR
    library_size: int = 0

    @property
    def sentence(self) -> str:
        if self.in_domain:
            return (f"In domain: the nearest of the {self.library_size:,} screened compounds "
                    f"is {self.nearest_name} at Tanimoto {self.nearest_tanimoto:.3f}, "
                    f"above the {self.floor} floor.")
        return (f"Out of domain — not scored. The nearest of the {self.library_size:,} "
                f"screened compounds is {self.nearest_name} at Tanimoto "
                f"{self.nearest_tanimoto:.3f}, "
                f"below the {self.floor} floor, so this compound is further from the screen's "
                f"chemistry than the model has evidence for.")


def fingerprint(mol) -> np.ndarray:
    """Packed ECFP4 of a molecule whose largest fragment has already been taken."""
    bits = _gen.GetFingerprintAsNumPy(mol).astype(np.uint8)
    return np.packbits(bits)


class Library:
    """The screened library, as a reference for the domain check and for neighbours."""

    def __init__(self, path: str | None = None):
        p = os.path.join(path or MODEL_DIR, "library.npz")
        if not os.path.exists(p):
            raise FileNotFoundError(
                f"{p} is missing — run tool/scripts/build_library_reference.py first")
        d = np.load(p, allow_pickle=True)
        self.name = d["name"].astype(str)
        self.smiles = d["smiles"].astype(str)
        self.score = d["score"]
        # a compound whose 3D conformer failed still belongs to the domain reference
        self.scored = d["scored"] if "scored" in d.files else np.isfinite(d["score"])
        self.g4_hit = d["g4_hit"]
        self.g4_known = d["g4_known"]
        self.fp = d["fp"]
        self.popcount = _POPCOUNT[self.fp].sum(axis=1).astype(np.float32)

    def __len__(self) -> int:
        return len(self.name)

    def tanimoto(self, packed: np.ndarray) -> np.ndarray:
        inter = _POPCOUNT[self.fp & packed[None, :]].sum(axis=1).astype(np.float32)
        qn = float(_POPCOUNT[packed].sum())
        union = self.popcount + qn - inter
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(union > 0, inter / union, 0.0)

    def verdict(self, mol, floor: float = FLOOR) -> Verdict:
        t = self.tanimoto(fingerprint(mol))
        j = int(np.argmax(t))
        return Verdict(
            in_domain=bool(t[j] >= floor),
            nearest_tanimoto=float(t[j]),
            nearest_name=str(self.name[j]),
            nearest_smiles=str(self.smiles[j]),
            nearest_is_robin_hit=(bool(self.g4_hit[j]) if self.g4_known[j] else None),
            floor=floor, library_size=len(self),
        )

    def neighbours(self, mol, k: int = 5):
        t = self.tanimoto(fingerprint(mol))
        idx = np.argsort(-t)[:k]
        return [{
            "name": str(self.name[i]), "smiles": str(self.smiles[i]),
            "tanimoto": float(t[i]),
            "score": (float(self.score[i]) if self.scored[i] else None),
            "robin_quadruplex_hit": (bool(self.g4_hit[i]) if self.g4_known[i] else None),
        } for i in idx]

    def is_member(self, smiles: str) -> str | None:
        """The library name of this exact compound, if the screen already holds it."""
        m = Chem.MolFromSmiles(smiles)
        if m is None:
            return None
        canon = Chem.MolToSmiles(m)
        for i, s in enumerate(self.smiles):
            mm = Chem.MolFromSmiles(str(s))
            if mm is not None and Chem.MolToSmiles(mm) == canon:
                return str(self.name[i])
        return None
