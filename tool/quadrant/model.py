"""The scoring core: the committed term curves, reconstructed as a working model.

An explainable boosting machine is a sum of one-dimensional step functions, so the table of
curves this repository already ships **is** the fitted model. `model/curves.csv` is a verbatim
copy of `rerun_2026-12-23/tables/s1_ebm_curves.csv`, one row per (term, left bin edge, score);
scoring a compound is computing its 224 terms, looking each one up in its own curve, and adding
the 224 numbers. Nothing is refitted here and `interpret` is not a dependency of the tool.

**What the reconstruction reproduces, and what it does not.**
`tests/test_reconstruction.py` fits a fresh boosting machine, exports its curves the way
`s1_spine.py` exports them, and reconstructs them through this module. Every per-term
contribution equals `interpret`'s own `eval_terms` **exactly**, and the summed prediction
matches the model's `decision_function` to about 2e-15, the two differing only in the order
224 numbers are added. The exported table carries no intercept, so what this module computes
is the fitted log-odds **less one additive constant that is the same for every compound**. Every ordering, ranking, percentile and term contribution is therefore exact, and
only an absolute calibrated probability is not available; the constant is not recoverable from
the committed tables, and is not guessed at. Scores are reported as a library percentile, which
is what a screening tool ranks on anyway.

The curves come from the fit on the 19,032-row F-RNA-vs-silent cell (604 positives, base rate
0.0317), which is the cell `s1_spine.py` exports curves from. The project's headline AUROC of
0.6969 belongs to the 438-row backbone-matched primary cell under nested block selection, and
is a statement about that cell, not about this scorer's own accuracy.
"""
from __future__ import annotations

import csv
import math
import os
from dataclasses import dataclass, field

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MODEL_DIR = os.path.join(os.path.dirname(HERE), "model")

#: where the planarity curve crosses zero, measured in the run (rerun_2026-12-23)
PBF_CROSSING_A = 0.758


@dataclass
class Curve:
    """One term's step function: `scores[i]` applies on `[edges[i], edges[i+1])`."""

    term: str
    edges: np.ndarray
    scores: np.ndarray

    def bin_of(self, x: float) -> int:
        """The bin a value falls in, clamped to the end bins as the fitted model clamps."""
        return int(np.clip(np.searchsorted(self.edges, x, side="right") - 1,
                           0, len(self.scores) - 1))

    def contribution(self, x: float) -> float:
        return float(self.scores[self.bin_of(x)])

    @property
    def span(self) -> float:
        return float(self.scores.max() - self.scores.min())

    def as_steps(self, max_points: int = 400):
        """(x, y) suitable for a step plot, thinned to at most `max_points` changes."""
        xs, ys = self.edges, self.scores
        if len(ys) <= max_points:
            return xs.copy(), ys.copy()
        keep = np.unique(np.concatenate([
            [0, len(ys) - 1],
            np.linspace(0, len(ys) - 1, max_points).astype(int),
            # always keep the bins where the curve actually moves the most
            np.argsort(np.abs(np.diff(ys, prepend=ys[0])))[-max_points // 4:],
        ]))
        keep.sort()
        return xs[keep].copy(), ys[keep].copy()


@dataclass
class TermContribution:
    term: str
    value: float
    contribution: float
    importance: float = 0.0
    direction: str = ""
    curve: Curve | None = field(default=None, repr=False)


@dataclass
class Score:
    """What the model says about one compound."""

    smiles: str
    logit_offset: float
    contributions: list[TermContribution]
    terms: dict[str, float]
    heavy_atoms: float
    percentile: float | None = None
    library_rank: int | None = None
    library_size: int | None = None

    def top(self, n: int = 4, pushing: str | None = None) -> list[TermContribution]:
        """The terms that moved this compound's score most, largest first."""
        cs = self.contributions
        if pushing == "up":
            cs = [c for c in cs if c.contribution > 0]
        elif pushing == "down":
            cs = [c for c in cs if c.contribution < 0]
        return sorted(cs, key=lambda c: -abs(c.contribution))[:n]


class Model:
    """The additive model, loaded from the committed curve table."""

    def __init__(self, curves: dict[str, Curve], importance: dict[str, float],
                 reference: np.ndarray | None = None, fit_cell: str = ""):
        self.curves = curves
        self.importance = importance
        self.reference = reference
        self.fit_cell = fit_cell
        self.term_names = list(curves)

    # ------------------------------------------------------------------ loading
    @classmethod
    def load(cls, model_dir: str | None = None) -> "Model":
        d = model_dir or MODEL_DIR
        curves: dict[str, list[tuple[float, float]]] = {}
        with open(os.path.join(d, "curves.csv")) as fh:
            for row in csv.DictReader(fh):
                curves.setdefault(row["term"], []).append(
                    (float(row["x"]), float(row["score"])))
        built = {}
        for term, pairs in curves.items():
            edges = np.array([p[0] for p in pairs], dtype=float)
            scores = np.array([p[1] for p in pairs], dtype=float)
            order = np.argsort(edges, kind="stable")
            built[term] = Curve(term, edges[order], scores[order])

        importance: dict[str, float] = {}
        imp_path = os.path.join(d, "term_importance.csv")
        if os.path.exists(imp_path):
            with open(imp_path) as fh:
                for row in csv.DictReader(fh):
                    importance[row["term"]] = float(row["importance"])

        # the score distribution to rank against, read from the one library artefact
        reference = None
        lib_path = os.path.join(d, "library.npz")
        if os.path.exists(lib_path):
            with np.load(lib_path, allow_pickle=True) as lib:
                sc = lib["score"]
                keep = lib["scored"] if "scored" in lib.files else np.isfinite(sc)
                reference = np.sort(sc[keep].astype(float))

        fit_cell = ""
        meta = os.path.join(d, "FIT_CELL.txt")
        if os.path.exists(meta):
            fit_cell = open(meta).read().strip()
        return cls(built, importance, reference, fit_cell)

    # ------------------------------------------------------------------ scoring
    def score_terms(self, values: dict[str, float], smiles: str = "") -> Score:
        """Score a compound from its already-computed terms."""
        contributions = []
        total = 0.0
        for term, curve in self.curves.items():
            x = values[term]
            c = curve.contribution(x)
            total += c
            contributions.append(TermContribution(
                term=term, value=float(x), contribution=c,
                importance=self.importance.get(term, 0.0),
                direction="towards quadruplex binding" if c > 0 else "away from it",
                curve=curve,
            ))
        s = Score(smiles=smiles, logit_offset=total, contributions=contributions,
                  terms=dict(values), heavy_atoms=float(values.get("heavy_atoms", float("nan"))))
        if self.reference is not None and len(self.reference):
            rank = int(np.searchsorted(self.reference, total, side="right"))
            s.library_rank = len(self.reference) - rank + 1
            s.library_size = len(self.reference)
            s.percentile = 100.0 * rank / len(self.reference)
        return s

    def score_smiles(self, smiles: str) -> Score:
        from . import terms as T
        values = T.compute(smiles, self.term_names)
        return self.score_terms(values, smiles=smiles)

    # ------------------------------------------------------------------ helpers
    def curve_of(self, term: str) -> Curve:
        return self.curves[term]

    def enrichment_at(self, fraction: float) -> float | None:
        """Not computed here — the tool reports rank, and enrichment belongs to T1."""
        return None


def sigmoid(x: float) -> float:
    return 1.0 / (1.0 + math.exp(-x))
