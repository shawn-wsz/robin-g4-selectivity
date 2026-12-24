"""One call, one compound, everything the tool has to say about it.

This is what both the command line and the web interface go through, so a number on the screen
and a number in a batch file are produced by the same code path.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

from . import glossary
from .branding import NAME
from .domain import FLOOR, Library, Verdict
from .model import Model
from .terms import TermError, compute, embed, parent_mol


@dataclass
class Assessment:
    smiles: str
    ok: bool
    error: str = ""
    score: Any = None                 # quadrant.model.Score
    verdict: Verdict | None = None
    mol: Any = field(default=None, repr=False)
    mol_with_hs: Any = field(default=None, repr=False)
    library_member: str | None = None

    # -------------------------------------------------------------- readable output
    def headline(self) -> str:
        if not self.ok:
            return f"Not scored — {self.error}"
        if self.verdict is not None and not self.verdict.in_domain:
            return "Out of domain — this compound is not scored"
        p = self.score.percentile
        if p is None:
            return f"Score {self.score.logit_offset:+.3f} (no library reference loaded)"
        return (f"Ranks {self.score.library_rank:,} of {self.score.library_size:,} "
                f"scorable screened compounds — top {100 - p:.1f}%")

    def lines(self, n_terms: int = 4) -> list[str]:
        out = [f"{NAME}  {self.smiles}", "  " + self.headline()]
        if not self.ok:
            return out
        if self.verdict is not None:
            out.append("  " + self.verdict.sentence)
        if self.library_member:
            out.append(f"  Already in the screen as {self.library_member}, so its ROBIN call "
                       f"is evidence, not a prediction.")
        out.append(f"  Flatness {self.score.terms['pbf']:.3f} Å "
                   f"({'below' if self.score.terms['pbf'] < 0.758 else 'above'} the 0.758 Å "
                   f"crossing), {int(self.score.heavy_atoms)} heavy atoms")
        if self.verdict is not None and not self.verdict.in_domain:
            out.append("  The terms below are what the model read. They are reported so the "
                       "refusal can be checked, not as a prediction.")
        out.append(f"  Terms that moved it most, of {len(self.score.contributions)}:")
        for c in self.score.top(n_terms):
            out.append(f"    {c.contribution:+.3f}  {glossary.label(c.term):<48s} "
                       f"= {c.value:.4g}")
        return out

    def as_dict(self, n_terms: int = 4) -> dict:
        d: dict[str, Any] = {"smiles": self.smiles, "ok": self.ok, "error": self.error,
                             "headline": self.headline()}
        if not self.ok:
            return d
        # A refused compound carries no score, percentile or rank in the machine-readable
        # output, so nothing downstream can rank one by accident.
        refused = self.verdict is not None and not self.verdict.in_domain
        d["score"] = None if refused else round(self.score.logit_offset, 6)
        d["percentile"] = (None if refused or self.score.percentile is None
                           else round(self.score.percentile, 3))
        d["library_rank"] = None if refused else self.score.library_rank
        d["library_size"] = self.score.library_size
        d["heavy_atoms"] = self.score.heavy_atoms
        d["pbf_angstrom"] = round(self.score.terms["pbf"], 4)
        d["library_member"] = self.library_member
        if self.verdict is not None:
            d["in_domain"] = self.verdict.in_domain
            d["nearest_tanimoto"] = round(self.verdict.nearest_tanimoto, 4)
            d["nearest_name"] = self.verdict.nearest_name
            d["nearest_is_robin_hit"] = self.verdict.nearest_is_robin_hit
            d["domain_floor"] = self.verdict.floor
        d["top_terms"] = [{
            "term": c.term, "readable": glossary.short(c.term),
            "meaning": glossary.sentence(c.term),
            "value": round(c.value, 6), "contribution": round(c.contribution, 6),
        } for c in self.score.top(n_terms)]
        return d


class Tool:
    """The model, the library and the conventions, loaded once."""

    def __init__(self, model_dir: str | None = None, floor: float = FLOOR,
                 require_library: bool = False):
        self.model = Model.load(model_dir)
        self.floor = floor
        try:
            self.library: Library | None = Library(model_dir)
        except FileNotFoundError:
            if require_library:
                raise
            self.library = None

    def assess(self, smiles: str, check_membership: bool = False) -> Assessment:
        smiles = smiles.strip()
        if not smiles:
            return Assessment(smiles, False, "empty input")
        try:
            mol = parent_mol(smiles)
            mh = embed(mol)
            values = compute(smiles, self.model.term_names, mol=mol, mh=mh)
        except TermError as exc:
            return Assessment(smiles, False, str(exc))
        score = self.model.score_terms(values, smiles=smiles)
        verdict = self.library.verdict(mol, self.floor) if self.library else None
        member = (self.library.is_member(smiles)
                  if (check_membership and self.library) else None)
        return Assessment(smiles, True, "", score, verdict, mol, mh, member)
