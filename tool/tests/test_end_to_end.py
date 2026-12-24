"""The whole tool, on the nine published G-quadruplex ligands the project has resolved SMILES for.

This is a self-check of the tool, not a phase result: it proves that a SMILES goes in and a
rank, a domain verdict, named terms and two figures come out, and it holds the domain verdicts
against `phase5b_external_validation/tables/phase5b_ligand_domain.csv`, which computed the same
Tanimotos independently.

One convention differs on purpose. Phase 5b desalted the query ligand and fingerprinted the
library as deposited; the tool desalts both sides, which is README standing rule 7. That moves
BRACO-19 and pyridostatin — the two salt entries — in the third decimal and changes no verdict.

    python3 tool/tests/test_end_to_end.py [--write tool/tests/published_ligands.csv]
"""
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
LIGANDS = os.path.join(REPO, "phase5b_external_validation", "tables",
                       "phase5b_published_ligands.csv")
PHASE5B = os.path.join(REPO, "phase5b_external_validation", "tables",
                       "phase5b_ligand_domain.csv")
#: the two salt entries, where the tool's both-sides desalting parts from Phase 5b's
SALT_ENTRIES = {"BRACO-19", "pyridostatin"}


def _rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh))


def test_published_ligands(write=None):
    from quadrant.glossary import short
    from quadrant.report import Tool

    tool = Tool(require_library=True)
    expected = {r["ligand"]: r for r in _rows(PHASE5B)}
    out = []
    for r in _rows(LIGANDS):
        if not r["smiles"]:
            continue
        a = tool.assess(r["smiles"])
        assert a.ok, (r["ligand"], a.error)
        v, s = a.verdict, a.score
        e = expected[r["ligand"]]
        want_t = float(e["max_tanimoto"])
        want_in = bool(int(e["in_domain"]))
        tol = 0.01 if r["ligand"] in SALT_ENTRIES else 1e-3
        assert abs(v.nearest_tanimoto - want_t) <= tol, (r["ligand"], v.nearest_tanimoto, want_t)
        assert v.nearest_name == e["nearest_library_compound"], r["ligand"]
        assert v.in_domain == want_in, (r["ligand"], v.in_domain, want_in)
        top = s.top(3)
        out.append({
            "ligand": r["ligand"],
            "in_domain": int(v.in_domain),
            "nearest_tanimoto": round(v.nearest_tanimoto, 4),
            "nearest_library_compound": v.nearest_name,
            "phase5b_max_tanimoto": want_t,
            "library_rank": s.library_rank, "library_size": s.library_size,
            "top_percent": round(100 - s.percentile, 2),
            "score": round(s.logit_offset, 4),
            "pbf_angstrom": round(s.terms["pbf"], 4),
            "below_0.758_crossing": int(s.terms["pbf"] < 0.758),
            "heavy_atoms": int(s.heavy_atoms),
            "driving_terms": "; ".join(f"{short(c.term)} {c.contribution:+.3f}" for c in top),
        })
        print(f"{r['ligand']:14s} {'in ' if v.in_domain else 'OUT'} "
              f"T={v.nearest_tanimoto:.3f} (5b {want_t:.3f})  "
              f"rank {s.library_rank:>6,}/{s.library_size:,} = top {100 - s.percentile:4.1f}%  "
              f"pbf {s.terms['pbf']:.3f} Å")
    assert len(out) == 9, len(out)
    n_in = sum(r["in_domain"] for r in out)
    print(f"\n{n_in} of {len(out)} in domain; the other {len(out) - n_in} are refused rather "
          f"than scored, which is the point of having a domain.")
    if write:
        with open(write, "w", newline="") as fh:
            w = csv.DictWriter(fh, list(out[0]))
            w.writeheader()
            w.writerows(out)
        print(f"wrote {write}")
    return out


def test_figures_render():
    import matplotlib.pyplot as plt

    from quadrant import figures as F
    from quadrant.report import Tool
    tool = Tool()
    a = tool.assess("COc1ccc2cc3[n+](cc2c1OC)CCc1cc2c(cc1-3)OCO2")
    assert a.ok
    for fn in (lambda: F.planarity_figure(a.score, a.mol_with_hs, tool.model),
               lambda: F.explanation_figure(a.score, tool.model)):
        png = F.to_png_bytes(fn())
        assert png.startswith(b"\x89PNG") and len(png) > 20_000, len(png)
    plt.close("all")
    print("both figures render")


def test_the_shipped_curves_are_the_committed_ones():
    """`model/curves.csv` is a verbatim copy, so a refit upstream must not pass unnoticed."""
    import hashlib
    src = os.path.join(REPO, "rerun_2026-12-23", "tables", "s1_ebm_curves.csv")
    dst = os.path.join(os.path.dirname(HERE), "model", "curves.csv")
    h = [hashlib.sha256(open(p_, "rb").read()).hexdigest() for p_ in (src, dst)]
    print(f"curves sha256 {h[0][:16]} (source) vs {h[1][:16]} (shipped)")
    assert h[0] == h[1], "model/curves.csv has drifted from rerun_2026-12-23's table"


def test_unreadable_input_is_refused_not_guessed():
    from quadrant.report import Tool
    tool = Tool()
    for bad in ("", "not a molecule", "C1CC"):
        a = tool.assess(bad)
        assert not a.ok and a.error, bad
    print("unreadable input is reported rather than scored")


if __name__ == "__main__":
    w = None
    if "--write" in sys.argv:
        w = sys.argv[sys.argv.index("--write") + 1]
    test_published_ligands(write=w)
    test_figures_render()
    test_the_shipped_curves_are_the_committed_ones()
    test_unreadable_input_is_refused_not_guessed()
    print("\nall pass")
