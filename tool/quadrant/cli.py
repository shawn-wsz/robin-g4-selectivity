"""Command line: score one compound, score a file of them, or start the interface.

    python3 -m quadrant score "COc1ccc2cc3[n+](cc2c1OC)CCc1cc2c(cc1-3)OCO2"
    python3 -m quadrant score "<smiles>" --figures out/
    python3 -m quadrant batch compounds.smi -o ranked.csv
    python3 -m quadrant app                       # the interface, on a laptop
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys

from .branding import EXPANSION, FIT_CELL, NAME, ONE_LINE, VERSION


def _banner() -> str:
    return (f"{NAME} {VERSION} — {EXPANSION}\n"
            f"{ONE_LINE}.\nFitted on {FIT_CELL}.")


def read_smiles(path: str) -> list[tuple[str, str]]:
    """Accepts .smi (SMILES [name] per line) and .csv (a `smiles` column, optional `name`)."""
    rows: list[tuple[str, str]] = []
    if path.lower().endswith((".csv", ".tsv")):
        delim = "\t" if path.lower().endswith(".tsv") else ","
        with open(path, newline="") as fh:
            reader = csv.DictReader(fh, delimiter=delim)
            cols = {c.lower(): c for c in (reader.fieldnames or [])}
            scol = cols.get("smiles") or cols.get("smile") or cols.get("canonical_smiles")
            ncol = cols.get("name") or cols.get("id") or cols.get("compound")
            if scol is None:
                raise SystemExit(f"{path}: no 'smiles' column; columns are {reader.fieldnames}")
            for i, r in enumerate(reader, 1):
                rows.append((r[scol], (r.get(ncol) or f"row{i}") if ncol else f"row{i}"))
        return rows
    with open(path) as fh:
        for i, line in enumerate(fh, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            rows.append((parts[0], parts[1] if len(parts) > 1 else f"line{i}"))
    return rows


def cmd_score(args) -> int:
    from .report import Tool
    tool = Tool(floor=args.floor)
    a = tool.assess(args.smiles, check_membership=True)
    if args.json:
        print(json.dumps(a.as_dict(args.terms), indent=2))
    else:
        print(_banner())
        print()
        print("\n".join(a.lines(args.terms)))
    if args.figures and a.ok:
        from . import figures as F
        os.makedirs(args.figures, exist_ok=True)
        p1 = os.path.join(args.figures, "planarity.png")
        p2 = os.path.join(args.figures, "explanation.png")
        F.planarity_figure(a.score, a.mol_with_hs, tool.model, preset=args.preset, path=p1)
        F.explanation_figure(a.score, tool.model, n_terms=args.terms,
                             preset=args.preset, path=p2)
        print(f"\nwrote {p1}\nwrote {p2}")
    return 0 if a.ok else 1


def cmd_batch(args) -> int:
    from .report import Tool
    tool = Tool(floor=args.floor)
    rows = read_smiles(args.path)
    print(f"{NAME}: scoring {len(rows):,} compounds from {args.path}", file=sys.stderr)
    out = []
    refused = 0
    failed = 0
    for i, (smi, name) in enumerate(rows, 1):
        a = tool.assess(smi)
        d = a.as_dict(args.terms)
        d["name"] = name
        if not a.ok:
            failed += 1
        elif a.verdict is not None and not a.verdict.in_domain:
            refused += 1
        for k, c in enumerate(d.get("top_terms", []), 1):
            d[f"term{k}"] = c["readable"]
            d[f"term{k}_value"] = c["value"]
            d[f"term{k}_contribution"] = c["contribution"]
        d.pop("top_terms", None)
        out.append(d)
        if i % 200 == 0:
            print(f"  {i:,}/{len(rows):,}", file=sys.stderr)
    scored = [d for d in out if d.get("ok") and d.get("in_domain", True)]
    scored.sort(key=lambda d: -d["score"])
    for rank, d in enumerate(scored, 1):
        d["rank"] = rank
    fields = ["rank", "name", "smiles", "headline", "score", "percentile", "in_domain",
              "nearest_tanimoto", "nearest_name", "nearest_is_robin_hit", "pbf_angstrom",
              "heavy_atoms", "ok", "error"]
    fields += [f"term{k}{suf}" for k in range(1, args.terms + 1)
               for suf in ("", "_value", "_contribution")]
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fields, extrasaction="ignore")
        w.writeheader()
        for d in sorted(out, key=lambda d: (d.get("rank") or 10 ** 9)):
            w.writerow(d)
    print(f"\n{len(scored):,} scored and ranked, {refused:,} refused as out of domain, "
          f"{failed:,} could not be read.\nwrote {args.out}", file=sys.stderr)
    return 0


def cmd_app(args) -> int:
    from .app import serve
    return serve(host=args.host, port=args.port, floor=args.floor, open_browser=not args.no_open)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="quadrant", description=_banner())
    p.add_argument("--floor", type=float, default=None,
                   help="applicability-domain Tanimoto floor (default: the project's 0.4)")
    p.add_argument("--terms", type=int, default=4, help="how many driving terms to report")
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("score", help="score one SMILES")
    s.add_argument("smiles")
    s.add_argument("--json", action="store_true")
    s.add_argument("--figures", metavar="DIR", help="also write the two renderings there")
    s.add_argument("--preset", choices=("screen", "poster"), default="screen")
    s.set_defaults(func=cmd_score)

    b = sub.add_parser("batch", help="score a .smi or .csv of compounds and rank them")
    b.add_argument("path")
    b.add_argument("-o", "--out", default="ranked.csv")
    b.set_defaults(func=cmd_batch)

    a = sub.add_parser("app", help="start the interface")
    a.add_argument("--host", default="127.0.0.1")
    a.add_argument("--port", type=int, default=8765)
    a.add_argument("--no-open", action="store_true")
    a.set_defaults(func=cmd_app)

    args = p.parse_args(argv)
    if args.floor is None:
        from .domain import FLOOR
        args.floor = FLOOR
    return args.func(args)
