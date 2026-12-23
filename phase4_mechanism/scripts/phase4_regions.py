#!/usr/bin/env python3
"""Phase 4 -- the core-versus-loop region partition, derived once for 4 and 4b.

Usage:
    python3 -I phase4_regions.py validate  <receptors_dir> <phase3_scripts_dir> <out_dir>
    python3 -I phase4_regions.py partition <receptors_dir> <phase3_scripts_dir> <out_dir> <PDB> [<PDB> ...]

`prereg.md` section 1 fixes everything this script does, before it ran:

  * `../phase3_structures_docking/results.md` section 6 requires an annotator
    INDEPENDENT of the Phase 3 geometric tetrad finder, which failed its own
    validation on 3 of 10 entries.  DSSR, which `phase4x .../prereg.md` section 4
    names, is licence-gated and cannot be obtained in this container, so
    ElTetrado is substituted.  The substitution is declared in the prereg and
    reported as a substitution, never as DSSR.
  * The validation criteria are Phase 3's ten published tetrad counts, imported
    from `phase3_regions.py` rather than copied, so they cannot drift.  Reading
    the wrong one of `<PDB>.pdb` / `<PDB>_heavy.pdb` was a real bug in Phase 3 --
    Open Babel's PDB writer renames residues -- so this script reads
    `_heavy.pdb` and says so in its output.
  * 2M18, 6T2G and 1MYQ are barred by Phase 3 and stay barred whatever
    ElTetrado returns.  Agreement where Phase 3 failed is a fact about the two
    annotators and does not unbar a receptor in this phase.

Region vocabulary, fixed in the prereg: terminal_tetrad, internal_tetrad, loop
(propeller / lateral / diagonal, kept separate in the per-residue table and
pooled for the core-versus-loop contrast), bulge, flank, groove_backbone (a
backbone atom of a tetrad residue, the same rule Phase 3 used so the two
partitions are comparable atom for atom), non_quadruplex, cation.

CORE = terminal_tetrad + internal_tetrad.  Nothing else is core.
"""
import csv
import importlib.util
import json
import os
import subprocess
import sys
import tempfile

CORE_REGIONS = ("terminal_tetrad", "internal_tetrad")
# Channel cations, by deposited residue name.  ElTetrado reports metals as a
# symbol and a count with NO chain or residue number, so they cannot be placed
# from its JSON; they are labelled here from the receptor file itself.  Before
# this was added, 3IBK's two K+ ions (chain A, residues 13 and 14) carried an
# EMPTY region and 59 of 248 ligand contacts with them vanished from the table
# without an error -- the same silent-failure class as Phase 1's hard-coded
# block boundary and Phase 3's wrong receptor file.
METAL_RESNAMES = {"K", "NA", "MG", "CA", "SR", "BA", "TL", "ZN", "MN"}
LOOP_REGIONS = ("loop_propeller", "loop_lateral", "loop_diagonal", "bulge")
# Barred by `../phase3_structures_docking/results.md` section 6; see the module
# docstring.  Listed here so that a reader of this file alone cannot miss it.
BARRED = {"2M18", "6T2G", "1MYQ"}


def load_phase3(scripts_dir):
    """Import phase3_regions.py by path: its reference counts and its own
    partition are both needed, and copying either would let them drift."""
    path = os.path.join(scripts_dir, "phase3_regions.py")
    if not os.path.exists(path):
        raise SystemExit(f"phase3_regions.py not found at {path}")
    spec = importlib.util.spec_from_file_location("phase3_regions", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def run_eltetrado(pdb_path, cache_dir, model=1):
    """ElTetrado on one receptor, cached by entry so a re-run is free."""
    os.makedirs(cache_dir, exist_ok=True)
    stem = os.path.basename(pdb_path).replace("_heavy.pdb", "")
    out_json = os.path.join(cache_dir, f"{stem}.json")
    if not os.path.exists(out_json):
        cmd = ["eltetrado", "-i", pdb_path, "-o", out_json, "-m", str(model)]
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=3600)
        if not os.path.exists(out_json):
            raise SystemExit(f"eltetrado produced no JSON for {stem}:\n{p.stderr[-800:]}")
        with open(os.path.join(cache_dir, f"{stem}.txt"), "w") as fh:
            fh.write(p.stdout)
    return json.load(open(out_json))


def nt_index(doc):
    """fullName -> (chain, residue-number-as-string), from ElTetrado's own
    nucleotide list.  Never parsed out of the fullName string by hand."""
    idx = {}
    for nt in doc.get("nucleotides", []):
        key = (nt["chain"], str(nt["number"]) + (nt.get("icode") or "").strip())
        idx[nt["fullName"]] = key
    return idx


def count_tetrads(doc):
    return sum(len(q.get("tetrads", []))
               for h in doc.get("helices", []) for q in h.get("quadruplexes", []))


def eltetrado_regions(doc):
    """Per-residue region from one ElTetrado document.

    Terminal versus internal comes from the position of a tetrad in its own
    quadruplex's stack, which is the order ElTetrado reports them in: the first
    and last layers are terminal.  A one- or two-layer quadruplex has no
    internal layer and every layer of it is terminal.
    """
    idx = nt_index(doc)
    region = {}
    tetrad_res = set()
    for h in doc.get("helices", []):
        for q in h.get("quadruplexes", []):
            tets = q.get("tetrads", [])
            for i, t in enumerate(tets):
                terminal = (len(tets) <= 2) or i in (0, len(tets) - 1)
                for k in ("nt1", "nt2", "nt3", "nt4"):
                    key = idx.get(t[k])
                    if key is None:
                        continue
                    tetrad_res.add(key)
                    region[key] = "terminal_tetrad" if terminal else "internal_tetrad"
            for lp in q.get("loops", []):
                kind = (lp.get("type") or "").rstrip("+-").lower()
                label = {"propeller": "loop_propeller",
                         "lateral": "loop_lateral",
                         "diagonal": "loop_diagonal"}.get(kind, "loop_propeller")
                for full in lp.get("nucleotides", []):
                    key = idx.get(full)
                    if key is not None and key not in tetrad_res:
                        region[key] = label
            for bulge in q.get("bulges", []):
                nts = bulge.get("nucleotides", []) if isinstance(bulge, dict) else [bulge]
                for full in nts:
                    key = idx.get(full)
                    if key is not None and key not in tetrad_res:
                        region.setdefault(key, "bulge")
    # Every remaining nucleotide: flank where a quadruplex exists in this entry,
    # non_quadruplex where none does.  A receptor with no tetrad has no region
    # vocabulary at all, which is the fact the 1CSL decoy is in the phase for.
    default = "flank" if tetrad_res else "non_quadruplex"
    for nt in doc.get("nucleotides", []):
        key = (nt["chain"], str(nt["number"]) + (nt.get("icode") or "").strip())
        region.setdefault(key, default)
    for m in doc.get("metals", []):
        # ElTetrado reports a metal with chain None where the deposited file
        # gives the ion no chain (3IBK does).  Coerced, never dropped silently:
        # a cation row is excluded from the agreement count below because the
        # Phase 3 finder has no counterpart for it, not because it is missing.
        key = (m.get("chain") or "", str(m.get("number", "")))
        region.setdefault(key, "cation")
    return region


def atom_regions(residue_region, atoms, backbone):
    """Atom-level labels. A backbone atom of a tetrad residue is groove_backbone
    -- Phase 3's rule, kept so that the two partitions compare atom for atom."""
    out = []
    for ch, resi, resn, name, xyz in atoms:
        reg = residue_region.get((ch, resi), "unassigned")
        if name in backbone and reg in CORE_REGIONS:
            reg = "groove_backbone"
        out.append((reg, xyz, ch, resi, resn, name))
    return out


def pooled(reg):
    """The core-versus-loop vocabulary the models use."""
    if reg in CORE_REGIONS:
        return reg
    if reg in LOOP_REGIONS:
        return "loop"
    return reg


def cmd_validate(rec_dir, scripts_dir, out_dir):
    p3 = load_phase3(scripts_dir)
    cache = os.path.join(out_dir, "eltetrado")
    rows, disagree = [], []
    for pid, (expect, source) in sorted(p3.REFERENCE_COUNTS.items()):
        path = os.path.join(rec_dir, f"{pid}_heavy.pdb")
        if not os.path.exists(path):
            print(f"  {pid}: receptor not prepared, skipped")
            continue
        doc = run_eltetrado(path, cache)
        n_el = count_tetrads(doc)
        n_p3 = len(p3.annotate(path)["tetrads"])
        # Same rule Phase 3 used: a multiple of the expected count passes, so an
        # asymmetric unit holding several copies is not failed for holding them;
        # zero never passes where a tetrad is expected.
        def verdict(n):
            if n == expect:
                return "OK"
            if expect > 0 and n > 0 and n % expect == 0:
                return "OK"
            return "MISMATCH"
        v_el, v_p3 = verdict(n_el), verdict(n_p3)
        if v_el == "MISMATCH":
            disagree.append(pid)
        rows.append({"entry": pid, "published_tetrads": expect,
                     "eltetrado_tetrads": n_el, "eltetrado_verdict": v_el,
                     "phase3_finder_tetrads": n_p3, "phase3_finder_verdict": v_p3,
                     "barred_by_phase3": int(pid in BARRED),
                     "published_source": source})
        print(f"  {pid:10s} published {expect}  ElTetrado {n_el:2d} {v_el:8s} "
              f"Phase3 {n_p3:2d} {v_p3:8s}"
              f"{'  [BARRED]' if pid in BARRED else ''}")
    os.makedirs(os.path.join(out_dir, "tables"), exist_ok=True)
    out_csv = os.path.join(out_dir, "tables", "phase4_region_validation.csv")
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nwrote {out_csv}")
    print("ElTetrado disagrees with the published count on: "
          + (", ".join(disagree) if disagree else "none"))
    # A receptor this phase docks into that ElTetrado gets wrong loses its
    # region claim (prereg section 1).  Reported, not patched.
    return 0


def cmd_partition(rec_dir, scripts_dir, out_dir, pids):
    p3 = load_phase3(scripts_dir)
    cache = os.path.join(out_dir, "eltetrado")
    os.makedirs(os.path.join(out_dir, "tables"), exist_ok=True)
    rows, summary = [], []
    for pid in pids:
        path = os.path.join(rec_dir, f"{pid}_heavy.pdb")
        doc = run_eltetrado(path, cache)
        el_res = eltetrado_regions(doc)
        ann = p3.annotate(path)
        for ch, resi, resn, _n, _x in ann["atoms"]:
            if resn in METAL_RESNAMES:
                el_res[(ch, resi)] = "cation"
        p3_res = ann["region"]
        atoms = ann["atoms"]
        el_atoms = atom_regions(el_res, atoms, p3.BACKBONE)
        p3_atoms = atom_regions(p3_res, atoms, p3.BACKBONE)
        # per-residue agreement, pooled vocabulary, over residues both annotators
        # placed; a cation row has no Phase 3 counterpart and is excluded
        keys = sorted(set(el_res) | set(p3_res))
        same = tot = 0
        for k in keys:
            a, b = el_res.get(k), p3_res.get(k)
            if a == "cation" or a is None or b is None:
                continue
            tot += 1
            same += int(pooled(a) == pooled(b))
        agree = round(same / tot, 4) if tot else None
        for k in keys:
            rows.append({"receptor": pid, "chain": k[0], "resnum": k[1],
                         "eltetrado_region": el_res.get(k, ""),
                         "eltetrado_pooled": pooled(el_res.get(k, "")),
                         "phase3_region": p3_res.get(k, ""),
                         "phase3_pooled": pooled(p3_res.get(k, "")),
                         "agree": int(pooled(el_res.get(k, "")) == pooled(p3_res.get(k, "")))})
        mix = {}
        for reg, _xyz, _c, _r, _rn, _n in el_atoms:
            mix[pooled(reg)] = mix.get(pooled(reg), 0) + 1
        summary.append({"receptor": pid, "eltetrado_tetrads": count_tetrads(doc),
                        "phase3_tetrads": len(ann["tetrads"]),
                        "n_residues_compared": tot,
                        "residue_region_agreement": agree,
                        "barred_by_phase3": int(pid in BARRED),
                        **{f"atoms_{k}": v for k, v in sorted(mix.items())}})
        print(f"  {pid}: ElTetrado {count_tetrads(doc)} tetrads, Phase 3 "
              f"{len(ann['tetrads'])}; residue-region agreement {agree} over {tot}")
    with open(os.path.join(out_dir, "tables", "phase4_region_partition.csv"),
              "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    allk = sorted({k for s in summary for k in s})
    with open(os.path.join(out_dir, "tables", "phase4_region_agreement.csv"),
              "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=allk)
        w.writeheader()
        for s in summary:
            w.writerow({k: s.get(k, "") for k in allk})
    print("wrote tables/phase4_region_partition.csv and "
          "tables/phase4_region_agreement.csv")
    return 0


if __name__ == "__main__":
    if len(sys.argv) < 5:
        raise SystemExit(__doc__)
    if sys.argv[1] == "validate":
        sys.exit(cmd_validate(sys.argv[2], sys.argv[3], sys.argv[4]))
    elif sys.argv[1] == "partition":
        sys.exit(cmd_partition(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5:]))
    raise SystemExit(__doc__)
