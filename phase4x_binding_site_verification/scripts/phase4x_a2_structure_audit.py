#!/usr/bin/env python3
"""Phase 4x audit A2 -- structure and folding evidence per quadruplex target.

Usage:
    python3 -I phase4x_a2_structure_audit.py <robin_repo_dir> <struct_cache_dir> <out_dir>

<struct_cache_dir> holds coordinate files already fetched from RCSB PDB
(``<ID>.pdb`` and/or ``<ID>.cif``); ``phase4x_a2_fetch.sh`` in this directory
fetches them, and ``tables/phase4x_a2_candidate_ids.csv`` is the ID list that
was searched, so the audit reproduces from the committed cache list alone.

What it does, and does not do
-----------------------------
It compares the *deposited* sequence of every nucleic-acid-only PDB entry in the
candidate set against each ROBIN quadruplex construct, and separates
substitutions from flanking additions or deletions, because the E0-E3 grade
definitions in ``prereg.md`` 2 turn on exactly that distinction.  It reads the
cation from HETATM/chem-comp records and the bound ligands the same way.

It does NOT assign the final grade on its own.  Grades need published solution
folding data per construct, which is literature work; this script emits the
structural half of every row plus the grade that the structural half alone
supports, and ``phase4x_a2_grades.csv`` carries the final grade with its source.

No number here is a measurement of binding.  A deposited structure is the
depositor's model.
"""
import csv
import os
import re
import sys
from collections import defaultdict

# --- ROBIN quadruplex constructs, from SMM_Sequence_Table_hit_rates.csv -------
# Filled from the raw table at run time; this dict only fixes the backbone and
# the display order so that a missing target is an error rather than a silent gap.
G4_TARGETS = [
    ("KRAS", "DNA"), ("MTOR", "DNA"), ("MYB", "DNA"), ("MYC_Pu22", "DNA"),
    ("VEGF", "DNA"), ("RB1", "DNA"), ("BCL2", "DNA"), ("CKIT", "DNA"),
    ("MYCN", "DNA"), ("NRAS", "RNA"), ("TERRA", "RNA"), ("EWSR1", "RNA"),
    ("AKTIP", "RNA"), ("Zika_NS5", "RNA"), ("Zika3PrimeUTR", "RNA"),
]

# --- External targets (Amendment 2). Graded on the same terms, no exemption. ---
# Sequences [INHERITED] from phase5b_external_validation/prereg.md, which takes
# them from Cortolezzis et al., NAR 2025, doi:10.1093/nar/gkaf886.
EXTERNAL_TARGETS = [
    ("KRAS_5UTR_41mer_WT", "RNA", "GCAGCGGCGGCGGCAGUGGCGGCGGCGAAGGUGGCGGCGGC"),
    ("KRAS_5UTR_41mer_G4mut", "RNA", "GCAGCGCCAGCCGCAGUCGCGUCCGCGAACGUAGCCGCCGC"),
    # utr-1 / utr-z / utr-c are reported as motifs within the first 80 nt; their
    # individual boundaries are not recorded in this project's own documents, so
    # they are searched by gene-name text query and by the 41-mer above, and the
    # row says so rather than inventing a sequence.
]

# Title aliases per target.  A grade is a property of the construct (prereg.md
# section 2), so a close variant from another gene still carries it -- but the row
# must say so, because "KRAS is at E2" reads very differently when the supporting
# structure is a Neisseria pilin quadruplex.
GENE_ALIASES = {
    "KRAS": ["KRAS", "K-RAS", "KI-RAS"],
    "MTOR": ["MTOR", "M-TOR", "FRAP"],
    "MYB": ["MYB"],
    "MYC_Pu22": ["MYC", "PU22", "PU-22", "NHE"],
    "VEGF": ["VEGF", "VASCULAR ENDOTHELIAL"],
    "RB1": ["RB1", "RETINOBLASTOMA"],
    "BCL2": ["BCL2", "BCL-2"],
    "CKIT": ["KIT"],
    "MYCN": ["MYCN", "N-MYC", "NMYC"],
    "NRAS": ["NRAS", "N-RAS"],
    "TERRA": ["TERRA", "TELOMERIC REPEAT"],
    "EWSR1": ["EWSR1", "EWS"],
    "AKTIP": ["AKTIP", "FTS"],
    "Zika_NS5": ["ZIKA", "NS5"],
    "Zika3PrimeUTR": ["ZIKA"],
    "KRAS_5UTR_41mer_WT": ["KRAS", "K-RAS"],
    "KRAS_5UTR_41mer_G4mut": ["KRAS", "K-RAS"],
}

PURINE_PYRIMIDINE = {
    "DA": "A", "DC": "C", "DG": "G", "DT": "T", "DU": "U", "DI": "I",
    "A": "A", "C": "C", "G": "G", "U": "U", "T": "T", "I": "I",
    # common modified residues seen in quadruplex entries
    "BRU": "T", "5BU": "T", "BGM": "G", "8OG": "G", "6OG": "G", "2MG": "G",
    "7MG": "G", "1MG": "G", "G7M": "G", "OMG": "G", "OMC": "C", "OMU": "U",
    "5MC": "C", "PSU": "U", "UNK": "N", "N": "N",
}
AA3 = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "MSE", "SEC", "PYL", "ASX", "GLX", "XAA",
}
# Cations that can sit in a quadruplex channel, plus the ones a crystallographer
# substitutes for K+.  The screen's own cation is read from the ROBIN paper, not
# from here; this list only says what was modelled.
CHANNEL_CATIONS = {"K", "NA", "TL", "NH4", "SR", "RB", "CS", "BA", "PB", "CA", "MG"}
# Things that are solvent, cryoprotectant or buffer, not a ligand.
NON_LIGAND = {
    "HOH", "DOD", "WAT", "GOL", "EDO", "PEG", "PG4", "PGE", "MPD", "SO4", "PO4",
    "CL", "BR", "IOD", "ACT", "ACY", "DMS", "TRS", "EPE", "MES", "CAC", "NO3",
    "FMT", "IPA", "MOH", "NH4", "SPM", "SPD", "PUT", "1PE", "P6G", "2PE",
} | CHANNEL_CATIONS


# ----------------------------------------------------------------- parsing ---
def _clean_one_letter(seq):
    return re.sub(r"[^A-Z]", "", (seq or "").upper().replace("\n", ""))


def parse_pdb(path):
    """Return (title, methods, resolution, entities, hets) from a .pdb file."""
    title_parts, methods, resolution = [], [], None
    seqres = defaultdict(list)
    atom_res = defaultdict(dict)
    hets = defaultdict(int)
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            rec = line[:6]
            if rec == "TITLE ":
                title_parts.append(line[10:].rstrip())
            elif rec == "EXPDTA":
                methods.append(line[10:].strip())
            elif rec == "REMARK" and line[7:10].strip() == "2":
                m = re.search(r"RESOLUTION\.\s*([0-9.]+)\s*ANGSTROM", line)
                if m:
                    try:
                        resolution = float(m.group(1))
                    except ValueError:
                        pass
            elif rec == "SEQRES":
                chain = line[11]
                seqres[chain].extend(line[19:].split())
            elif rec in ("ATOM  ", "HETATM"):
                resn = line[17:20].strip()
                chain = line[21]
                resi = line[22:27].strip()
                if rec == "HETATM" and resn not in PURINE_PYRIMIDINE:
                    hets[resn] += 1
                else:
                    atom_res[chain][resi] = resn
            elif rec == "ENDMDL":
                break  # model 1 only
    title = " ".join(" ".join(title_parts).split())
    entities = _entities_from_residues(seqres, atom_res)
    # HETATM counted above is atom count; convert to a residue-ish count later.
    return title, methods, resolution, entities, dict(hets)


def _entities_from_residues(seqres, atom_res):
    ents = []
    chains = sorted(set(seqres) | set(atom_res))
    for ch in chains:
        resnames = seqres.get(ch)
        if not resnames:
            # order ATOM residues by their numeric part
            def key(r):
                m = re.match(r"(-?\d+)", r)
                return (int(m.group(1)) if m else 0, r)
            resnames = [atom_res[ch][r] for r in sorted(atom_res[ch], key=key)]
        if not resnames:
            continue
        n_aa = sum(1 for r in resnames if r in AA3)
        n_nt = sum(1 for r in resnames if r in PURINE_PYRIMIDINE)
        if n_aa > n_nt:
            ents.append({"chain": ch, "type": "Protein", "seq": "",
                         "length": len(resnames), "modified": []})
            continue
        letters = "".join(PURINE_PYRIMIDINE.get(r, "") for r in resnames)
        if not letters:
            continue
        modified = sorted({r for r in resnames
                           if r in PURINE_PYRIMIDINE and r not in
                           ("DA", "DC", "DG", "DT", "A", "C", "G", "U")})
        is_dna = sum(1 for r in resnames if r.startswith("D")) > len(resnames) / 2
        ents.append({
            "chain": ch,
            "type": "DNA" if is_dna else "RNA",
            "seq": letters,
            "length": len(letters),
            "modified": modified,
        })
    return ents


def parse_cif(path):
    """Minimal mmCIF reader for the handful of fields A2 needs."""
    text = open(path, "r", errors="replace").read()
    def single(tag):
        m = re.search(r"^" + re.escape(tag) + r"\s+(?:'([^']*)'|\"([^\"]*)\"|(\S+))",
                      text, re.M)
        if not m:
            return None
        return (m.group(1) or m.group(2) or m.group(3) or "").strip()

    title = single("_struct.title") or ""
    res = None
    for tag in ("_refine.ls_d_res_high", "_em_3d_reconstruction.resolution"):
        v = single(tag)
        if v and v not in (".", "?"):
            try:
                res = float(v)
                break
            except ValueError:
                pass
    methods = [m for m in re.findall(r"^_exptl\.method\s+(?:'([^']*)'|(\S+))", text, re.M)]
    methods = [(a or b).strip() for a, b in methods] if methods else []
    if not methods:
        blk = re.search(r"loop_\s+((?:_exptl\.\S+\s+)+)((?:.*\n)+?)#", text)
        if blk:
            methods = re.findall(r"'([^']+)'", blk.group(2))

    entities = []
    loop = re.search(r"loop_\s+((?:_entity_poly\.\S+\s*\n)+)((?:(?!#).*\n)*)", text)
    if loop:
        hdrs = [h.strip() for h in re.findall(r"_entity_poly\.(\S+)", loop.group(1))]
        rows = _cif_rows(loop.group(2), len(hdrs))
        for row in rows:
            d = dict(zip(hdrs, row))
            etype = (d.get("type") or "").lower()
            seq = _clean_one_letter(d.get("pdbx_seq_one_letter_code_can")
                                    or d.get("pdbx_seq_one_letter_code") or "")
            chain = (d.get("pdbx_strand_id") or "?").split(",")[0]
            if "polypeptide" in etype:
                entities.append({"chain": chain, "type": "Protein", "seq": "",
                                 "length": len(seq)})
            elif "deoxyribo" in etype:
                entities.append({"chain": chain, "type": "DNA", "seq": seq,
                                 "length": len(seq), "modified": []})
            elif "ribonucleotide" in etype or etype.startswith("polyribo"):
                entities.append({"chain": chain, "type": "RNA", "seq": seq,
                                 "length": len(seq), "modified": []})
            elif seq:
                entities.append({"chain": chain, "type": "other", "seq": seq,
                                 "length": len(seq), "modified": []})
    hets = defaultdict(int)
    for m in re.finditer(r"^HETATM\s+\S+\s+\S+\s+\S+\s+\S+\s+(\S+)", text, re.M):
        hets[m.group(1)] += 1
    if not hets:
        for comp in re.findall(r"^_pdbx_nonpoly_scheme\.mon_id\s+(\S+)", text, re.M):
            hets[comp] += 1
        blk = re.search(r"loop_\s+((?:_pdbx_nonpoly_scheme\.\S+\s*\n)+)((?:(?!#).*\n)*)", text)
        if blk:
            hdrs = [h.strip() for h in re.findall(r"_pdbx_nonpoly_scheme\.(\S+)", blk.group(1))]
            if "mon_id" in hdrs:
                i = hdrs.index("mon_id")
                for row in _cif_rows(blk.group(2), len(hdrs)):
                    hets[row[i]] += 1
    return title, methods, res, entities, dict(hets)


def _cif_rows(body, ncols):
    """Tokenise a cif loop body into rows of ncols, honouring quotes and ';' blocks."""
    toks, i, lines = [], 0, body.split("\n")
    while i < len(lines):
        line = lines[i]
        if line.startswith(";"):
            buf = [line[1:]]
            i += 1
            while i < len(lines) and not lines[i].startswith(";"):
                buf.append(lines[i])
                i += 1
            toks.append("\n".join(buf))
            i += 1
            continue
        toks.extend((a or b or c) for a, b, c in
                    re.findall(r"'([^']*)'|\"([^\"]*)\"|(\S+)", line))
        i += 1
    return [toks[j:j + ncols] for j in range(0, len(toks) - ncols + 1, ncols)]


# ------------------------------------------------------- sequence matching ---
def tu(seq):
    """T/U-insensitive view: compares the base motif across backbones."""
    return seq.replace("T", "U")


def align_diff(a, b):
    """Needleman-Wunsch; returns (substitutions, gaps) for the best global path.

    Terminal gaps are free, so a deposited construct carrying extra flanking
    nucleotides scores 0 substitutions and the flank is reported separately.
    """
    n, m = len(a), len(b)
    if n == 0 or m == 0:
        return 0, abs(n - m)
    NEG = -10**6
    # score, and separately track (subs, gaps) along the best path
    prev = [(0, 0, 0)] * (m + 1)          # free leading gap in b
    for i in range(1, n + 1):
        cur = [(0, 0, 0)] * (m + 1)       # free leading gap in a
        for j in range(1, m + 1):
            ps, psub, pgap = prev[j - 1]
            match = a[i - 1] == b[j - 1]
            diag = (ps + (1 if match else -1), psub + (0 if match else 1), pgap)
            us, usub, ugap = prev[j]
            up = (us - 2, usub, ugap + 1)
            ls, lsub, lgap = cur[j - 1]
            left = (ls - 2, lsub, lgap + 1)
            cur[j] = max(diag, up, left, key=lambda t: t[0])
        prev = cur
    _, subs, gaps = prev[m]
    return subs, gaps


def compare(ref, dep):
    """Compare a ROBIN construct to a deposited sequence (both T/U-normalised).

    ``length_delta`` is the honest measure of "how much more oligonucleotide did
    the depositor crystallise".  A short G-rich construct will align inside any
    long G-rich RNA with few substitutions once terminal gaps are free, so
    ``subs`` on its own cannot carry a grade: a structure of a 65-mer is not a
    structure of this 35-mer, whatever the alignment says.
    """
    r, d = tu(ref), tu(dep)
    delta = abs(len(d) - len(r))
    if r == d:
        return {"relation": "exact", "subs": 0, "indels": 0, "length_delta": 0,
                "contains": "equal", "lcs": len(r), "shared": r,
                "lcs_frac": 1.0, "shared_covers_core": True}
    if r in d:
        return {"relation": "ref_in_dep", "subs": 0, "indels": 0,
                "length_delta": delta, "contains": "construct inside deposited",
                "lcs": len(r), "shared": r, "lcs_frac": 1.0,
                "shared_covers_core": True}
    if d in r:
        return {"relation": "dep_in_ref", "subs": 0, "indels": 0,
                "length_delta": delta, "contains": "deposited inside construct",
                "lcs": len(d), "shared": d, "lcs_frac": 1.0,
                "shared_covers_core": True}
    subs, gaps = align_diff(r, d)
    shared = longest_common_substring(r, d)
    return {"relation": "aligned", "subs": subs, "indels": gaps,
            "length_delta": delta, "contains": "",
            "lcs": len(shared), "shared": shared,
            "lcs_frac": round(len(shared) / min(len(r), len(d)), 3),
            "shared_covers_core": covers_a_core(shared)}


def longest_common_substring(a, b):
    """The longest exact shared stretch, as a string.  A deposited construct that
    overlaps the ROBIN construct without containing it -- a different window of
    the same promoter, say -- is still a structure of the same sequence family,
    and dropping it would lose the KRAS promoter entry entirely."""
    if not a or not b:
        return ""
    prev = [0] * (len(b) + 1)
    best, best_end = 0, 0
    for i in range(1, len(a) + 1):
        cur = [0] * (len(b) + 1)
        ai = a[i - 1]
        for j in range(1, len(b) + 1):
            if ai == b[j - 1]:
                cur[j] = prev[j - 1] + 1
                if cur[j] > best:
                    best, best_end = cur[j], i
        prev = cur
    return a[best_end - best:best_end]


def covers_a_core(shared):
    """Does the shared stretch itself hold most of a quadruplex core?

    Three G-tracts of >=3, or four of >=2.  Without this, any 12-nt stretch of a
    G-rich sequence counts as a structural match, and one long unrelated RNA
    ends up as the nearest structure for four different targets at once.
    """
    runs = [len(m) for m in re.findall(r"G+", shared)]
    ge3 = sum(1 for r in runs if r >= 3)
    ge2 = sum(1 for r in runs if r >= 2)
    return (ge3 >= 2 and ge2 >= 3) or ge2 >= 4


def match_class(m, backbone_match):
    """Classify one construct-to-entry match against prereg.md section 2.

    exact          identical sequence, same backbone -> E3 ceiling
    close_variant  <=2 substitutions and <=3 nt of length difference, total
                   edit distance <=3, same backbone -> E2 on structure alone
    same_family    the construct's sequence sits inside a longer deposited
                   construct of the same backbone, or vice versa -> E2 only in
                   combination with solution folding data on the exact
                   construct (section 2's second E2 clause)
    other_backbone the nearest match is the other sugar; the 2'-OH is the one
                   chemical difference this project turns on, so this does not
                   carry a structural grade for the construct
    partial_overlap a different window of the same region: the deposited and
                   ROBIN constructs share a long exact stretch without either
                   containing the other -- also section 2's second E2 clause
    none           no usable match

    The two strong classes are judged by substitutions and length difference,
    which is what section 2 states.  The three weak ones are judged instead by
    the shared stretch, and need at least 12 nt of it covering most of a
    quadruplex core, because without that floor a 5-nt strand of a trimolecular
    tetraplex counts as "contained in" almost any G-rich construct.
    """
    if backbone_match:
        if m["relation"] == "exact":
            return "exact"
        if (m["length_delta"] <= 3 and m["subs"] <= 2
                and m["subs"] + m["indels"] <= 3):
            return "close_variant"
    shared = m.get("shared", "")
    if len(shared) < 12 or not covers_a_core(shared):
        return "none"
    if not backbone_match:
        return "other_backbone"
    if m["relation"] in ("ref_in_dep", "dep_in_ref"):
        return "same_family"
    return "partial_overlap"


_CLASS_RANK = {"exact": 0, "close_variant": 1, "same_family": 2,
               "partial_overlap": 3, "other_backbone": 4, "none": 5}


def structural_grade(best):
    """Grade ceiling supported by the structure match alone (prereg.md 2).

    E3 additionally needs the screen's cation modelled and solution folding data
    on the same sequence; E2 by the second clause needs solution data on the
    exact construct.  Those are applied in the grade table, not here.
    """
    if best is None or best["match_class"] in ("none",):
        return "E0", "no nucleic-acid-only entry matched this construct"
    cls = best["match_class"]
    if cls == "exact":
        return "E3-ceiling", "exact construct deposited, same backbone"
    if cls == "close_variant":
        return "E2", (f"variant: {best['subs']} substitution(s), "
                      f"{best['length_delta']} nt length difference, "
                      f"{best['indels']} indel(s)")
    if cls == "partial_overlap":
        return "E2-needs-solution-data", (
            f"partial overlap only: longest shared stretch {best.get('lcs', 0)} nt "
            f"of {len(best.get('dep_seq', '')) or '?'}; section 2 allows E2 here only "
            f"with solution folding data on the exact construct")
    if cls == "same_family":
        return "E2-needs-solution-data", (
            f"same sequence family only ({best['contains']}, "
            f"{best['length_delta']} nt longer/shorter); section 2 allows E2 here "
            f"only with solution folding data on the exact construct")
    return "E1-ceiling-other-backbone", (
        "nearest deposited match is the other backbone; the sugar is the one "
        "chemical difference this project turns on, so it carries no structural "
        "grade for this construct")


# ------------------------------------------------------------------- main ----
def main(robin_dir, cache_dir, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    seqtab = os.path.join(robin_dir, "SMM_full_results",
                          "SMM_Sequence_Table_hit_rates.csv")
    refs = {}
    with open(seqtab, newline="") as fh:
        for row in csv.DictReader(fh):
            name = row["Nucleic Acid Target"].strip()
            refs[name] = {"seq": row["Sequence (5' to 3')"].strip().upper(),
                          "backbone": row["Biomolecule Type"].strip(),
                          "structure_type": row["Structure Type"].strip(),
                          "source": "ROBIN"}
    missing = [t for t, _ in G4_TARGETS if t not in refs]
    if missing:
        raise SystemExit(f"targets absent from the ROBIN sequence table: {missing}")
    # Never hard-code a count an exclusion list can change (session context quirk 11):
    # the reference set is built from the declared list, and its length is derived.
    ref_order = [t for t, _ in G4_TARGETS]
    for name, backbone, seq in EXTERNAL_TARGETS:
        refs[name] = {"seq": seq, "backbone": backbone,
                      "structure_type": "G-quadruplex (external)", "source": "external"}
        ref_order.append(name)
    refs = {k: v for k, v in refs.items() if k in ref_order}
    print(f"reference constructs: {len(ref_order)} "
          f"({sum(1 for t in ref_order if refs[t]['source'] == 'ROBIN')} ROBIN, "
          f"{sum(1 for t in ref_order if refs[t]['source'] == 'external')} external)")

    files = sorted(os.listdir(cache_dir))
    pdb_ids = {}
    for f in files:
        stem, ext = os.path.splitext(f)
        if ext in (".pdb", ".cif"):
            pdb_ids.setdefault(stem.upper(), {})[ext] = os.path.join(cache_dir, f)
    print(f"coordinate files in cache: {len(pdb_ids)} entries")

    entry_rows, match_rows = [], []
    n_parse_fail = n_protein = 0
    for pid, paths in sorted(pdb_ids.items()):
        try:
            if ".pdb" in paths:
                title, methods, res, ents, hets = parse_pdb(paths[".pdb"])
            else:
                title, methods, res, ents, hets = parse_cif(paths[".cif"])
        except Exception as exc:                       # noqa: BLE001
            n_parse_fail += 1
            print(f"  parse failed {pid}: {type(exc).__name__}: {exc}")
            continue
        has_protein = any(e["type"] == "Protein" for e in ents)
        na = [e for e in ents if e["type"] in ("DNA", "RNA") and e["seq"]]
        cations = sorted({h for h in hets if h in CHANNEL_CATIONS})
        ligands = sorted({h for h in hets if h not in NON_LIGAND})
        entry_rows.append({
            "pdb_id": pid, "title": title[:200],
            "method": "; ".join(methods) or "unknown",
            "resolution_angstrom": res if res is not None else "",
            "na_only": "no" if has_protein else "yes",
            "n_na_entities": len(na),
            "na_lengths": "|".join(str(e["length"]) for e in na),
            "cations_modelled": "|".join(cations),
            "ligands": "|".join(ligands),
        })
        if has_protein or not na:
            n_protein += int(has_protein)
            continue
        for tgt in ref_order:
            ref = refs[tgt]
            for e in na:
                if abs(e["length"] - len(ref["seq"])) > max(12, len(ref["seq"])):
                    continue
                c = compare(ref["seq"], e["seq"])
                bbm = e["type"] == ref["backbone"]
                cls = match_class(c, bbm)
                same_gene = any(a in (title or "").upper()
                                for a in GENE_ALIASES.get(tgt, []))
                if cls == "none" and not same_gene:
                    continue
                match_rows.append({
                    "target": tgt, "target_backbone": ref["backbone"],
                    "target_seq": ref["seq"], "pdb_id": pid,
                    "chain": e["chain"], "dep_backbone": e["type"],
                    "dep_seq": e["seq"], "dep_len": e["length"],
                    "backbone_match": "yes" if bbm else "no",
                    "match_class": cls,
                    "relation": c["relation"], "substitutions": c["subs"],
                    "length_delta": c["length_delta"], "indels": c["indels"],
                    "contains": c["contains"],
                    "modified_residues": "|".join(e.get("modified") or []),
                    "longest_shared_nt": c.get("lcs", ""),
                    "longest_shared_seq": c.get("shared", ""),
                    "same_gene_title": "yes" if same_gene else "no",
                    "method": "; ".join(methods) or "unknown",
                    "resolution_angstrom": res if res is not None else "",
                    "cations_modelled": "|".join(cations),
                    "ligands": "|".join(ligands),
                    "title": title[:160],
                })
    print(f"entries parsed: {len(entry_rows)}  (parse failures {n_parse_fail}, "
          f"protein-containing {n_protein})")
    print(f"candidate construct matches: {len(match_rows)}")

    with open(os.path.join(out_dir, "phase4x_a2_entry_census.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(entry_rows[0].keys()))
        w.writeheader()
        w.writerows(entry_rows)
    if match_rows:
        with open(os.path.join(out_dir, "phase4x_a2_sequence_matches.csv"), "w",
                  newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(match_rows[0].keys()))
            w.writeheader()
            w.writerows(sorted(match_rows, key=lambda r: (
                r["target"], _CLASS_RANK[r["match_class"]],
                r["substitutions"] + r["indels"], r["length_delta"])))

    # --- best match per target, and the grade the structure alone supports ----
    summary = []
    for tgt in ref_order:
        rows = [r for r in match_rows if r["target"] == tgt]
        best = None
        for r in [r for r in rows if r["match_class"] != "none"]:
            cand = {
                "pdb_id": r["pdb_id"], "chain": r["chain"],
                "backbone_match": r["backbone_match"] == "yes",
                "match_class": r["match_class"], "relation": r["relation"],
                "subs": r["substitutions"], "length_delta": r["length_delta"],
                "indels": r["indels"], "contains": r["contains"],
                "method": r["method"], "resolution": r["resolution_angstrom"],
                "cations": r["cations_modelled"], "ligands": r["ligands"],
                "dep_seq": r["dep_seq"], "title": r["title"],
                "modified": r["modified_residues"],
                "lcs": r["longest_shared_nt"], "dep_seq_len": len(r["dep_seq"]),
                "same_gene": r["same_gene_title"] == "yes",
            }
            def rank(c):
                tie = (-int(c["lcs"] or 0),) if c["match_class"] == "partial_overlap" \
                    else (c["subs"] + c["indels"], c["length_delta"])
                return (_CLASS_RANK[c["match_class"]],) + tie + (
                    0 if not c["modified"] else 1, 0 if c["cations"] else 1,
                    0 if c["ligands"] else 1, c["pdb_id"])
            if best is None or rank(cand) < rank(best):
                best = cand
        grade, why = structural_grade(best)
        sg = [r for r in rows if r["same_gene_title"] == "yes"]
        def sg_key(r):
            if r["match_class"] in ("exact", "close_variant"):
                tie = (r["substitutions"] + r["indels"], r["length_delta"])
            else:
                tie = (0, -int(r["longest_shared_nt"] or 0))
            return (_CLASS_RANK[r["match_class"]],) + tie + (r["pdb_id"],)
        sg = [r for r in sg if r["backbone_match"] == "yes"]
        sg_best = min(sg, key=sg_key) if sg else None
        rows = [r for r in rows if r["match_class"] != "none"]
        exact = sorted({r["pdb_id"] for r in rows if r["match_class"] == "exact"})
        close = sorted({r["pdb_id"] for r in rows if r["match_class"] == "close_variant"})
        dockable = sorted({r["pdb_id"] for r in rows
                           if r["match_class"] in ("exact", "close_variant")})
        with_cation = sorted({r["pdb_id"] for r in rows
                              if r["match_class"] in ("exact", "close_variant")
                              and r["cations_modelled"]})
        native_exact = sorted({r["pdb_id"] for r in rows
                               if r["match_class"] == "exact"
                               and not r["modified_residues"]})
        with_ligand = sorted({r["pdb_id"] + ":" + r["ligands"] for r in rows
                              if r["match_class"] in ("exact", "close_variant")
                              and r["ligands"]})
        summary.append({
            "target": tgt,
            "backbone": refs[tgt]["backbone"],
            "source": refs[tgt]["source"],
            "robin_construct": refs[tgt]["seq"],
            "n_candidate_matches": len(rows),
            "n_exact_structures": len(exact),
            "n_close_variant_structures": len(close),
            "exact_pdb_ids": "|".join(exact),
            "native_exact_pdb_ids": "|".join(native_exact),
            "close_variant_pdb_ids": "|".join(close),
            "dockable_pdb_ids": "|".join(dockable),
            "dockable_with_cation": "|".join(with_cation),
            "dockable_with_ligand": "|".join(with_ligand),
            "best_pdb_id": best["pdb_id"] if best else "",
            "best_chain": best["chain"] if best else "",
            "best_method": best["method"] if best else "",
            "best_resolution_angstrom": best["resolution"] if best else "",
            "best_dep_seq": best["dep_seq"] if best else "",
            "backbone_match": ("yes" if best["backbone_match"] else "no") if best else "",
            "match_class": best["match_class"] if best else "none",
            "relation": best["relation"] if best else "",
            "substitutions": best["subs"] if best else "",
            "length_delta": best["length_delta"] if best else "",
            "indels": best["indels"] if best else "",
            "contains": best["contains"] if best else "",
            "best_modified_residues": best["modified"] if best else "",
            "best_longest_shared_nt": best["lcs"] if best else "",
            "cations_modelled": best["cations"] if best else "",
            "ligand_bound": best["ligands"] if best else "",
            "n_same_gene_matches": len(sg),
            "best_same_gene_pdb_id": sg_best["pdb_id"] if sg_best else "",
            "best_same_gene_class": sg_best["match_class"] if sg_best else "",
            "best_same_gene_seq": sg_best["dep_seq"] if sg_best else "",
            "best_same_gene_subs": sg_best["substitutions"] if sg_best else "",
            "best_same_gene_length_delta": sg_best["length_delta"] if sg_best else "",
            "best_same_gene_shared_nt": sg_best["longest_shared_nt"] if sg_best else "",
            "best_same_gene_shared_seq": sg_best["longest_shared_seq"] if sg_best else "",
            "best_same_gene_cations": sg_best["cations_modelled"] if sg_best else "",
            "best_same_gene_title": (sg_best["title"][:120] if sg_best else ""),
            "grade_support_is_same_gene": (
                "yes" if (best and best.get("same_gene")) else ("no" if best else "")),
            "structural_grade_ceiling": grade,
            "structural_basis": why,
            "best_title": best["title"] if best else "",
        })
    with open(os.path.join(out_dir, "phase4x_a2_structural_half.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0].keys()))
        w.writeheader()
        w.writerows(summary)

    print("\nstructural half of A2 (grade ceiling from the structure match alone):")
    for s in summary:
        print(f"  {s['target']:24s} {s['backbone']:4s} "
              f"{s['structural_grade_ceiling']:14s} "
              f"{s['best_pdb_id'] or '-':6s} {s['match_class']:14s} "
              f"subs={s['substitutions']} dlen={s['length_delta']} "
              f"indels={s['indels']} cat={s['cations_modelled'] or '-'} "
              f"samegene={s['grade_support_is_same_gene']}"
              + (f"  [gene-best {s['best_same_gene_pdb_id']} "
                 f"{s['best_same_gene_class']}]" if s['best_same_gene_pdb_id'] else ""))
    print(f"\nwrote 3 tables to {out_dir}")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3])
