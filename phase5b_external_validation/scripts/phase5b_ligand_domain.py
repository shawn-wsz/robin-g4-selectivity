#!/usr/bin/env python3
"""Phase 5b, experiment 5b-3 — published-ligand agreement, qualitative.

Pre-registered in prereg_addendum_2026-12-21.md section 4, committed before this ran. The
ligand list was frozen there before any similarity was computed.

The pre-registered pipeline check in addendum section 4 FAILED on the first run and caught a
specification error in the addendum itself: it named the 19,190-compound complete-case set as
the library. The applicability domain is a property of the screened library, not of the subset
with a complete call on 14 targets, and Phase 1's reference values are against the full 24,572.
Mitoxantrone is the proof: it is in the full library at Tanimoto 1.000 with zero quadruplex
hits, exactly as Phase 1 reports, and it is absent from the complete-case set because its MTOR,
NRAS and TERRA calls are NaN. The primary library here is therefore the full one, and the
complete-case value is reported beside it. The change is declared in results.md section 4.

prereg.md section 3.3: agreement with published G-quadruplex ligands is qualitative only,
because almost all of them fail this project's own applicability gate. This measures how far
they fail it: maximum ECFP4 Tanimoto to the ROBIN library against the standing 0.4 floor,
exact-structure membership by InChIKey, and, for any ligand actually in the library, its ROBIN
hit calls, which are ROBIN labels and so may be quoted.

Structures come from phase5b_published_ligands.csv, resolved by database lookup and committed
with the accession of every row, so this script needs no network. Several database entries are
salts; the similarity that matters is the parent compound's, so each structure is reduced to
its largest fragment and the as-deposited number is reported beside it.

Two structures in that table did not come from a lookup made here, and the deviation from the
addendum's "database lookup only" is recorded in amendment A1 of
prereg_addendum_2026-12-21.md: pyridostatin and PhenDC3 were supplied by the project owner on
2026-12-23, the first because PubChem refused this container on five separate attempts and
ChEBI has no entry, the second because CHEBI:235412's deposited SMILES does not parse under
RDKit's valence rules. Both were checked against their records' own formulae before being
committed; the checks are in the table's note column. Resolving pyridostatin makes the
pre-registered 0.328 arm of the pipeline check testable, so it is now in phase1_check.

    python3 -I phase5b_ligand_domain.py <robin_repo_dir> <ligand_csv> <out_dir>
"""
import sys, os, json
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger, DataStructs
from rdkit.Chem import rdFingerprintGenerator, inchi, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")
REPO, LIGCSV, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(OUT, exist_ok=True)
SMM = os.path.join(REPO, "SMM_full_results")
EXCL = ["MYCN"]                 # Phase 1's primary set
FLOOR = 0.4                     # the project's standing applicability threshold
RADIUS, NBITS = 2, 2048         # ECFP4, as in Phase 2

# ---------- 1. ROBIN library, the same complete-case set Phase 1 and 2 used ----------
seq = pd.read_csv(os.path.join(SMM, "SMM_Sequence_Table_hit_rates.csv"))
g4 = seq[seq["Structure Type"] == "G-quadruplex"]
dna = sorted(g4.loc[g4["Biomolecule Type"] == "DNA", "Nucleic Acid Target"])
rna = sorted(g4.loc[g4["Biomolecule Type"] == "RNA", "Nucleic Acid Target"])
TGT = [t for t in dna if t not in EXCL] + [t for t in rna if t not in EXCL]
cols = [t + "_hit" for t in TGT]
# For reporting a library compound's own ROBIN calls, use every target in the screen, not the
# 14-target complete-case set: these are label facts about that compound, not a ranking.
G4_ALL = sorted(g4["Nucleic Acid Target"])
NONG4_ALL = sorted(seq.loc[seq["Structure Type"] != "G-quadruplex", "Nucleic Acid Target"])

lib = pd.read_csv(os.path.join(SMM, "SMM_Target_Hits.csv"))
assert len(lib) == 24572, len(lib)
cc_mask = lib[cols].notna().all(axis=1).to_numpy()        # Phase 1's complete-case subset
assert int(cc_mask.sum()) == 19190, int(cc_mask.sum())

gen = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=NBITS)
lib_mols, lib_fps, lib_keep = [], [], []
for i, smi in enumerate(lib["Smile"]):
    m = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
    if m is None:
        continue
    lib_mols.append(m); lib_fps.append(gen.GetFingerprint(m)); lib_keep.append(i)
cc_fp_mask = np.array([cc_mask[i] for i in lib_keep])
cc_fps = [f for f, k in zip(lib_fps, cc_fp_mask) if k]
print(f"[shape] library={len(lib)} parsed={len(lib_fps)} complete-case={len(cc_fps)} "
      f"targets={len(TGT)}")
key_to_row = {}
for j, m in enumerate(lib_mols):
    key_to_row.setdefault(inchi.MolToInchiKey(m), lib_keep[j])

largest = rdMolStandardize.LargestFragmentChooser()


def best_match(mol):
    """Highest Tanimoto against the full screened library, and against Phase 1's subset."""
    sims = np.asarray(DataStructs.BulkTanimotoSimilarity(gen.GetFingerprint(mol), lib_fps))
    b = int(np.argmax(sims))
    return float(sims[b]), str(lib.loc[lib_keep[b], "Name"]), float(sims[cc_fp_mask].max())


# ---------- 2. the published ligands ----------
lig = pd.read_csv(LIGCSV)
rows = []
for _, L in lig.iterrows():
    base = dict(ligand=L["ligand"], rationale=L["rationale"],
                source=L["source"] if L["resolved"] else "",
                accession=L["accession"] if L["resolved"] else "",
                resolved_name=L["resolved_name"] if L["resolved"] else "")
    blank = dict(max_tanimoto=np.nan, max_tanimoto_as_deposited=np.nan,
                 max_tanimoto_complete_case_19190=np.nan,
                 nearest_library_compound="", is_salt_entry=0, in_library=0, in_domain=0,
                 n_g4_hits="", n_g4_screened="", n_nonG4_hits="", n_nonG4_screened="",
                 g4_targets_hit="", parent_inchikey="")
    if not L["resolved"] or not isinstance(L["smiles"], str) or not L["smiles"]:
        rows.append({**base, **blank, "status": "unresolved", "note": L["note"]})
        continue
    m = Chem.MolFromSmiles(L["smiles"])
    if m is None:
        rows.append({**base, **blank, "status": "unparsed_smiles",
                     "note": "RDKit could not parse the deposited SMILES"})
        continue
    parent = largest.choose(m)
    mx_dep, _, _ = best_match(m)
    mx, near, mx_cc = best_match(parent)
    key = inchi.MolToInchiKey(parent)
    row_in_lib = key_to_row.get(key)
    n_hits, tl, n_scr, n_non_h, n_non_s = "", [], "", "", ""
    if row_in_lib is not None:
        r0 = lib.loc[row_in_lib]
        g4c = {t: r0[t + "_hit"] for t in G4_ALL if t + "_hit" in lib.columns}
        nnc = {t: r0[t + "_hit"] for t in NONG4_ALL if t + "_hit" in lib.columns}
        tl = [t for t, c in g4c.items() if c == 1]
        n_hits, n_scr = len(tl), int(sum(pd.notna(v) for v in g4c.values()))
        n_non_h = int(sum(v == 1 for v in nnc.values()))
        n_non_s = int(sum(pd.notna(v) for v in nnc.values()))
    rows.append({**base, "status": "resolved", "max_tanimoto": round(mx, 3),
                 "max_tanimoto_as_deposited": round(mx_dep, 3),
                 "max_tanimoto_complete_case_19190": round(mx_cc, 3),
                 "nearest_library_compound": near,
                 "is_salt_entry": int("." in L["smiles"]),
                 "in_library": int(row_in_lib is not None),
                 "in_domain": int(mx >= FLOOR), "n_g4_hits": n_hits,
                 "n_g4_screened": n_scr, "n_nonG4_hits": n_non_h,
                 "n_nonG4_screened": n_non_s,
                 "g4_targets_hit": "|".join(tl), "parent_inchikey": key,
                 "note": f'parent formula {rdMolDescriptors.CalcMolFormula(parent)}'})

# Fix the column order explicitly. Taking it from the first row's keys, as pandas does by
# default, makes the committed table's layout depend on whether the first ligand in the input
# happens to be resolved — it shifted once, when pyridostatin was resolved on 2026-12-23.
COLUMNS = ["ligand", "rationale", "source", "accession", "resolved_name", "max_tanimoto",
           "max_tanimoto_as_deposited", "max_tanimoto_complete_case_19190",
           "nearest_library_compound", "is_salt_entry", "in_library", "in_domain", "n_g4_hits",
           "n_g4_screened", "n_nonG4_hits", "n_nonG4_screened", "g4_targets_hit",
           "parent_inchikey", "status", "note"]
df = pd.DataFrame(rows)
assert set(df.columns) == set(COLUMNS), set(df.columns) ^ set(COLUMNS)
df = df[COLUMNS].sort_values("max_tanimoto", ascending=False, na_position="last")
df.to_csv(os.path.join(OUT, "phase5b_ligand_domain.csv"), index=False)

# ---------- 3. the library's own similarity scale, for the panel ----------
# A max-Tanimoto number means nothing without the distribution it sits in. Leave-one-out
# nearest-neighbour similarity on a fixed random sample of the library gives that scale.
rng = np.random.default_rng(0)
samp = rng.choice(len(lib_fps), size=2000, replace=False)
nn = []
for i in samp:
    s = np.asarray(DataStructs.BulkTanimotoSimilarity(lib_fps[i], lib_fps))
    s[i] = -1.0
    nn.append(float(s.max()))
nn = np.asarray(nn)
pd.DataFrame({"nn_tanimoto": nn}).to_csv(
    os.path.join(OUT, "phase5b_library_nn_tanimoto.csv"), index=False)

res = df[df["status"] == "resolved"]
summary = dict(
    experiment="5b-3 published-ligand agreement, qualitative",
    applicability_floor=FLOOR, fingerprint=f"ECFP4 radius {RADIUS}, {NBITS} bits",
    salt_handling="largest fragment chosen before fingerprinting; as-deposited value kept",
    library_n=int(len(lib_fps)), library_complete_case_n=int(len(cc_fps)),
    library_source="ROBIN SMM_Target_Hits.csv, the full screened library",
    n_ligands=int(len(df)), n_resolved=int(len(res)),
    n_in_domain=int(res["in_domain"].sum()), n_in_library=int(res["in_library"].sum()),
    in_library_calls={r["ligand"]: dict(
        library_id=r["nearest_library_compound"], g4_hits=r["n_g4_hits"],
        g4_screened=r["n_g4_screened"], nonG4_hits=r["n_nonG4_hits"],
        nonG4_screened=r["n_nonG4_screened"], g4_targets_hit=r["g4_targets_hit"])
        for _, r in res.iterrows() if r["in_library"] == 1},
    unresolved={r["ligand"]: r["note"] for _, r in df.iterrows() if r["status"] != "resolved"},
    max_tanimoto={r["ligand"]: r["max_tanimoto"] for _, r in res.iterrows()},
    library_nn_tanimoto=dict(
        n_sampled=int(nn.size), median=round(float(np.median(nn)), 3),
        p05=round(float(np.percentile(nn, 5)), 3), p95=round(float(np.percentile(nn, 95)), 3),
        frac_below_floor=round(float((nn < FLOOR).mean()), 3)),
    phase1_check=dict(
        expected={"BRACO-19": 0.358, "pyridostatin": 0.328, "TMPyP4": 0.238,
                  "mitoxantrone": 1.000},
        observed={r["ligand"]: r["max_tanimoto"] for _, r in res.iterrows()
                  if r["ligand"] in ("BRACO-19", "pyridostatin", "TMPyP4", "mitoxantrone")}))
with open(os.path.join(OUT, "phase5b_ligand_domain_summary.json"), "w") as f:
    json.dump(summary, f, indent=2)

print(df[["ligand", "status", "accession", "max_tanimoto",
          "max_tanimoto_complete_case_19190", "max_tanimoto_as_deposited", "is_salt_entry",
          "in_domain", "in_library", "n_g4_hits", "n_g4_screened", "n_nonG4_hits",
          "nearest_library_compound"]].to_string(index=False))
print(json.dumps({k: summary[k] for k in
                  ("n_resolved", "n_in_domain", "n_in_library", "in_library_calls",
                   "unresolved",
                   "library_nn_tanimoto", "phase1_check")}, indent=2))
