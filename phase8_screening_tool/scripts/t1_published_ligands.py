#!/usr/bin/env python3
"""Plan v7 T5 - the published G-quadruplex ligands, assembled for scoring.

Phase 5b already resolved nine of them with a source, an accession and a verification note
per row, so those are taken from its committed table rather than resolved again. Plan v7 names
two the table lacks - CX-3543 (quarfloxin) and QN-302 - and those are fetched from PubChem by
name and checked before use: RDKit must parse the SMILES, and the formula RDKit computes from
the largest fragment must match the formula PubChem returns for that fragment. A name PubChem
cannot resolve is written out as unresolved rather than guessed at.

    python3 -I t1_published_ligands.py <phase5b_table> <out_csv> <cache_dir>
"""
import sys
import os
import csv
import json
import time
import urllib.parse
import urllib.request
import urllib.error

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")
P5B, OUT_CSV, CACHE = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(CACHE, exist_ok=True)

# Named in plan v7 T5 but absent from the Phase 5b table. The synonyms are the names the
# literature uses; PubChem is asked for each in turn and the first hit that verifies wins.
WANTED = {
    "CX-3543": ["CX-3543", "quarfloxin", "CX 3543"],
    "QN-302": ["QN-302", "QN 302"],
}
PUBCHEM = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/%s"
           "/property/SMILES,Title,MolecularFormula/CSV")


def get(url, tries=3, timeout=45):
    """PubChem answers this container with an immediate 503 PUGREST.ServerBusy rather than a
    transient one, as Phase 5b also found on 2026-12-21, so a few tries settle it and a long
    backoff only burns the clock."""
    delay = 1.0
    last = (0, "no response")
    for _ in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as r:
                return r.status, r.read().decode("utf-8", "replace")
        except urllib.error.HTTPError as e:
            last = (e.code, e.read().decode("utf-8", "replace"))
            if e.code in (400, 404, 503):
                return last
            time.sleep(delay)
            delay = min(delay * 2, 8)
        except Exception as e:
            last = (0, f"{type(e).__name__}: {e}")
            time.sleep(delay)
            delay = min(delay * 2, 8)
    return last


def verify(smiles, stated_formula):
    """Parse, take the largest fragment (standing rule 7), and check the formula."""
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None, "RDKit cannot parse the SMILES"
    whole = rdMolDescriptors.CalcMolFormula(m)
    parent = rdMolStandardize.LargestFragmentChooser().choose(m)
    pf = rdMolDescriptors.CalcMolFormula(parent)
    note = (f"RDKit formula {whole} (largest fragment {pf}); "
            f"PubChem states {stated_formula}")
    # PubChem's formula is for the whole deposited record; compare after stripping charge
    # and the hydrate/salt notation both sides can carry.
    norm = lambda s: s.replace("+", "").replace("-", "").replace(".", "")
    ok = norm(whole) == norm(stated_formula) or norm(pf) == norm(stated_formula)
    return (parent if ok else None), note + ("; formulas agree" if ok else
                                             "; FORMULAS DISAGREE, row not used")


def main():
    rows = []
    src = pd.read_csv(P5B)
    for _, r in src[src["resolved"] == 1].iterrows():
        rows.append(dict(id=str(r["accession"]), name=str(r["ligand"]),
                         smiles=str(r["smiles"]), source=str(r["source"]),
                         accession=str(r["accession"]),
                         provenance="phase5b_published_ligands.csv (committed)"))
    print(f"from the committed Phase 5b table: {len(rows)} ligands "
          f"({', '.join(x['name'] for x in rows)})", flush=True)

    unresolved = []
    for want, synonyms in WANTED.items():
        got = None
        for syn in synonyms:
            st, bd = get(PUBCHEM % urllib.parse.quote(syn, safe=""))
            if st != 200:
                print(f"  {want} as `{syn}`: HTTP {st}", flush=True)
                time.sleep(0.3)
                continue
            rd = list(csv.DictReader(bd.splitlines()))
            if not rd:
                continue
            r0 = rd[0]
            smi = r0.get("SMILES") or r0.get("CanonicalSMILES") or ""
            if not smi:
                continue
            parent, note = verify(smi, r0.get("MolecularFormula", ""))
            print(f"  {want} as `{syn}`: CID {r0.get('CID')} - {note}", flush=True)
            if parent is not None:
                got = dict(id=f"CID{r0.get('CID')}", name=want, smiles=smi,
                           source="PubChem", accession=f"PubChem CID {r0.get('CID')}",
                           provenance=f"resolved by name `{syn}` 2026-12-24; {note}")
                break
            time.sleep(0.3)
        if got:
            rows.append(got)
        else:
            unresolved.append(want)
            print(f"  {want}: UNRESOLVED", flush=True)

    pd.DataFrame(rows).to_csv(OUT_CSV, index=False)
    log = {"from_phase5b": int((src["resolved"] == 1).sum()),
           "added_from_pubchem": len(rows) - int((src["resolved"] == 1).sum()),
           "unresolved": unresolved, "total": len(rows),
           "names": [r["name"] for r in rows]}
    with open(OUT_CSV.replace(".csv", "_log.json"), "w") as f:
        json.dump(log, f, indent=2)
    print(json.dumps(log, indent=2))


if __name__ == "__main__":
    main()
