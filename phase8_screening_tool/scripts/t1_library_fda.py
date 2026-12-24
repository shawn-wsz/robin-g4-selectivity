#!/usr/bin/env python3
"""Plan v7 T1 - Library B: FDA-approved drug substances with structures.

Plan v7's first choice was ChEMBL's approved-drug subset. This environment's proxy serves
`www.ebi.ac.uk` and `ftp.ebi.ac.uk` only for requests another plugin declares, so neither the
ChEMBL REST API nor its bulk FTP is reachable here and that route is closed. openFDA is open,
so the substitute is the regulator's own record.

The selection rule is fixed in advance rather than hand-picked: the distinct active
ingredients of approved drug applications in **Drugs@FDA**, taken as the openFDA facet
`count=products.active_ingredients.name.exact` with `limit=1000`, which returns each distinct
ingredient name once with the number of approved products carrying it. Structures are then
resolved by name through PubChem.

Combination products are dropped, because an ingredient string naming two substances has no
single structure. Everything dropped is counted and the counts are written to the log, so the
library's composition is auditable rather than asserted.

    python3 -I t1_library_fda.py <out_csv> <cache_dir> [limit]

Writes `<out_csv>` with id (PubChem CID), name, smiles, and n_products, plus a log beside it.
"""
import sys
import os
import csv
import json
import time
import urllib.parse
import urllib.request
import urllib.error

OUT_CSV = sys.argv[1]
CACHE = sys.argv[2]
LIMIT = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
os.makedirs(CACHE, exist_ok=True)
os.makedirs(os.path.dirname(os.path.abspath(OUT_CSV)), exist_ok=True)

FDA = ("https://api.fda.gov/drug/drugsfda.json"
       "?count=products.active_ingredients.name.exact&limit=%d" % LIMIT)
PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/%s/property/%s/CSV"
# PubChem renamed the SMILES properties; ask for the current name and fall back.
PROPS = ["SMILES,Title,MolecularFormula", "CanonicalSMILES,Title,MolecularFormula"]
PACE = 0.25          # PubChem asks for no more than 5 requests a second
RESOLVED = os.path.join(CACHE, "t1_fda_pubchem_resolved.json")


def get(url, tries=6, timeout=45):
    """GET with backoff on PubChem's ServerBusy, which is a throttle and not a failure."""
    delay = 1.0
    last = None
    for _ in range(tries):
        try:
            req = urllib.request.Request(url, headers={"Accept": "text/csv, application/json"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.status, r.read().decode("utf-8", "replace")
        except urllib.error.HTTPError as e:
            body = e.read().decode("utf-8", "replace")
            last = (e.code, body)
            if e.code in (404, 400):          # a name PubChem does not know; do not retry
                return e.code, body
            time.sleep(delay)
            delay = min(delay * 2, 20)
        except Exception as e:                # transport error
            last = (0, f"{type(e).__name__}: {e}")
            time.sleep(delay)
            delay = min(delay * 2, 20)
    return last if last else (0, "no response")


def is_combination(name):
    """Drugs@FDA writes a combination product's ingredients as one semicolon-joined string."""
    return (";" in name) or (" AND " in f" {name} ")


def main():
    t0 = time.time()
    code, body = get(FDA)
    if code != 200:
        raise SystemExit(f"openFDA returned {code}: {body[:300]}")
    terms = json.loads(body)["results"]
    print(f"openFDA distinct approved active ingredients returned: {len(terms)}", flush=True)

    singles, combos = [], 0
    for t in terms:
        nm = t["term"].strip()
        if is_combination(nm):
            combos += 1
            continue
        singles.append((nm, int(t["count"])))
    print(f"  combination products dropped: {combos}", flush=True)
    print(f"  single-substance names kept : {len(singles)}", flush=True)

    cache = {}
    if os.path.exists(RESOLVED):
        cache = json.load(open(RESOLVED))

    rows, unresolved = [], []
    for k, (nm, nprod) in enumerate(singles):
        if nm not in cache:
            rec = None
            for props in PROPS:
                st, bd = get(PUBCHEM % (urllib.parse.quote(nm, safe=""), props))
                if st == 200:
                    try:
                        rd = list(csv.DictReader(bd.splitlines()))
                    except Exception:
                        rd = []
                    if rd:
                        r0 = rd[0]
                        smi = r0.get("SMILES") or r0.get("CanonicalSMILES") or ""
                        if smi:
                            rec = {"cid": r0.get("CID", ""), "smiles": smi,
                                   "title": r0.get("Title", nm),
                                   "formula": r0.get("MolecularFormula", "")}
                    break
                if st == 400:
                    continue        # bad property list; try the fallback spelling
                break
            cache[nm] = rec
            time.sleep(PACE)
            if (k + 1) % 50 == 0:
                json.dump(cache, open(RESOLVED, "w"))
                got = sum(1 for v in cache.values() if v)
                print(f"  {k+1}/{len(singles)} names, {got} resolved "
                      f"({time.time()-t0:.0f}s)", flush=True)
        rec = cache[nm]
        if rec:
            rows.append({"id": f"CID{rec['cid']}", "name": nm, "smiles": rec["smiles"],
                         "pubchem_title": rec["title"], "formula": rec["formula"],
                         "n_products": nprod})
        else:
            unresolved.append(nm)
    json.dump(cache, open(RESOLVED, "w"))

    # One structure can serve several ingredient names (a free base and its salts resolve to
    # the same CID). Keep the first, and count the collapse.
    seen, dedup, dupes = set(), [], 0
    for r in rows:
        if r["id"] in seen:
            dupes += 1
            continue
        seen.add(r["id"])
        dedup.append(r)

    with open(OUT_CSV, "w", newline="") as f:
        w = csv.DictWriter(f, ["id", "name", "smiles", "pubchem_title", "formula",
                               "n_products"])
        w.writeheader()
        w.writerows(dedup)

    log = {
        "source": "openFDA Drugs@FDA, count=products.active_ingredients.name.exact",
        "openfda_terms": len(terms), "combinations_dropped": combos,
        "single_names": len(singles), "resolved": len(rows),
        "unresolved": len(unresolved), "duplicate_cids_dropped": dupes,
        "library_rows": len(dedup),
        "unresolved_names": sorted(unresolved)[:200],
        "retrieved": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "seconds": round(time.time() - t0, 1),
    }
    with open(OUT_CSV.replace(".csv", "_log.json"), "w") as f:
        json.dump(log, f, indent=2)
    print(json.dumps({k: v for k, v in log.items() if k != "unresolved_names"}, indent=2))


if __name__ == "__main__":
    main()
