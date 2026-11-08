"""W9 step 1: public prior structures of CYP3A4 (P08684) and PXR (O75469) from RCSB (public API, no credentials).
Writes data/processed/atlas/prior_entries.csv (entry, release date, resolution, ligand SMILES) and mmCIFs to D:/cyp_scratch/atlas/prior (resumable).
python -P scripts/atlas/s1_fetch_priors.py"""
import json, os, sys, time, urllib.request
from pathlib import Path
import pandas as pd
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data/processed/atlas"; OUT.mkdir(parents=True, exist_ok=True)
CIF = Path("D:/cyp_scratch/atlas/prior"); CIF.mkdir(parents=True, exist_ok=True)
UA = {"User-Agent": "cypstruct-atlas/1.0", "Content-Type": "application/json"}

def post(url, body):
    req = urllib.request.Request(url, data=json.dumps(body).encode(), headers=UA)
    return json.load(urllib.request.urlopen(req, timeout=60))

def search(acc):
    q = {"query": {"type": "terminal", "service": "text", "parameters": {
        "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
        "operator": "exact_match", "value": acc}}, "return_type": "entry", "request_options": {"return_all_hits": True}}
    return [r["identifier"] for r in post("https://search.rcsb.org/rcsbsearch/v2/query", q)["result_set"]]

GQL = """query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id rcsb_accession_info{initial_release_date}
 rcsb_entry_info{resolution_combined} exptl{method}
 nonpolymer_entities{nonpolymer_comp{chem_comp{id formula_weight} rcsb_chem_comp_descriptor{SMILES}}}}}"""

rows = []
for prot, acc in (("CYP3A4", "P08684"), ("PXR", "O75469")):
    ids = search(acc); print(prot, len(ids), flush=True)
    for i in range(0, len(ids), 40):
        d = post("https://data.rcsb.org/graphql", {"query": GQL, "variables": {"ids": ids[i:i + 40]}})["data"]["entries"]
        for e in d:
            if not e: continue
            ligs = []
            for ne in e.get("nonpolymer_entities") or []:
                cc = ne["nonpolymer_comp"]
                smi = (cc.get("rcsb_chem_comp_descriptor") or {}).get("SMILES")
                if smi and (cc["chem_comp"].get("formula_weight") or 0) > 120 and cc["chem_comp"]["id"] not in ("HEM", "SO4", "GOL", "EDO", "PEG", "PO4", "DMS", "ACT", "CL", "NA", "MG", "ZN"):
                    ligs.append(f'{cc["chem_comp"]["id"]}:{smi}')
            res = (e["rcsb_entry_info"].get("resolution_combined") or [None])[0]
            rows.append(dict(protein=prot, entry=e["rcsb_id"], release=e["rcsb_accession_info"]["initial_release_date"][:10],
                             resolution=res, method=((e.get("exptl") or [{}])[0]).get("method"), ligands="|".join(ligs)))
df = pd.DataFrame(rows).sort_values(["protein", "entry"]); df.to_csv(OUT / "prior_entries.csv", index=False)
print(df.groupby("protein").release.agg(["count", "min", "max"]))
for e in df.entry:
    p = CIF / f"{e}.cif"
    if p.exists() and p.stat().st_size > 1000: continue
    for k in range(3):
        try:
            urllib.request.urlretrieve(f"https://files.rcsb.org/download/{e}.cif", p); break
        except Exception as ex:
            time.sleep(2)
    time.sleep(0.2)
print("done", sum(p.stat().st_size for p in CIF.glob("*.cif")) / 1e6, "MB")
