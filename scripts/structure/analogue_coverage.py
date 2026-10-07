"""S0 of PREREG_functional_analogue_transfer: how many ligands have an identical-CCD complex in a functional-analogue protein?
Queries the public RCSB Search API per ligand CCD code. No structures are downloaded here. Read-only.
"""
import json, sys, time, urllib.request, collections
import pandas as pd
ANALOGUE = {"O75469": "PXR", "Q14994": "CAR", "P02768": "HSA", "P02763": "AGP1", "P08183": "P-gp(h)", "P21447": "P-gp(m)", "Q9UNQ0": "BCRP"}
CONTROL = {"P00918": "CA2", "P07900": "HSP90a", "O60885": "BRD4", "P00734": "thrombin", "P07477": "trypsin", "P24941": "CDK2"}
def search(ccd, accs):
    q = {"query": {"type": "group", "logical_operator": "and", "nodes": [
        {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id", "operator": "exact_match", "value": ccd}},
        {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession", "operator": "in", "value": list(accs)}}]},
        "return_type": "entry", "request_options": {"paginate": {"start": 0, "rows": 200}}}
    req = urllib.request.Request("https://search.rcsb.org/rcsbsearch/v2/query", data=json.dumps(q).encode(), headers={"Content-Type": "application/json"})
    try:
        r = urllib.request.urlopen(req, timeout=60)
        if r.status == 204: return []
        return [x["identifier"] for x in json.load(r).get("result_set", [])]
    except urllib.error.HTTPError as e:
        return [] if e.code in (204, 404) else (_ for _ in ()).throw(e)
def run(label, ids):
    rows = []
    for ccd in ids:
        a = search(ccd, ANALOGUE); c = search(ccd, CONTROL)
        rows.append({"ccd": ccd, "n_analogue_entries": len(a), "n_control_entries": len(c), "analogue_entries": ";".join(a[:30]), "control_entries": ";".join(c[:30])}); time.sleep(0.15)
    df = pd.DataFrame(rows); df.to_csv(f"data/processed/analogue_transfer/coverage_{label}.csv", index=False)
    cov = int((df.n_analogue_entries > 0).sum()); cc = int((df.n_control_entries > 0).sum())
    print(f"{label}: {len(df)} ligands | >=1 analogue complex: {cov} | >=1 control complex: {cc} | both: {int(((df.n_analogue_entries>0)&(df.n_control_entries>0)).sum())}")
    return df
if __name__ == "__main__":
    val = pd.read_csv("data/processed/validation_ligands.csv")
    df = run("val87", val["id"].astype(str).tolist())
    print(df[df.n_analogue_entries > 0].sort_values("n_analogue_entries", ascending=False).head(15)[["ccd", "n_analogue_entries", "n_control_entries"]].to_string(index=False))
