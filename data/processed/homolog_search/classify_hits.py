"""Classify Foldseek hits as P450 or not using database annotations, not names.
PDB targets  -> RCSB GraphQL entity annotations: Pfam PF00067 or CATH 1.10.630.10 = P450.
Swiss-Prot   -> UniProt xref_pfam contains PF00067 = P450.
"""
import csv, json, re, sys, urllib.request, urllib.parse, collections, time
COLS = "query,target,evalue,bits,alntmscore,qtmscore,ttmscore,lddt,prob,fident,qstart,qend,tstart,tend,qcov,tcov,alnlen,taxname".split(",")
def rows(path): return [dict(zip(COLS, l.rstrip("\n").split("\t"))) for l in open(path, encoding="utf-8")]
def post(url, body, hdr):
    req = urllib.request.Request(url, data=body, headers=hdr)
    return json.load(urllib.request.urlopen(req, timeout=90))
def rcsb(entries):
    out = {}
    for i in range(0, len(entries), 80):
        batch = entries[i:i+80]
        q = 'query{entries(entry_ids:%s){rcsb_id polymer_entities{rcsb_polymer_entity{pdbx_description} rcsb_polymer_entity_container_identifiers{auth_asym_ids asym_ids} rcsb_polymer_entity_annotation{type annotation_id name}}}}' % json.dumps(batch)
        d = post("https://data.rcsb.org/graphql", json.dumps({"query": q}).encode(), {"Content-Type": "application/json"})
        for e in d["data"]["entries"] or []:
            for pe in e["polymer_entities"] or []:
                ids = pe["rcsb_polymer_entity_container_identifiers"]
                ann = pe["rcsb_polymer_entity_annotation"] or []
                desc_p450 = bool(re.search(r"p450|cyp\d|cytochrome p|cyp[0-9]{1,3}[a-z]", (pe["rcsb_polymer_entity"]["pdbx_description"] or ""), re.I))
                is450 = desc_p450 or any((a["annotation_id"] == "PF00067") or (a["annotation_id"] == "1.10.630.10") or ("P450" in (a["name"] or "").upper()) for a in ann)
                fam = sorted({a["name"] for a in ann if a["type"] in ("Pfam", "CATH")})[:3]
                for ch in set((ids["auth_asym_ids"] or []) + (ids["asym_ids"] or [])):
                    out[(e["rcsb_id"].upper(), ch)] = (is450, pe["rcsb_polymer_entity"]["pdbx_description"], fam)
        time.sleep(0.3)
    return out
def uniprot(accs):
    out = {}
    for i in range(0, len(accs), 40):
        b = accs[i:i+40]
        url = "https://rest.uniprot.org/uniprotkb/search?" + urllib.parse.urlencode({"query": "accession:(" + " OR ".join(b) + ")", "fields": "accession,protein_name,xref_pfam,organism_name", "format": "tsv", "size": 500})
        try: txt = urllib.request.urlopen(url, timeout=90).read().decode()
        except Exception as ex: print('uniprot batch failed', i, ex); continue
        for l in txt.strip().split("\n")[1:]:
            p = l.split("\t"); out[p[0]] = ("PF00067" in p[2], p[1], p[3] if len(p) > 3 else "")
    return out
def classify(path):
    R = rows(path)
    if "PDB" in path.split("__")[-1] and "Swiss" not in path:
        keys = []
        for r in R:
            m = re.match(r"([0-9a-z]{4})-assembly\d+(?:\.cif\.gz)?_([A-Za-z0-9]+)", r["target"]); keys.append((m.group(1).upper(), m.group(2).split("-")[0]) if m else None)
        ann = rcsb(sorted({k[0] for k in keys if k}))
        for r, k in zip(R, keys):
            a = ann.get(k) or ann.get((k[0], k[1][:1])) if k else None
            r["is450"], r["desc"], r["fam"] = (a if a else (None, "?", []))
            r["id"] = f"{k[0]}_{k[1]}" if k else r["target"]
    else:
        accs = [(re.match(r"AF-([A-Z0-9]+)-F", r["target"]) or re.match(r"([A-Z0-9]{6,10})", r["target"])).group(1) if (re.match(r"AF-([A-Z0-9]+)-F", r["target"]) or re.match(r"([A-Z0-9]{6,10})", r["target"])) else "NA" for r in R]
        ann = uniprot(sorted(set(a for a in accs if a != "NA")))
        for r, ac in zip(R, accs):
            a = ann.get(ac, (None, "?", ""))
            r["is450"], r["desc"], r["fam"], r["id"] = a[0], a[1], [a[2]], ac
    return R
if __name__ == "__main__":
    for name in sys.argv[1:]:
        R = classify(f"out/{name}.tsv"); json.dump(R, open(f"out/{name}.classified.json", "w"))
        n450 = sum(1 for r in R if r["is450"]); nun = sum(1 for r in R if r["is450"] is None)
        non = sorted((r for r in R if r["is450"] is False), key=lambda r: -float(r["alntmscore"]))
        print(f"\n=== {name}: {len(R)} hits | P450 {n450} | NOT P450 {len(non)} | unannotated {nun}")
        for r in non[:12]:
            print(f"  TM {float(r['alntmscore']):.2f} id {float(r['fident'])*100:4.1f}% qcov {float(r['qcov']):.2f} tcov {float(r['tcov']):.2f}  {r['id']:12} {r['desc'][:60]} | {', '.join(map(str, r['fam']))[:50]}")
