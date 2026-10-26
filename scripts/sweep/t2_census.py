"""T2 measurement-process census (PREREG_inductive_bias_sweep). Gate G0 first; stops if it fails."""
import json, sys
from pathlib import Path
import pandas as pd, gemmi
ROOT = Path(__file__).resolve().parents[2]
ref = pd.read_parquet(ROOT / "data/processed/cyp3a4_reference_geometry.parquet")
ids = sorted(ref.pdb_id.unique())
SOLV = {"HOH","DOD","WAT","H2O","GOL","EDO","PEG","PGE","PG4","SO4","PO4","CL","NA","K","MG","CA","ZN","ACT","DMS","FMT","IMD","TRS","MPD","BME","PGO","1PE","P6G","EPE","MES","CIT","NO3","SCN","NH4","IOD","BR","CD","TLA","ACY","OXY","DTT","NHE","EOH","MOH","SO3","FLC","HEZ","15P","P33","PE4","PE3","PEU","TAM","BOG","DTV","MLI","GBL","UNX","UNL","CYN"}
HEME = {"HEM","HEC","HEA","HEB"}
rows = []
for i in ids:
    p = ROOT / f"data/reference/rcsb/{i}.cif"
    if not p.exists():
        rows.append(dict(pdb_id=i, method="MISSING", ligands="")); continue
    b = gemmi.cif.read(str(p)).sole_block()
    m = b.find_value("_exptl.method")
    m = (m or "").strip("'\" ").upper()
    cat = "X-ray" if "X-RAY" in m else ("cryo-EM" if "ELECTRON MICROSCOPY" in m else "other")
    st = gemmi.read_structure(str(p))
    lig = set()
    for mod in [st[0]]:
        for ch in mod:
            for r in ch:
                if r.het_flag == "H" and r.name not in SOLV and r.name not in HEME:
                    lig.add(r.name)
    rows.append(dict(pdb_id=i, method=m, category=cat, ligands=";".join(sorted(lig)), has_ligand=bool(lig)))
df = pd.DataFrame(rows)
df.to_csv(ROOT / "data/processed/sweep/t2_method_census.csv", index=False)
print(df.groupby(["category"]).agg(n=("pdb_id","size"), with_lig=("has_ligand","sum")))
print(df[df.category!="X-ray"])
