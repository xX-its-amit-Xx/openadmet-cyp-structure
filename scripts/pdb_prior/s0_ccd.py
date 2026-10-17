"""Step 0a: parse the wwPDB chemical component dictionary -> per-code metadata + per-atom ligand class table.
    python s0_ccd.py <components.cif.gz> <out_dir>"""
import sys, gzip
from pathlib import Path
import gemmi
import pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from common import classify_graph

src, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
meta, atoms = [], []


def handle(txt):
    d = gemmi.cif.read_string(txt)[0]
    code = d.name
    cc = d.find_values("_chem_comp.type")
    typ = str(cc[0]).strip("\"'") if len(cc) else ""
    t = d.find("_chem_comp_atom.", ["atom_id", "type_symbol", "pdbx_aromatic_flag"])
    if not len(t):
        return
    rows = [(r[0].strip('"'), r[1].upper(), r[2] == "Y") for r in t]
    hs = {r[0] for r in rows if r[1] in ("H", "D")}
    heavy = [r for r in rows if r[1] not in ("H", "D")]
    el = [r[1] for r in heavy]
    meta.append((code, typ, len(heavy), "C" in el))
    if "C" not in el or not (8 <= len(heavy) <= 60) or "saccharide" in typ.lower():
        return
    idx = {r[0]: k for k, r in enumerate(heavy)}
    nH = [0] * len(heavy)
    bonds = []
    for r in d.find("_chem_comp_bond.", ["atom_id_1", "atom_id_2", "value_order"]):
        a1, a2 = r[0].strip('"'), r[1].strip('"')
        o = {"SING": 1, "DOUB": 2, "TRIP": 3}.get(r[2], 1)
        i1, i2 = idx.get(a1), idx.get(a2)
        if i1 is not None and i2 is not None:
            bonds.append((i1, i2, o))
        elif i1 is not None and a2 in hs:
            nH[i1] += 1
        elif i2 is not None and a1 in hs:
            nH[i2] += 1
    cl = classify_graph(el, [r[2] for r in heavy], nH, bonds)
    for r, c in zip(heavy, cl):
        atoms.append((code, r[0], c))


buf = []
with gzip.open(src, "rt") as f:
    for line in f:
        if line.startswith("data_") and buf:
            try:
                handle("".join(buf))
            except Exception:
                pass
            buf = []
        buf.append(line)
if buf:
    handle("".join(buf))
pd.DataFrame(meta, columns=["code", "type", "nheavy", "hasC"]).to_parquet(out / "ccd_meta.parquet")
pd.DataFrame(atoms, columns=["code", "atom", "cls"]).to_parquet(out / "ccd_atomclass.parquet")
print(len(meta), len(atoms))
