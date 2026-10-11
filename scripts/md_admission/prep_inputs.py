"""Export the 87 validation crystals' ligand heavy atoms, core CA and protein heavy atoms to one npz for the Explorer admission job."""
import sys, json, numpy as np, pandas as pd, gemmi
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src"))
from cypstruct import pose as P
core = set(json.load(open("D:/cyp_scratch/rigid_core.json"))["core_residues"])
val = pd.read_csv(ROOT / "data/processed/validation_ligands.csv").set_index("id")
out = {}; 
for L, r in val.iterrows():
    cif = ROOT / "data/reference/rcsb" / f"{r.pdb.upper()}.cif"; st = gemmi.read_structure(str(cif)); st.setup_entities()
    chain = next(c.name for c in st[0] if any(x.name.strip().upper() == L for x in c))
    c = P.load_structure(cif, ligand_code=L, assembly_chain=chain)
    ca = np.array([[k[1], *x] for k, x in zip(c.prot_key, c.prot_xyz) if k[2] == "CA" and k[1] in core])
    out[f"{L}__lig"] = c.lig_xyz; out[f"{L}__ca"] = ca; out[f"{L}__prot"] = c.prot_xyz
    print(L, r.pdb, chain, len(c.lig_xyz), len(ca), flush=True)
np.savez_compressed("D:/cyp_scratch/admission_inputs.npz", **out); print("saved", len(out) // 3)
