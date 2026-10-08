"""Stage 2: ligand observation table (one row per ligand copy contacting a CYP3A4 chain) with
coordination + chemistry classes. Writes ligand_observations.csv and ligand_atoms_heme_frame.npz."""
import sys, os, json, pickle, collections
from pathlib import Path
import numpy as np, pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors, Lipinski
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[3]
PK, OUT = Path(sys.argv[1]), Path(sys.argv[2])
rows = pickle.load(open(PK, "rb"))
smi = json.load(open(ROOT / "data/reference/ligand_smiles.json"))
# SMILES for codes missing from the repo file, written by hand from RCSB chemical names (stereo omitted)
smi.update({
 "TPF": "OC(Cn1cncn1)(Cn1cncn1)c1ccc(F)cc1F",   # fluconazole
 "PMF": "O=S(=O)(F)Cc1ccccc1",                   # PMSF
 "G0Y": "CC(C)(C)OC(=O)NC(Cc1ccccc1)CSC(Cc1ccccc1)C(=O)NCCc1cccnc1",
 "G1D": "CC(C)(C)OC(=O)NC(Cc1ccccc1)CNC(Cc1ccccc1)C(=O)NCCc1cccnc1",
})
ADDITIVES = {"GLN", "PG0", "PG4"}  # glutamine, glycol fragments: crystallisation additives, not ligands
STER = Chem.MolFromSmarts("[#6]1~[#6]~[#6]~[#6]2~[#6](~[#6]~1)~[#6]~[#6]~[#6]1~[#6]~2~[#6]~[#6]~[#6]2~[#6]~[#6]~[#6]~[#6]~1~2")
AMIDE = Chem.MolFromSmarts("[NX3][CX3](=[OX1])")
ACID = Chem.MolFromSmarts("[$([CX3](=O)[OX2H1]),$([CX3](=O)[OX1-]),$(S(=O)(=O)[OX2H1]),$(c1nn[nH]n1)]")
BASE = Chem.MolFromSmarts("[NX3;!$(N-[#6]=[#7,#8,#16]);!$(N-a);!$(N-S);!$(N-[#7,#8]);!$(N-C=C);!$(N#*);!$(N-C#N)]([#6;!$(C=*)])")
QUAT = Chem.MolFromSmarts("[N+;!$(N=O);!$(N-[O-])]")
AZN = Chem.MolFromSmarts("[nX2;r5,r6]")

def chem_feats(s):
    m = Chem.MolFromSmiles(s)
    if m is None: return None
    ri = m.GetRingInfo()
    arings = [set(r) for r in ri.AtomRings() if all(m.GetAtomWithIdx(i).GetIsAromatic() for i in r)]
    # largest fused aromatic system
    comp = []
    for r in arings:
        merged = [c for c in comp if c & r]
        new = set(r)
        for c in merged: new |= c; comp.remove(c)
        comp.append(new)
    fused = 0
    for c in comp:
        fused = max(fused, sum(1 for r in arings if r <= c))
    return dict(heavy=m.GetNumHeavyAtoms(), mw=Descriptors.MolWt(m), logp=Crippen.MolLogP(m),
                fsp3=rdMolDescriptors.CalcFractionCSP3(m), n_arom=len(arings), fused_arom=fused,
                n_amide=len(m.GetSubstructMatches(AMIDE)), maxring=max([len(r) for r in ri.AtomRings()] or [0]),
                steroid=m.HasSubstructMatch(STER), acid=m.HasSubstructMatch(ACID),
                base=m.HasSubstructMatch(BASE), quat=m.HasSubstructMatch(QUAT),
                n_hetero=sum(1 for a in m.GetAtoms() if a.GetSymbol() not in ("C", "H")),
                has_azn=m.HasSubstructMatch(AZN), n_hbd=Lipinski.NumHDonors(m))

def chem_class(f):
    if f["heavy"] >= 40 or f["maxring"] >= 12 or f["n_amide"] >= 3: return "peptidomimetic_macrocycle"
    if f["steroid"] or (f["logp"] >= 4 and f["n_hetero"] <= 3 and f["fsp3"] >= 0.5): return "steroid_lipophilic"
    if f["fused_arom"] >= 3 or (f["n_arom"] >= 3 and f["fsp3"] <= 0.2): return "planar_polyaromatic"
    if f["acid"] or f["base"] or f["quat"]: return "charged_ionisable"
    return "other_druglike"

def bond_graph(xyz, el):
    d = np.linalg.norm(xyz[:, None] - xyz[None], axis=2)
    cov = {"C": .76, "N": .71, "O": .66, "S": 1.05, "F": .57, "CL": 1.02, "BR": 1.2, "P": 1.07}
    r = np.array([cov.get(e.upper(), .8) for e in el])
    A = (d < (r[:, None] + r[None] + 0.35)) & (d > 0.1)
    return A

def donor_kind(xyz, el, k):
    """k = index of coordinating atom. 'aromN' if sp2 N in planar 5/6 ring with 2 heavy neighbours."""
    if el[k].upper() != "N": return el[k].upper()
    A = bond_graph(xyz, el); nb = np.where(A[k])[0]
    if len(nb) == 1: return "N_terminal"          # nitrile / primary amine
    if len(nb) >= 3: return "N_sp3_or_subst"
    # find ring size<=6 through k
    import itertools
    def ring_from(k):
        a, b = nb
        # BFS from a to b avoiding k
        prev = {a: None}; q = [a]; depth = {a: 0}
        while q:
            u = q.pop(0)
            if u == b: break
            for v in np.where(A[u])[0]:
                if v == k or v in prev: continue
                if depth[u] + 1 > 5: continue
                prev[v] = u; depth[v] = depth[u] + 1; q.append(v)
        if b not in prev: return None
        path = [b]
        while prev[path[-1]] is not None: path.append(prev[path[-1]])
        return path + [k]
    ring = ring_from(k)
    if ring is None or len(ring) > 6: return "N_chain2"
    P = xyz[ring]; c = P - P.mean(0); n = np.linalg.svd(c)[2][-1]
    rms = np.sqrt(((c @ n) ** 2).mean())
    return "aromN" if rms < 0.12 else "N_ring_nonplanar"

obs = []; atoms = {}
# assign each ligand copy to the chain with most contacts
best = {}
for ri, r in enumerate(rows):
    for li, l in enumerate(r["ligs"]):
        key = (r["pdb"], l["lchain"], l["seq"], l["code"])
        sc = (l["ncont"], -l["minFe"])
        if key not in best or sc > best[key][0]: best[key] = (sc, ri, li)
for key, (sc, ri, li) in sorted(best.items()):
    r = rows[ri]; l = r["ligs"][li]
    if l["code"] in ADDITIVES or l["ncont"] < 3: continue
    X = l["xyz_f"]; el = l["elems"]
    dFe = np.linalg.norm(X, axis=1)
    k = int(np.argmin(dFe))
    cen = X.mean(0)
    cf = chem_feats(smi[l["code"]]) if l["code"] in smi else None
    dk = donor_kind(X, el, k) if dFe[k] <= 3.0 else None
    coord = dFe[k] <= 2.8 and el[k].upper() in ("N", "O", "S")
    site = "active_site" if dFe[k] <= 8.0 else "peripheral"
    if site == "peripheral": cls = "peripheral_site"
    elif coord and dk == "aromN": cls = "coord_azole_pyridine"
    elif coord and el[k].upper() == "N": cls = "coord_other_N"
    elif coord: cls = "coord_O_S"
    else: cls = "noncoord_typeI"
    # long axis vs heme normal
    c = X - cen; u, s, vt = np.linalg.svd(c, full_matrices=False)
    ax = vt[0]; tilt = float(np.degrees(np.arccos(abs(ax[2]))))
    rg = float(np.sqrt((c ** 2).sum(1).mean()))
    row = dict(pdb=r["pdb"], chain=r["chain"], lchain=l["lchain"], seq=l["seq"], code=l["code"], res=r["res"],
               n_heavy=len(el), min_fe=float(dFe[k]), donor_elem=el[k].upper(), donor_kind=dk, coordinating=bool(coord),
               site=site, site_class=cls, cx=cen[0], cy=cen[1], cz=cen[2], long_axis_tilt_deg=tilt, rg=rg,
               ncont=l["ncont"], occ=l["occ"], b=l["bmean"], long_ext=float(2 * np.abs(c @ ax).max()))
    if cf:
        row.update({f"c_{a}": b for a, b in cf.items()}); row["chem_class"] = chem_class(cf)
    else:
        row["chem_class"] = "unknown"
    obs.append(row); atoms[f"{r['pdb']}_{l['lchain']}_{l['seq']}_{l['code']}_{r['chain']}"] = np.column_stack([X, [hash(e) % 1 for e in el]])[:, :3].astype(np.float32)
df = pd.DataFrame(obs)
df.to_csv(OUT / "ligand_observations.csv", index=False)
np.savez_compressed(OUT / "ligand_atoms_heme_frame.npz", **atoms)
print(df.shape); print(df.site_class.value_counts()); print(df.chem_class.value_counts())
print(pd.crosstab(df.site_class, df.chem_class))
print(df.groupby("site_class").code.nunique())
print(df[df.coordinating].donor_kind.value_counts())
# check geometric aromN vs SMILES-based azn
print(pd.crosstab(df[df.coordinating].donor_kind, df[df.coordinating].c_has_azn))
