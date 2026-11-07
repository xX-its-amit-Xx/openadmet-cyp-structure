"""F4/F5 feature computation: seven scoring terms per pose, computable from the prediction alone.
Signs are fixed a priori (higher = better after orientation): elec = -E_coulomb, hbond = +count, hydrophobic = +count, desolv = -unsatisfied buried polar,
strain = -MMFF local strain, steric = -(n heavy contacts < 3.0 A), iron = -|d(Fe-N) - 2.2| (or -3 if no N within 3.5 A).
Test pool (400) and validation pool (1740, for the F5 'does it generalise' check). python -P scripts/postmortem/pm_terms.py <test|val>"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from pm_core import *
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdDetermineBonds
from rdkit.Geometry import Point3D
RDLogger.DisableLog("rdApp.*")

POS = {"ARG": {"NH1": .33, "NH2": .33, "NE": .33}, "LYS": {"NZ": 1.0}}
NEG = {"ASP": {"OD1": -.5, "OD2": -.5}, "GLU": {"OE1": -.5, "OE2": -.5}}

def lig_mol(cx, smi):
    m = Chem.RWMol()
    for e in cx.lig_elem: m.AddAtom(Chem.Atom(e.capitalize()))
    conf = Chem.Conformer(len(cx.lig_elem))
    for i, p in enumerate(cx.lig_xyz): conf.SetAtomPosition(i, Point3D(*map(float, p)))
    m.AddConformer(conf); mol = m.GetMol()
    try:
        rdDetermineBonds.DetermineConnectivity(mol)
        mol = AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(smi), mol)
        return mol
    except Exception:
        return None

def strain(mol):
    """MMFF local strain: E(pose, heavy atoms restrained, H relaxed) - E(locally relaxed minimum). kcal/mol, >= 0."""
    try:
        mh = Chem.AddHs(mol, addCoords=True)
        props = AllChem.MMFFGetMoleculeProperties(mh)
        if props is None: return np.nan
        heavy = [a.GetIdx() for a in mh.GetAtoms() if a.GetAtomicNum() > 1]
        ff = AllChem.MMFFGetMoleculeForceField(mh, props)
        for i in heavy: ff.MMFFAddPositionConstraint(i, 0.0, 1.0e3)
        for _ in range(5):
            if ff.Minimize(maxIts=1000) == 0: break
        ffp = AllChem.MMFFGetMoleculeForceField(mh, props); e_pose = ffp.CalcEnergy()
        for _ in range(5):
            if ffp.Minimize(maxIts=2000) == 0: break
        return float(max(0.0, e_pose - ffp.CalcEnergy()))
    except Exception:
        return np.nan

def features(cx, smi):
    L = cx.lig_xyz; el = [e.upper() for e in cx.lig_elem]
    keys = cx.prot_key; X = cx.prot_xyz
    env = np.vstack([X, cx.heme_xyz]) if len(cx.heme_xyz) else X
    env_el = [k[2][0] for k in keys] + [e.upper() for e in cx.heme_elem]
    env_isFe = np.array([False] * len(keys) + [e == "FE" for e in cx.heme_elem])
    D = np.linalg.norm(L[:, None] - env[None], axis=2)
    Dn = np.where(env_isFe[None], 99.0, D)                       # Fe excluded from steric terms
    f = {}
    f["steric"] = -float((Dn < 3.0).sum() if False else (Dn < 2.8).sum())   # heavy-atom pairs closer than 2.8 A (Fe excluded)
    f["min_dist"] = float(Dn.min())
    # polar partners
    lig_pol = np.array([e in ("N", "O") for e in el]); env_pol = np.array([e in ("N", "O") for e in env_el])
    hb = (D[np.ix_(lig_pol, env_pol)] < 3.5).sum() if lig_pol.any() and env_pol.any() else 0
    f["hbond"] = float(hb)
    lig_c = np.array([e == "C" for e in el]); env_c = np.array([e == "C" for e in env_el])
    f["hydrophobic"] = float((D[np.ix_(lig_c, env_c)] < 4.5).sum())
    # desolvation: ligand polar atoms with no polar partner within 3.5 A but buried (>= 10 env heavy atoms within 4.5 A)
    unsat = 0
    for i in np.where(lig_pol)[0]:
        partners = (D[i, env_pol] < 3.5).sum() if env_pol.any() else 0
        if partners == 0 and (D[i] < 4.5).sum() >= 10: unsat += 1
    f["desolv"] = -float(unsat)
    # electrostatics (distance-dependent dielectric 4r), Gasteiger ligand charges, simple residue charges
    mol = lig_mol(cx, smi); q = None
    if mol is not None:
        try:
            AllChem.ComputeGasteigerCharges(mol); q = np.array([float(a.GetProp("_GasteigerCharge")) for a in mol.GetAtoms()])
        except Exception: q = None
    if q is not None and np.isfinite(q).all():
        eq = np.zeros(len(env))
        for j, (c, r, a) in enumerate(keys):
            rn = cx.prot_res.get((c, r), "")
            eq[j] = POS.get(rn, {}).get(a, 0.0) + NEG.get(rn, {}).get(a, 0.0)
        for j, (e, a) in enumerate(zip(cx.heme_elem, cx.heme_atom)):
            if e == "O": eq[len(keys) + j] = -0.5
        m = (D < 12) & (eq[None] != 0)
        E = float(np.sum(332.0 * q[:, None] * eq[None] / (4.0 * np.maximum(D, 1.0) ** 2) * m))
        f["elec"] = -E
    else:
        f["elec"] = np.nan
    f["strain"] = -strain(mol) if mol is not None else np.nan
    # iron geometry
    if cx.fe is not None:
        dfe = np.linalg.norm(L - cx.fe, axis=1); nidx = [i for i, e in enumerate(el) if e == "N"]
        dn = dfe[nidx].min() if nidx else 99.0
        f["fe_n_dist"] = float(dn)
        f["iron"] = -float(abs(dn - 2.2)) if dn < 3.5 else -3.0
    else:
        f["iron"] = np.nan
    return f

SMI_TEST = pd.read_csv("D:/cyp_scratch/cyp_truth/cyp-challenge-TEST-BLINDED_structures.csv").set_index("Molecule_Name").SMILES.to_dict()
SMI_VAL = json.load(open(ROOT / "data/reference/ligand_smiles.json"))

def job(a):
    kind, lig, pose, path = a
    try:
        cx = P.load_structure(path, ligand_code="LIG" if kind == "test" else None)
        f = features(cx, (SMI_TEST if kind == "test" else SMI_VAL)[lig])
    except Exception as ex:
        f = {"error": f"{type(ex).__name__}: {ex}"[:100]}
    return dict(kind=kind, ligand=lig, pose=pose, **f)

if __name__ == "__main__":
    kind = sys.argv[1]; jobs = []
    if kind == "test":
        for oc in IDS:
            for p in sorted(Path(f"D:/cyp_scratch/pm/pool_pdb/{oc}").glob("boltz2__*.pdb")):
                jobs.append(("test", oc, p.stem.replace("boltz2__", ""), p))
    else:
        for d in sorted(Path("D:/cyp_scratch/val87b_unsteered").glob("*__unsteered__s1")):
            for c in sorted(d.glob("input_model_*.cif")):
                jobs.append(("val", d.name.split("__")[0], c.stem, c))
    with ProcessPoolExecutor(14) as ex:
        rows = list(ex.map(job, jobs, chunksize=4))
    out = pd.DataFrame(rows); out.to_csv(f"D:/cyp_scratch/pm/terms_{kind}.csv", index=False)
    print(kind, len(out), out.get("error", pd.Series(dtype=object)).notna().sum(), out.isna().sum().to_dict())
