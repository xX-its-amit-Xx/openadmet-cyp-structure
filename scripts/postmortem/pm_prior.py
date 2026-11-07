"""F11: priors we could have used. For each test ligand find (A) the most similar ligand among CYP3A4 crystal structures, (B) among all P450 crystals,
(C) the three most similar CYP3A4 ligands, (D) the CYP3A4 crystal ligand whose heme-frame centroid is nearest the TRUTH ligand (site proxy; leaky).
Only entries released before 2026-09-08 are used. Transfer test: map the neighbour's ligand coordinates (heme frame) onto the query by MCS, embed the query with
those coordinates fixed (best of 5 seeds by MMFF energy, truth NOT used), drop the pose into the SHIPPED model's frame and score with both readings.
python -P scripts/postmortem/pm_prior.py   ->  data/processed/postmortem/f11_priors.csv"""
import sys, json, dataclasses
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from pm_core import *
import pm_terms as T
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, rdFMCS
from rdkit.Geometry import Point3D
from cypstruct.xengine import in_heme_frame

CUT = "2026-09-08"
RC = ROOT / "data/reference/rcsb"
CCD = json.load(open("D:/cyp_scratch/pm/ccd_smiles.json"))
ATOMS = pd.read_parquet(ROOT / "data/processed/p450_universe/p450_atoms.parquet")[["pdb", "chain", "lig"]].drop_duplicates()
CENSUS = set(pd.read_csv(ROOT / "data/processed/cyp3a4_site_census.csv").pdb)
NEW = pd.read_csv("D:/cyp_scratch/cyp_truth/cyp-challenge-TEST-BLINDED_structures.csv").set_index("Molecule_Name").SMILES.to_dict()
GEOM = pd.read_csv("D:/cyp_scratch/pm/geom_per_ligand.csv").set_index("id")
SEL = pd.read_csv("D:/cyp_scratch/pm/select_per_ligand.csv").set_index("id")
cache = {}

def release_date(pdb):
    try:
        b = gemmi.cif.read_file(str(RC / f"{pdb}.cif")).sole_block()
        v = list(b.find_values("_pdbx_audit_revision_history.revision_date"))
        return str(v[0]).strip("'\"") if v else ""
    except Exception:
        return ""

def nbr(pdb, chain, lig):
    k = (pdb, chain, lig)
    if k in cache: return cache[k]
    out = None
    try:
        cx = P.load_structure(RC / f"{pdb}.cif", ligand_code=lig, assembly_chain=chain)
        if len(cx.lig_xyz) >= 8 and cx.fe is not None:
            mol = T.lig_mol(cx, CCD[lig]); h = in_heme_frame(cx)
            if mol is not None and h is not None: out = (mol, h, CCD[lig])
    except Exception:
        out = None
    cache[k] = out; return out

def transfer(qmol, nmol, nh):
    mcs = rdFMCS.FindMCS([qmol, nmol], timeout=10, ringMatchesRingOnly=True, atomCompare=rdFMCS.AtomCompare.CompareElements,
                         bondCompare=rdFMCS.BondCompare.CompareAny)
    if mcs.numAtoms < 6: return None, mcs.numAtoms
    patt = Chem.MolFromSmarts(mcs.smartsString); qm = qmol.GetSubstructMatch(patt); nm = nmol.GetSubstructMatch(patt)
    if not qm or not nm: return None, mcs.numAtoms
    qh = Chem.AddHs(qmol); cm = {int(q): Point3D(*map(float, nh[n])) for q, n in zip(qm, nm)}
    best = None
    for seed in range(5):
        h = Chem.Mol(qh)
        if AllChem.EmbedMolecule(h, coordMap=cm, randomSeed=seed, useRandomCoords=True, maxAttempts=50) != 0: continue
        try:
            props = AllChem.MMFFGetMoleculeProperties(h); ff = AllChem.MMFFGetMoleculeForceField(h, props)
            for q in qm: ff.MMFFAddPositionConstraint(int(q), 0.0, 50.0)
            ff.Minimize(maxIts=2000)
            e = AllChem.MMFFGetMoleculeForceField(h, props).CalcEnergy()
        except Exception:
            e = 0.0
        if best is None or e < best[0]: best = (e, h)
    if best is None: return None, mcs.numAtoms
    h = best[1]; xyz = h.GetConformer().GetPositions()[:qmol.GetNumAtoms()]
    return xyz, mcs.numAtoms

rows = []
cands = ATOMS.copy(); cands["is3a4"] = cands.pdb.isin(CENSUS); cands["release"] = cands.pdb.map(release_date)
cands = cands[(cands.release != "") & (cands.release < CUT) & cands.lig.isin(CCD)].reset_index(drop=True)
fps = {}
for r in cands.itertuples():
    m = Chem.MolFromSmiles(CCD[r.lig])
    if m is not None and m.GetNumHeavyAtoms() >= 8: fps[r.Index] = AllChem.GetMorganFingerprintAsBitVect(m, 2, 2048)
print("candidates", len(cands), "with fingerprints", len(fps), "released before", CUT, "; 3A4:", int(cands.is3a4.sum()))

for oc in IDS:
    q = Chem.MolFromSmiles(NEW[oc]); qfp = AllChem.GetMorganFingerprintAsBitVect(q, 2, 2048)
    sims = pd.Series({i: DataStructs.TanimotoSimilarity(qfp, fp) for i, fp in fps.items()})
    c3 = cands.loc[sims.index][cands.loc[sims.index].is3a4]
    s3 = sims[c3.index].sort_values(ascending=False); sa = sims.sort_values(ascending=False)
    # site neighbour: nearest heme-frame centroid to the truth ligand among CYP3A4 candidates (leaky)
    pc = [c for c in load_truth(oc) if c.name == GEOM.loc[oc, "primary_copy"]][0]; Mt = to_heme_frame_transform(pc.cx)
    tcen = (pc.cx.lig_xyz @ Mt[0].T + Mt[1]).mean(0); site = {}
    for i in s3.index[:]:
        r = cands.loc[i]
        if (r.pdb, r.chain, r.lig) in site: continue
        n = nbr(r.pdb, r.chain, r.lig)
        if n is not None: site[i] = float(np.linalg.norm(n[1].mean(0) - tcen))
    site_best = min(site, key=site.get) if site else None
    picks = [("A_top1_ligand_CYP3A4", s3.index[0])] + [(f"C_top{k+1}_ligand_CYP3A4", s3.index[k]) for k in range(1, 3)]
    picks.append(("B_top1_ligand_allP450", sa.index[0]))
    if site_best is not None: picks.append(("D_site_nearest_CYP3A4", site_best))
    mdl = P.load_structure(SUB / f"{oc}.pdb", ligand_code="LIG"); Mm = to_heme_frame_transform(mdl)
    copies = load_truth(oc)
    seen = {}
    for kind, i in picks:
        r = cands.loc[i]; n = nbr(r.pdb, r.chain, r.lig)
        rec = dict(id=oc, kind=kind, nbr_pdb=r.pdb, nbr_chain=r.chain, nbr_lig=r.lig, nbr_release=r.release, nbr_is3a4=bool(r.is3a4),
                   tanimoto=float(sims[i]), nbr_smiles=CCD[r.lig], shipped_repo=SEL.loc[oc, "shipped_repo"], shipped_mdl=SEL.loc[oc, "shipped_mdl"],
                   oracle_repo=SEL.loc[oc, "oracle_pb_repo"], oracle_mdl=SEL.loc[oc, "oracle_pb_mdl"], site_centroid_dist_to_truth=(site.get(i, np.nan)))
        key = (r.pdb, r.chain, r.lig)
        if key in seen: rec.update(seen[key]); rows.append(rec); continue
        res = dict(transfer_status="neighbour_unparsable", mcs_atoms=np.nan, mcs_cover=np.nan, transfer_repo=np.nan, transfer_mdl=np.nan)
        if n is not None:
            xyz, nmcs = transfer(q, n[0], n[1])
            res.update(mcs_atoms=nmcs, mcs_cover=nmcs / q.GetNumHeavyAtoms())
            if xyz is None: res["transfer_status"] = "mcs_too_small_or_embed_failed"
            else:
                xm = xyz @ Mm[0] + (mdl.fe)            # heme frame -> model frame: x = M^T x' + Fe
                cxn = dataclasses.replace(mdl, lig_xyz=xm, lig_elem=[a.GetSymbol() for a in q.GetAtoms()])
                sc = score_pose_all(cxn, copies)
                res.update(transfer_status="ok", transfer_repo=max(v["repo"] for v in sc.values()), transfer_mdl=max(v["mdl"] for v in sc.values()))
        seen[key] = res; rec.update(res); rows.append(rec)
    print(oc, [(x["kind"][:6], round(x["tanimoto"], 2), x["transfer_status"][:3], None if x["transfer_status"] != "ok" else round(x["transfer_repo"], 2)) for x in rows if x["id"] == oc], flush=True)
out = pd.DataFrame(rows); out["beats_shipped_repo"] = out.transfer_repo > out.shipped_repo; out["beats_shipped_mdl"] = out.transfer_mdl > out.shipped_mdl
out.round(4).to_csv(ROOT / "data/processed/postmortem/f11_priors.csv", index=False)
