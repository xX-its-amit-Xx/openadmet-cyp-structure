"""F6/F8/F9/F10 + FINDING-027 admission for the 20 test ligands.  python -P scripts/postmortem/pm_geom.py
Writes D:/cyp_scratch/pm/geom_per_ligand.csv, data/processed/postmortem/residue_error_map.csv
Primary truth copy per ligand = the (chain, LIG) copy that scores best for the SHIPPED pose under the repo reading."""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent)); sys.path.insert(0, str(Path(__file__).parents[1] / "submit"))
from pm_core import *
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog("rdApp.*")
from build_submission import to_submission_pdb

NEW = pd.read_csv("D:/cyp_scratch/cyp_truth/cyp-challenge-TEST-BLINDED_structures.csv").set_index("Molecule_Name").SMILES.to_dict()
OLD = pd.read_csv(ROOT / "data/processed/test_ligands.csv").set_index("id").smiles.to_dict()
PS = pd.read_csv("D:/cyp_scratch/pm/pool_scores.csv")
rep = json.load(open(ROOT / "data/processed/submission_report_droppb.json"))["selection"]["pb_filter"]["per_ligand"]
SHIP = {k: v["chosen_sample"] for k, v in rep.items()}
REGIONS = {"FG_loop_205_220": (205, 220), "BC_99_120": (99, 120), "I_helix_296_316": (296, 316)}
BB = {"N", "CA", "C", "O", "OXT"}
SWAP = {"ASP": [("OD1", "OD2")], "GLU": [("OE1", "OE2")], "PHE": [("CD1", "CD2"), ("CE1", "CE2")], "TYR": [("CD1", "CD2"), ("CE1", "CE2")],
        "LEU": [("CD1", "CD2")], "VAL": [("CG1", "CG2")], "ARG": [("NH1", "NH2")]}

def res_atoms(st, chain):
    out = {}
    for r in st[0][chain]:
        info = gemmi.find_tabulated_residue(r.name)
        if info and info.is_amino_acid() and r.het_flag != "H":
            out[r.seqid.num] = (r.name, {a.name.strip(): (np.array([a.pos.x, a.pos.y, a.pos.z]), a.b_iso) for a in r if a.element.name != "H"})
    return out

def sc_rmsd(rn, ta, ma):
    names = [n for n in ta if n not in BB and n in ma and n != "CB"]
    if not names: return np.nan
    def rm(swap):
        d = []
        for n in names:
            m = swap.get(n, n)
            if m not in ma: return np.inf
            d.append(np.sum((ta[n][0] - ma[m][0]) ** 2))
        return np.sqrt(np.mean(d))
    best = rm({})
    for a, b in SWAP.get(rn, []):
        if a in names or b in names:
            best = min(best, rm({a: b, b: a}))
    return best

def chir_smiles(mol_heavy):
    m = Chem.Mol(mol_heavy); Chem.AssignStereochemistryFrom3D(m); return Chem.MolToSmiles(Chem.RemoveHs(m))

def lig_mol_from_pdb(path, chain, resnum, smi_template):
    """ligand residue -> RDKit mol with bond orders from the SMILES template; returns (mol or None, nH_in_file)"""
    st = gemmi.read_structure(str(path)); st.remove_alternative_conformations()
    res = [r for r in st[0][chain] if r.name == "LIG" and r.seqid.num == resnum][0]
    nH = sum(a.element.name == "H" for a in res)
    s2 = gemmi.Structure(); s2.spacegroup_hm = "P 1"; m2 = gemmi.Model("1"); c2 = gemmi.Chain("A"); r2 = gemmi.Residue(); r2.name = "LIG"; r2.seqid.num = 1
    for a in res:
        if a.element.name != "H": r2.add_atom(a)
    c2.add_residue(r2); m2.add_chain(c2); s2.add_model(m2)
    tmp = Path("D:/cyp_scratch/pm/tmp/_lig.pdb"); s2.write_pdb(str(tmp))
    pm = Chem.MolFromPDBFile(str(tmp), removeHs=True, sanitize=False)
    try:
        return AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(smi_template), pm), nH
    except Exception:
        return None, nH

def main():
    rows, resrows = [], []
    for oc in IDS:
        copies = load_truth(oc)
        sub_pdb = SUB / f"{oc}.pdb"; mdl = P.load_structure(sub_pdb, ligand_code="LIG")
        sp = PS[(PS.id == oc) & (PS.engine == "boltz2") & (PS.pose == SHIP[oc])].set_index("copy")
        pc_name = sp.repo.idxmax(); pc = [c for c in copies if c.name == pc_name][0]
        rec = dict(id=oc, n_copies=len(copies), chains=",".join(sorted({c.chain for c in copies})), primary_copy=pc.name)
        # --- F6 truth ambiguity ---
        rec["copy_names"] = ";".join(c.name for c in copies)
        rec["copy_fe_dist"] = ";".join(f"{c.dmin_fe:.1f}" for c in copies)
        rec["lig_B_mean"] = float(np.mean([c.lig_b for c in copies])); rec["lig_occ_min"] = float(min(c.lig_occ for c in copies))
        rec["lig_altloc"] = int(any(c.lig_altloc for c in copies))
        rec["shipped_repo_by_copy"] = ";".join(f"{k}:{v:.3f}" for k, v in sp.repo.items())
        rec["shipped_mdl_by_copy"] = ";".join(f"{k}:{v:.3f}" for k, v in sp.mdl.items())
        rec["copy_spread_repo"] = float(sp.repo.max() - sp.repo.min())
        # inter-copy ligand RMSD among LIG copies in different chains (same-site copies) after CA superposition
        tst = gemmi.read_structure(str(TRUTH / f"{oc}.pdb")); tst.remove_alternative_conformations(); tst.remove_hydrogens()
        byc = {c.name: c for c in copies}; rmsds = []
        hemesite = [c for c in copies if c.dmin_fe < 8]
        if len(hemesite) > 1:
            ref = hemesite[0]
            for c in hemesite[1:]:
                if c.chain == ref.chain: continue
                try:
                    al, _r, _n = align_by_residue(c.cx, ref.cx) if False else P.align_by_residue(c.cx, ref.cx)
                    perm = P.best_ligand_mapping("", al, ref.cx)
                    rmsds.append(float(np.sqrt(((al.lig_xyz - ref.cx.lig_xyz[perm]) ** 2).sum(1).mean())))
                except Exception:
                    pass
        rec["intercopy_lig_rmsd_max"] = max(rmsds) if rmsds else np.nan
        rec["second_site_lig"] = int(sum(1 for c in copies if c.chain == "A" and c.dmin_fe >= 8))
        # --- F8 truth binding class (post hoc thresholds: Type II = N within 2.6 A of Fe; Type I = nearest atom <= 7 A; else peripheral) ---
        cx = pc.cx; d = np.linalg.norm(cx.lig_xyz - cx.fe, axis=1); j = int(np.argmin(d))
        rec["truth_min_fe_dist"] = float(d[j]); rec["truth_nearest_el"] = cx.lig_elem[j]
        rec["truth_class"] = "type_II" if (d[j] <= 2.6 and cx.lig_elem[j].upper() in ("N",)) else ("type_I" if d[j] <= 7.0 else "peripheral")
        sd = np.linalg.norm(mdl.lig_xyz - mdl.fe, axis=1); jj = int(np.argmin(sd))
        rec["submitted_min_fe_dist"] = float(sd[jj]); rec["submitted_nearest_el"] = mdl.lig_elem[jj]
        rec["submitted_class"] = "type_II" if (sd[jj] <= 2.6 and mdl.lig_elem[jj].upper() == "N") else ("type_I" if sd[jj] <= 7.0 else "peripheral")
        # --- F9 residue error map: submitted protein vs primary truth chain, robust CA fit ---
        tr = res_atoms(tst, pc.chain)
        mst = gemmi.read_structure(str(sub_pdb)); mr = res_atoms(mst, "A")
        shared = sorted(set(tr) & set(mr))
        Pm = np.array([mr[r][1]["CA"][0] for r in shared]); Q = np.array([tr[r][1]["CA"][0] for r in shared])
        keep = np.ones(len(shared), bool)
        for _ in range(6):
            R, t, _ = P.kabsch(Pm[keep], Q[keep]); dd = np.linalg.norm(Pm @ R.T + t - Q, axis=1)
            nk = dd < max(2.0, np.percentile(dd, 70));
            if nk.sum() < 50 or (nk == keep).all(): break
            keep = nk
        R, t, fit = P.kabsch(Pm[keep], Q[keep]); dd = np.linalg.norm(Pm @ R.T + t - Q, axis=1)
        rec["ca_core_fit_rmsd"] = float(fit); rec["ca_core_n"] = int(keep.sum()); rec["ca_all_rmsd"] = float(np.sqrt((dd ** 2).mean()))
        heme_xyz = pc.cx.heme_xyz; lig_xyz = pc.cx.lig_xyz
        for k, r in enumerate(shared):
            rn, ta = tr[r]; ma = {n: (v[0] @ R.T + t, v[1]) for n, v in mr[r][1].items()}
            allxyz = np.array([v[0] for v in ta.values()])
            dl = np.linalg.norm(allxyz[:, None] - lig_xyz[None], axis=2).min(); dh = np.linalg.norm(allxyz[:, None] - heme_xyz[None], axis=2).min()
            bm = float(np.mean([v[1] for v in ta.values()]))
            reg = [n for n, (a, b) in REGIONS.items() if a <= r <= b]
            resrows.append(dict(id=oc, resnum=r, resname=rn, ca_disp=float(dd[k]), sc_rmsd=sc_rmsd(rn, ta, ma), d_to_truth_lig=float(dl), d_to_heme=float(dh),
                                in_lig_pocket=int(dl <= 6.0), in_heme_pocket=int(dh <= 4.0), regions=";".join(reg), truth_B=bm))
        # --- FINDING 027 admission: truth ligand (truth heme frame) vs each pose's protein+heme (pose heme frame), Fe excluded, 2.2 A ---
        Mt = to_heme_frame_transform(pc.cx)
        tl = (pc.cx.lig_xyz @ Mt[0].T + Mt[1]) if Mt else None
        adm, mind = [], []
        for pose in sorted(PS[(PS.id == oc) & (PS.engine == "boltz2")].pose.unique()):
            pm_ = P.load_structure(Path("D:/cyp_scratch/pm/pool_pdb") / oc / f"boltz2__{pose}.pdb", ligand_code="LIG")
            Mm = to_heme_frame_transform(pm_)
            env = np.vstack([pm_.prot_xyz, pm_.heme_xyz[[e != "FE" for e in pm_.heme_elem]]]) @ Mm[0].T + Mm[1]
            dmin = float(np.linalg.norm(tl[:, None] - env[None], axis=2).min()); mind.append((pose, dmin))
        rec["f027_frac_poses_admitting"] = float(np.mean([m >= 2.2 for _, m in mind])); rec["f027_min_dist_shipped"] = dict(mind)[SHIP[oc]]
        rec["f027_min_dist_median"] = float(np.median([m for _, m in mind]))
        # --- F10 ligand input audit ---
        new, old = NEW[oc], OLD[oc]
        mn, mo = Chem.MolFromSmiles(new), Chem.MolFromSmiles(old)
        rec["smiles_changed_post_submission"] = int(new != old)
        rec["change_is_stereo_only"] = int(Chem.MolToSmiles(mn, isomericSmiles=False) == Chem.MolToSmiles(mo, isomericSmiles=False)) if new != old else np.nan
        rec["n_unspecified_stereocentres_old"] = len([c for c in Chem.FindMolChiralCenters(mo, includeUnassigned=True, useLegacyImplementation=False) if c[1] == "?"])
        rec["n_stereocentres_new"] = len(Chem.FindMolChiralCenters(mn, includeUnassigned=True, useLegacyImplementation=False))
        tmol, nH = lig_mol_from_pdb(TRUTH / f"{oc}.pdb", pc.chain, pc.lig_resnum, new)
        rec["truth_lig_H_in_file"] = nH; rec["expected_H_new_smiles"] = sum(a.GetTotalNumHs() for a in mn.GetAtoms())
        rec["formal_charge_smiles"] = Chem.GetFormalCharge(mn)
        can_new = Chem.MolToSmiles(mn)
        rec["truth_stereo_matches_new_smiles"] = int(chir_smiles(tmol) == can_new) if tmol is not None else np.nan
        smol, _ = lig_mol_from_pdb(sub_pdb, "L", 1, new)
        rec["submitted_stereo_matches_new_smiles"] = int(chir_smiles(smol) == can_new) if smol is not None else np.nan
        # fraction of the pool with the truth stereo
        okc = []
        for pose in sorted(PS[(PS.id == oc) & (PS.engine == "boltz2")].pose.unique()):
            pm2, _ = lig_mol_from_pdb(Path("D:/cyp_scratch/pm/pool_pdb") / oc / f"boltz2__{pose}.pdb", "L", 1, new)
            okc.append(int(chir_smiles(pm2) == can_new) if pm2 is not None else -1)
        rec["pool_frac_truth_stereo"] = float(np.mean([x == 1 for x in okc if x >= 0])) if any(x >= 0 for x in okc) else np.nan
        rows.append(rec); print(oc, rec["truth_class"], rec["primary_copy"], round(rec["f027_frac_poses_admitting"], 2), flush=True)
    pd.DataFrame(rows).to_csv("D:/cyp_scratch/pm/geom_per_ligand.csv", index=False)
    pd.DataFrame(resrows).round(3).to_csv(ROOT / "data/processed/postmortem/residue_error_map.csv", index=False)

if __name__ == "__main__":
    main()
