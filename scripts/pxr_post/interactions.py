"""Interaction recovery for selected poses (submitted final + per-ligand oracle).  For each crystal ligand (best GT chain by LDDT-PLI):
 - ligand-only conformer RMSD (Kabsch on ligand atoms) vs placement RMSD (pocket frame)
 - crystal H-bonds (ligand N/O to protein N/O <= 3.5 A) and whether the model reproduces each partner residue (<=3.5 A to a model ligand N/O)
 - crystal hydrophobic contacts (ligand C to protein C <= 4.0 A) recovered fraction (residue-level)
 - per-residue contact map recovered
Outputs per-pose summary and a per-residue table (which PXR residues' contacts are lost most)."""
import sys, warnings; warnings.filterwarnings("ignore")
from pathlib import Path
import numpy as np, pandas as pd, gemmi
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts" / "pxr_post"))
from cypstruct import pose as P
from rdkit import RDLogger; RDLogger.DisableLog("rdApp.*")
from Bio import Align
D = Path("D:/cyp_scratch/pxr_post"); man = pd.read_csv(D / "manifest.csv").drop_duplicates("sid").set_index("sid")
sel = pd.read_csv(ROOT / "data/processed/pxr_post/final_vs_oracle.csv")
pool = pd.read_csv(ROOT / "data/processed/pxr_post/pool_scores.csv")
orc = pool.loc[pool.groupby("sid").lddt_pli.idxmax()][["sid", "model"]]
al = Align.PairwiseAligner(); al.mode = "global"; al.match_score = 2; al.mismatch_score = -1; al.open_gap_score = -3; al.extend_gap_score = -0.5
def aa(r): t = gemmi.find_tabulated_residue(r.name); return bool(t and t.is_amino_acid())
def kabsch(A, B):
    ca, cb = A.mean(0), B.mean(0); H = (A - ca).T @ (B - cb); U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T)); R = Vt.T @ np.diag([1, 1, d]) @ U.T; return R, cb - R @ ca
def renumber(mp_, gt_st, cid, tmp):
    ms = gemmi.read_structure(str(mp_)); ms.setup_entities()
    mrs = [r for r in ms[0]["A"] if aa(r)]; grs = [r for r in gt_st[0][cid] if aa(r)]
    ms_ = "".join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in mrs); gs_ = "".join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in grs)
    aln = al.align(ms_, gs_)[0]; mp = {}
    for (a0, a1), (b0, b1) in zip(*aln.aligned):
        for k in range(a1 - a0): mp[a0 + k] = grs[b0 + k].seqid.num
    for i, r in enumerate(mrs): r.seqid.num = mp.get(i, 100000 + i)
    for ch in ms[0]:
        for r in ch:
            if not aa(r) and r.name.upper() not in ("HOH", "WAT"): r.name = "LIG"
    ms.write_pdb(str(tmp))
def resmap(c):  # residue -> (names, xyz) heavy atoms
    d = {}
    for (ch, r, a), x in zip(c.prot_key, c.prot_xyz): d.setdefault(r, []).append((a, x))
    return d
tmp = D / "_tmp_int.pdb"; polar_rows = []; summ = []; reslog = []
jobs = [(r.sid, "SUB_prot_rescue8", "final") for r in sel.itertuples()] + [(r.sid, r.model, "oracle") for r in orc.itertuples()]
for sid, model, kind in jobs:
    pf = D / "pool" / f"{model}__{sid.upper()}.pdb"
    try:
        gp = D / "gt" / f"{sid}.pdb"; st = gemmi.read_structure(str(gp)); st.setup_entities(); smi = man.loc[sid, "smiles"]; best = None
        for c in ("A", "B"):
            ref = P.load_structure(gp, ligand_code="LIG", assembly_chain=c)
            if len(ref.lig_xyz) == 0: continue
            renumber(pf, st, c, tmp); mod = P.load_structure(tmp, ligand_code="LIG"); perm = P.best_ligand_mapping(smi, mod, ref)
            l = float(P.lddt_pli(mod, ref, lig_perm=perm))
            if best is None or l > best[0]: best = (l, ref, mod, perm)
        l, ref, mod, perm = best; lr = ref.lig_xyz[perm]; lm = mod.lig_xyz[: len(perm)]; er = np.array(ref.lig_elem)[perm]
        # conformer RMSD (ligand only)
        R, t = kabsch(lm, lr); conf = float(np.sqrt(((lm @ R.T + t - lr) ** 2).sum(1).mean()))
        rr, mm = resmap(ref), resmap(mod); cen = lr.mean(0)
        def contacts(lig, el, res, cutoff_pol=3.5, cutoff_hyd=4.0):
            hb, hy = set(), set()
            for rn, atoms in res.items():
                for a, x in atoms:
                    dd = np.linalg.norm(lig - x, axis=1)
                    if a[0] in "NO":
                        if ((el == "N") | (el == "O"))[dd <= cutoff_pol].any(): hb.add(rn)
                    elif a[0] == "C" and (el == "C")[dd <= cutoff_hyd].any(): hy.add(rn)
            return hb, hy
        hbr, hyr = contacts(lr, er, rr); hbm, hym = contacts(lm @ R.T * 0 + lm, er, mm)  # model contacts in the model's own frame (superposition-free)
        rows = dict(sid=sid, kind=kind, model=model, lddt_pli=l, conformer_rmsd=conf, n_hb_ref=len(hbr), n_hb_rec=len(hbr & hbm), n_hy_ref=len(hyr), n_hy_rec=len(hyr & hym), n_hy_extra=len(hym - hyr))
        summ.append(rows)
        for rn in hbr: reslog.append(dict(sid=sid, kind=kind, res=rn, type="hb", rec=rn in hbm, rname=ref.prot_res.get(("A", rn)) or ref.prot_res.get(("B", rn))))
        for rn in hyr: reslog.append(dict(sid=sid, kind=kind, res=rn, type="hy", rec=rn in hym, rname=ref.prot_res.get(("A", rn)) or ref.prot_res.get(("B", rn))))
    except Exception as ex:
        summ.append(dict(sid=sid, kind=kind, model=model, error=f"{type(ex).__name__}: {ex}"[:150]))
    if len(summ) % 100 == 0: print(len(summ), flush=True)
pd.DataFrame(summ).to_csv(ROOT / "data/processed/pxr_post/interactions_summary.csv", index=False); pd.DataFrame(reslog).to_csv(ROOT / "data/processed/pxr_post/interactions_by_residue.csv", index=False); print("done")
