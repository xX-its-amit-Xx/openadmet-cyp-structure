"""Pose-vs-crystal geometry diagnostics (superposition-based, complementing LDDT-PLI).
For each pose and each GT chain holding a LIG: pocket-CA superposition, symmetry-aware ligand RMSD, centroid displacement, orientation angle (principal axis),
fraction of crystal ligand atoms within 2 A of a model atom, pocket side-chain RMSD (model vs crystal), pocket backbone RMSD, GT pocket residue list.
Also: GT chain A vs chain B ligand agreement (intrinsic crystallographic heterogeneity).   python diag.py <root> <manifest> <out.csv>"""
import sys, warnings; warnings.filterwarnings("ignore")
from pathlib import Path
import numpy as np, pandas as pd, gemmi
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src"))
from cypstruct import pose as P
from rdkit import RDLogger; RDLogger.DisableLog("rdApp.*")
from Bio import Align
D = Path(sys.argv[1]); man = pd.read_csv(D / sys.argv[2]); out = Path(sys.argv[3])
al = Align.PairwiseAligner(); al.mode = "global"; al.match_score = 2; al.mismatch_score = -1; al.open_gap_score = -3; al.extend_gap_score = -0.5
def aa(r): t = gemmi.find_tabulated_residue(r.name); return bool(t and t.is_amino_acid())
def kabsch(A, B):
    ca, cb = A.mean(0), B.mean(0); H = (A - ca).T @ (B - cb); U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T)); R = Vt.T @ np.diag([1, 1, d]) @ U.T; return R, cb - R @ ca
def renumber(model_path, gt_st, cid, tmp):
    ms = gemmi.read_structure(str(model_path)); ms.setup_entities()
    mrs = [r for r in ms[0]["A"] if aa(r)]; grs = [r for r in gt_st[0][cid] if aa(r)]
    mseq = "".join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in mrs); gseq = "".join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in grs)
    aln = al.align(mseq, gseq)[0]; mp = {}
    for (a0, a1), (b0, b1) in zip(*aln.aligned):
        for k in range(a1 - a0): mp[a0 + k] = grs[b0 + k].seqid.num
    for i, r in enumerate(mrs): r.seqid.num = mp.get(i, 100000 + i)
    for ch in ms[0]:
        for r in ch:
            if not aa(r) and r.name.upper() not in ("HOH", "WAT"): r.name = "LIG"
    ms.write_pdb(str(tmp))
def atoms(c, pref):
    d = {}
    for (ch, r, a), x in zip(c.prot_key, c.prot_xyz): d[(r, a)] = x
    return d
rows = []; gtc = {}; tmp = D / "_tmp_diag.pdb"
for _, m in man.iterrows():
    sid, model = m.sid, m.model; pf = D / "pool" / (model + "__" + sid.upper() + ".pdb")
    rec = dict(sid=sid, model=model)
    try:
        gp = D / "gt" / f"{sid}.pdb"
        if sid not in gtc:
            st = gemmi.read_structure(str(gp)); st.setup_entities()
            gtc[sid] = (st, {c: P.load_structure(gp, ligand_code="LIG", assembly_chain=c) for c in ("A", "B")})
        st, refs = gtc[sid]; best = None
        for c in ("A", "B"):
            ref = refs[c]
            if len(ref.lig_xyz) == 0: continue
            renumber(pf, st, c, tmp); mod = P.load_structure(tmp, ligand_code="LIG")
            perm = P.best_ligand_mapping(m.smiles, mod, ref)
            ra, ma = atoms(ref, "r"), atoms(mod, "m")
            cen = ref.lig_xyz.mean(0)
            pocket = sorted({r for (ch, r, a), x in zip(ref.prot_key, ref.prot_xyz) if a == "CA" and np.linalg.norm(x - cen) < 14})
            ca = [(ra[(r, "CA")], ma[(r, "CA")]) for r in pocket if (r, "CA") in ra and (r, "CA") in ma]
            if len(ca) < 8: raise ValueError("few pocket CA")
            Rm, t = kabsch(np.array([b for a, b in ca]), np.array([a for a, b in ca]))  # model -> ref frame
            lm = mod.lig_xyz[: len(perm)] @ Rm.T + t; lr = ref.lig_xyz[perm]
            rmsd = float(np.sqrt(((lm - lr) ** 2).sum(1).mean())); cd = float(np.linalg.norm(lm.mean(0) - lr.mean(0)))
            dm = np.linalg.norm(lr[:, None] - lm[None], axis=2); cover = float((dm.min(1) < 2.0).mean())
            def axis(x): u, s, vt = np.linalg.svd(x - x.mean(0)); return vt[0]
            ang = float(np.degrees(np.arccos(abs(np.dot(axis(lm), axis(lr))))))
            # contacting residues in the crystal
            contact = sorted({r for (ch, r, a), x in zip(ref.prot_key, ref.prot_xyz) if np.min(np.linalg.norm(lr - x, axis=1)) < 4.0})
            sc = []; bb = []
            for r in contact:
                for (rr, a), x in ra.items():
                    if rr != r or (rr, a) not in ma: continue
                    xm = Rm @ ma[(rr, a)] + t
                    (bb if a in ("N", "CA", "C", "O") else sc).append(np.linalg.norm(xm - x))
            l = float(P.lddt_pli(mod, ref, lig_perm=perm))
            # severe model-protein clash: model ligand atoms inside crystal protein
            prot = ref.prot_xyz; clash = int((np.linalg.norm(lm[:, None] - prot[None], axis=2).min(1) < 2.2).sum())
            r_ = dict(chain=c, lddt_pli=l, rmsd_pocket=rmsd, cent_disp=cd, axis_angle=ang, cover2A=cover, n_contact_res=len(contact),
                      sc_rmsd=float(np.sqrt(np.mean(np.square(sc)))) if sc else np.nan, bb_rmsd=float(np.sqrt(np.mean(np.square(bb)))) if bb else np.nan, clash_atoms=clash, n_lig_heavy=len(lr))
            if best is None or (l == l and (best["lddt_pli"] != best["lddt_pli"] or l > best["lddt_pli"])): best = r_
        rec.update(best)
    except Exception as ex:
        rec["error"] = f"{type(ex).__name__}: {ex}"[:160]
    rows.append(rec)
    if len(rows) % 200 == 0: pd.DataFrame(rows).to_csv(out, index=False); print(len(rows), flush=True)
pd.DataFrame(rows).to_csv(out, index=False); print("done", len(rows))
