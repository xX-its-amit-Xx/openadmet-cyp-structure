"""Score every pose of the released PXR multi-model pool against the released crystal ground truth.
GT chains A and B (crystal dimer) both numbered 142..698; model chain A numbered 1..293 -> renumbered to GT numbering by sequence alignment.
Per pose: LDDT-PLI / BiSyRMSD against each GT chain's LIG copy, best taken (OST picks the best ligand pair).  Resumable.
    python scripts/pxr_post/score_pool.py <root with gt/ pool/ manifest.csv> <out.csv>"""
import sys, os, warnings; warnings.filterwarnings("ignore")
from pathlib import Path
import numpy as np, pandas as pd, gemmi
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src"))
from cypstruct import pose as P
from rdkit import RDLogger; RDLogger.DisableLog("rdApp.*")
from Bio import Align
D = Path(sys.argv[1]); out = Path(sys.argv[2])
man = pd.read_csv(D / (sys.argv[3] if len(sys.argv) > 3 else "manifest.csv"))
al = Align.PairwiseAligner(); al.mode = "global"; al.match_score = 2; al.mismatch_score = -1; al.open_gap_score = -3; al.extend_gap_score = -0.5
def chain_seq(st, cid):
    ch = st[0][cid]; rs = [r for r in ch if gemmi.find_tabulated_residue(r.name) and gemmi.find_tabulated_residue(r.name).is_amino_acid()]
    return rs, "".join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in rs)
def renumber(model_path, gt_st, cid, tmp):
    ms = gemmi.read_structure(str(model_path)); ms.setup_entities()
    mrs, mseq = chain_seq(ms, "A"); grs, gseq = chain_seq(gt_st, cid)
    aln = al.align(mseq, gseq)[0]; mapping = {}
    for (a0, a1), (b0, b1) in zip(*aln.aligned):
        for k in range(a1 - a0): mapping[a0 + k] = grs[b0 + k].seqid.num
    for i, r in enumerate(mrs):
        if i in mapping: r.seqid.num = mapping[i]
        else: r.seqid.num = 100000 + i
    for ch in ms[0]:
        for r in ch:
            if not (gemmi.find_tabulated_residue(r.name) and gemmi.find_tabulated_residue(r.name).is_amino_acid()) and r.name.upper() not in ("HOH", "WAT"):
                r.name = "LIG"
    ms.write_pdb(str(tmp)); return aln.score
done = pd.read_csv(out) if out.exists() else pd.DataFrame(); seen = set(zip(done.get("sid", []), done.get("model", [])))
rows = done.to_dict("records"); gtcache = {}
tmp = D / "_tmp_renum.pdb"; n = 0
for _, m in man.iterrows():
    sid, model = m.sid, m.model
    if (sid, model) in seen: continue
    pf = D / "pool" / (model + "__" + sid.upper() + ".pdb")
    rec = dict(sid=sid, model=model)
    try:
        if not pf.exists(): raise FileNotFoundError(pf.name)
        gp = D / "gt" / f"{sid}.pdb"
        if sid not in gtcache:
            st = gemmi.read_structure(str(gp)); st.setup_entities()
            gtcache[sid] = (st, {c: P.load_structure(gp, ligand_code="LIG", assembly_chain=c) for c in ("A", "B")})
        st, refs = gtcache[sid]; best = None
        for c in ("A", "B"):
            if len(refs[c].lig_xyz) == 0: continue
            renumber(pf, st, c, tmp); mod = P.load_structure(tmp, ligand_code="LIG")
            perm = P.best_ligand_mapping(m.smiles, mod, refs[c])
            l = float(P.lddt_pli(mod, refs[c], lig_perm=perm)); b = float(P.bisy_rmsd(mod, refs[c], lig_perm=perm))
            if best is None or (l == l and (best[0] != best[0] or l > best[0])): best = (l, b, c, len(refs[c].lig_xyz))
        rec.update(lddt_pli=best[0], bisy_rmsd=best[1], gt_chain=best[2], n_lig_atoms=best[3])
    except Exception as ex:
        rec["error"] = f"{type(ex).__name__}: {ex}"[:200]
    rows.append(rec); n += 1
    if n % 100 == 0: pd.DataFrame(rows).to_csv(out, index=False); print(n, flush=True)
pd.DataFrame(rows).to_csv(out, index=False); print("done", len(rows))
