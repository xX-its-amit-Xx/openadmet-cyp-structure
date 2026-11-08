"""Shared helpers for the W9 atlas (Amendment 3 of docs/PREREG_postmortem_cyp3a4.md). Run scripts with `python -P`."""
from __future__ import annotations
import io, zipfile, warnings
from pathlib import Path
import numpy as np, pandas as pd, gemmi
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data/processed/atlas"; OUT.mkdir(parents=True, exist_ok=True)
SC = Path("D:/cyp_scratch/atlas"); SC.mkdir(parents=True, exist_ok=True)
CYP_TRUTH = Path("D:/cyp_scratch/cyp_truth/structures_unblinded")
CYP_SUB = Path("D:/cyp_scratch/pm/sub")
CYP_POOLPDB = Path("D:/cyp_scratch/pm/pool_pdb")
PXR_GT = Path("D:/cyp_scratch/pxr_post/gt")
PXR_SUBZIP = Path("D:/cyp_scratch/pxr_post/subs/prot_rescue8.zip")
PXR_POOL = Path("D:/cyp_scratch/pxr_post/pool")
BB = {"N", "CA", "C", "O", "OXT"}
SWAP = {"ASP": [("OD1", "OD2")], "GLU": [("OE1", "OE2")], "PHE": [("CD1", "CD2"), ("CE1", "CE2")], "TYR": [("CD1", "CD2"), ("CE1", "CE2")],
        "LEU": [("CD1", "CD2")], "VAL": [("CG1", "CG2")], "ARG": [("NH1", "NH2")]}
ONE = {}

def is_aa(r):
    t = gemmi.find_tabulated_residue(r.name)
    return bool(t and t.is_amino_acid())

def prep(st):
    st.setup_entities(); st.remove_alternative_conformations(); st.remove_hydrogens(); return st

def chain_res(ch):
    """{resnum: (resname, {atom: (xyz, b, occ)})} for amino-acid residues (first occurrence per number)."""
    out = {}
    for r in ch:
        if is_aa(r):
            if r.seqid.num in out: continue
            out[r.seqid.num] = (r.name, {a.name.strip(): (np.array([a.pos.x, a.pos.y, a.pos.z]), a.b_iso, a.occ) for a in r if a.element.name != "H"})
    return out

def lig_atoms(res):
    return np.array([[a.pos.x, a.pos.y, a.pos.z] for a in res]), [a.element.name for a in res], np.array([a.b_iso for a in res])

def kabsch(P, Q):
    cp, cq = P.mean(0), Q.mean(0); H = (P - cp).T @ (Q - cq); U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T)); R = Vt.T @ np.diag([1, 1, d]) @ U.T; t = cq - R @ cp
    return R, t

def robust_fit(Pm, Q):
    keep = np.ones(len(Pm), bool)
    for _ in range(6):
        R, t = kabsch(Pm[keep], Q[keep]); dd = np.linalg.norm(Pm @ R.T + t - Q, axis=1)
        nk = dd < max(2.0, np.percentile(dd, 70))
        if nk.sum() < 50 or (nk == keep).all(): break
        keep = nk
    R, t = kabsch(Pm[keep], Q[keep]); return R, t, np.linalg.norm(Pm @ R.T + t - Q, axis=1), keep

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
        if a in names or b in names: best = min(best, rm({a: b, b: a}))
    return best

def seq_of(res):
    keys = sorted(res); s = "".join((gemmi.find_tabulated_residue(res[k][0]).one_letter_code.upper() or "X") for k in keys)
    return keys, s

def aligner():
    from Bio import Align
    al = Align.PairwiseAligner(); al.mode = "global"; al.match_score = 2; al.mismatch_score = -1; al.open_gap_score = -3; al.extend_gap_score = -0.5
    return al

def map_numbering(src_res, dst_res, al):
    """src resnum -> dst resnum by global sequence alignment."""
    sk, ss = seq_of(src_res); dk, ds = seq_of(dst_res)
    aln = al.align(ss, ds)[0]; mp = {}
    for (a0, a1), (b0, b1) in zip(*aln.aligned):
        for k in range(a1 - a0): mp[sk[a0 + k]] = dk[b0 + k]
    return mp
