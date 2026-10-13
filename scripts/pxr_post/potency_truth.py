"""Truth-side measurements per crystal: A<->B copy reproducibility (cross-copy LDDT-PLI 'ceiling'), truth-quality proxies (B, occupancy, altlocs, packing),
anchor-residue contacts, buried fraction.  Resumable (per-sid cache in D:/cyp_scratch/pxr_post/potency).   python potency_truth.py"""
from potency_common import *
import json, gemmi, multiprocessing as mp
from cypstruct import pose as P
from rdkit import RDLogger; RDLogger.DisableLog("rdApp.*")
M = manifest(); GT = SCR / "gt"
RAD = {"C": 1.7, "N": 1.55, "O": 1.52, "S": 1.8}
def sphere(n=92):
    i = np.arange(n) + 0.5; phi = np.arccos(1 - 2 * i / n); th = np.pi * (1 + 5 ** 0.5) * i
    return np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]
SP = sphere()
def sasa(xyz, el, others_xyz, others_el, probe=1.4):
    r = np.array([RAD.get(e.upper(), 1.7) for e in el]) + probe
    ro = np.array([RAD.get(e.upper(), 1.7) for e in others_el]) + probe if len(others_xyz) else np.zeros(0)
    tot = []
    for i in range(len(xyz)):
        pts = xyz[i] + SP * r[i]; ok = np.ones(len(pts), bool)
        for j in range(len(xyz)):
            if j != i and np.linalg.norm(xyz[j] - xyz[i]) < r[i] + r[j]: ok &= np.linalg.norm(pts - xyz[j], axis=1) >= r[j]
        if len(others_xyz):
            nb = np.where(np.linalg.norm(others_xyz - xyz[i], axis=1) < r[i] + ro.max())[0]
            for j in nb: ok &= np.linalg.norm(pts - others_xyz[j], axis=1) >= ro[j]
        tot.append(4 * np.pi * r[i] ** 2 * ok.mean())
    return float(np.sum(tot))
def header(path):
    res = rfree = None
    for ln in open(path):
        if "RESOLUTION RANGE HIGH" in ln: res = float(ln.split(":")[1])
        if "FREE R VALUE  " in ln and ":" in ln and "TEST" not in ln:
            try: rfree = float(ln.split(":")[1])
            except Exception: pass
        if ln.startswith("ATOM"): break
    return res, rfree
def chain_info(st, cid):
    """raw per-chain ligand/pocket stats straight from the deposited file (altlocs kept)."""
    ch = st[0][cid]; ligs = [r for r in ch if r.name == "LIG"]
    if not ligs: return None
    prot = [(a, r) for r in ch if gemmi.find_tabulated_residue(r.name) and gemmi.find_tabulated_residue(r.name).is_amino_acid() for a in r if a.element.name != "H"]
    pxyz = np.array([a.pos.tolist() for a, r in prot]); pB = np.array([a.b_iso for a, r in prot]); prn = np.array([r.seqid.num for a, r in prot])
    pel = np.array([a.element.name for a, r in prot])
    lat = [a for r in ligs for a in r if a.element.name != "H"]
    lxyz = np.array([a.pos.tolist() for a in lat]); lB = np.array([a.b_iso for a in lat]); occ = np.array([a.occ for a in lat]); el = np.array([a.element.name for a in lat])
    dm = np.linalg.norm(lxyz[:, None] - pxyz[None], axis=2)
    pocket = (dm < 5.0).any(0); near8 = (dm < 8.0).any(0)
    resmask = np.isin(prn, list(set(prn[pocket])))
    out = dict(n_lig_res=len(ligs), n_atoms=len(lat), lig_B=float(lB.mean()), lig_Bmax=float(lB.max()), lig_occ=float(occ.mean()), lig_occ_min=float(occ.min()),
               n_occ_lt1=int((occ < 0.999).sum()), n_altloc=int(sum(a.altloc != "\0" for a in lat)),
               pocket_B=float(pB[resmask].mean()), pocket8_B=float(pB[near8].mean()), min_contact=float(dm.min()), n_close=int((dm < 2.5).sum()),
               contacts_per_atom=float((dm < 4.0).sum() / len(lat)), bfac_ratio=float(lB.mean() / pB[resmask].mean()),
               frac_atoms_B_gt_pocket2=float((lB > 2 * pB[resmask].mean()).mean()))
    anch = {}
    for rn in ANCHORS:
        m = prn == rn
        if not m.any(): anch[rn] = (None, None); continue
        sub = dm[:, m]; pe = pel[m]
        hb = bool(((np.isin(el, ["N", "O"])[:, None]) & np.isin(pe, ["N", "O"])[None] & (sub <= 3.5)).any())
        hy = bool(((el == "C")[:, None] & (pe == "C")[None] & (sub <= 4.0)).any())
        anch[rn] = (hb, hy)
    out["anch"] = {str(k): v for k, v in anch.items()}
    return out
def ca_of(c): return {r: c.prot_xyz[i] for i, (_c, r, a) in enumerate(c.prot_key) if a == "CA"}
def work(sid):
    f = CACHE / f"truth_{sid}.json"
    if f.exists(): return json.load(open(f))
    rec = dict(sid=sid)
    try:
        gp = GT / f"{sid}.pdb"; st = gemmi.read_structure(str(gp)); st.setup_entities(); smi = M.loc[sid, "smiles"]
        rec["res"], rec["rfree"] = header(gp)
        cx = {c: P.load_structure(gp, ligand_code="LIG", assembly_chain=c) for c in ("A", "B")}
        have = [c for c in ("A", "B") if len(cx[c].lig_xyz)]
        rec["have"] = "".join(have)
        for c in have:
            rec[c] = chain_info(st, c)
            cc = cx[c]; prot = cc.prot_xyz; pel = [k[2][0] for k in cc.prot_key]
            lig = cc.lig_xyz; lel = [e.upper() for e in cc.lig_elem]
            free = sasa(lig, lel, np.zeros((0, 3)), [])
            m = np.linalg.norm(prot[:, None] - lig[None], axis=2).min(1) < 12
            comp = sasa(lig, lel, prot[m], [pel[i] for i in np.where(m)[0]])
            rec[c]["buried_frac"] = 1 - comp / free
        if len(have) == 2:
            for a, b in (("A", "B"), ("B", "A")):
                perm = P.best_ligand_mapping(smi, cx[a], cx[b])
                if perm is None: rec[f"x_{a}{b}"] = None; continue
                rec[f"x_{a}{b}"] = float(P.lddt_pli(cx[a], cx[b], lig_perm=perm))
                if a == "A":
                    cb = ca_of(cx["B"]); ca = ca_of(cx["A"]); com = sorted(set(cb) & set(ca))
                    cen = cx["B"].lig_xyz.mean(0)
                    pk = [r for r in com if np.linalg.norm(cb[r] - cen) < 14]
                    R, t = kabsch(np.array([ca[r] for r in pk]), np.array([cb[r] for r in pk]))
                    la = (cx["A"].lig_xyz @ R.T + t)[:len(perm)]
                    rec["copy_rmsd_pocket"] = float(np.sqrt(((la - cx["B"].lig_xyz[perm]) ** 2).sum(1).mean()))
                    rec["copy_cent"] = float(np.linalg.norm(la.mean(0) - cx["B"].lig_xyz.mean(0)))
    except Exception as ex:
        rec["error"] = f"{type(ex).__name__}: {ex}"[:200]
    json.dump(rec, open(f, "w"), default=float); return rec
if __name__ == "__main__":
    sids = list(master().sid)
    with mp.Pool(8) as pool: recs = pool.map(work, sids, chunksize=2)
    print(sum("error" in r for r in recs), "errors of", len(recs))
    rows = []
    for r in recs:
        row = dict(sid=r["sid"], res=r.get("res"), rfree=r.get("rfree"), have=r.get("have"), x_AB=r.get("x_AB"), x_BA=r.get("x_BA"),
                   copy_rmsd_pocket=r.get("copy_rmsd_pocket"), copy_cent=r.get("copy_cent"), error=r.get("error"))
        for c in "AB":
            if r.get(c):
                for k, v in r[c].items():
                    if k == "anch":
                        for rn, (hb, hy) in v.items(): row[f"{c}_hb{rn}"] = hb; row[f"{c}_hy{rn}"] = hy
                    else: row[f"{c}_{k}"] = v
        rows.append(row)
    pd.DataFrame(rows).to_csv(OUT / "potency_truth.csv", index=False); print("done")
