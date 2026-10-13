"""Leave-one-out ANALOG-TRANSFER ceiling for the PXR crystals (FINDING 050, Q1b).  Post-hoc, descriptive.
For each test ligand t, every OTHER crystal ligand T is a candidate template: superpose T's protein on t's crystal protein (pocket CA), place the
t/T maximum-common-substructure (rdFMCS, ringMatchesRingOnly) atoms of t at T's coordinates, build the rest by constrained ETKDG embedding
(coordMap) + MMFF with the MCS held fixed, pick among 50 conformers by (min clash with t's CRYSTAL protein, then MMFF energy) and score with repo LDDT-PLI
(best of chain A/B truth).  The protein is t's own crystal protein, so this is an optimistic holo-pocket ceiling.
Phase 1: MCS of every ordered pair (cache mcs_<sid>.json).  Phase 2: poses for the top-K templates per variant (cache pose_<sid>.json).
Variants: A = templates with pEC50>=6 ; B = templates with any activity record ; C = all other ligands.   python potency_transfer.py [nproc]"""
from potency_common import *
import json, sys, dataclasses, time, multiprocessing as mp
import gemmi, networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher, categorical_node_match
from rdkit import Chem, RDLogger, DataStructs
from rdkit.Chem import AllChem, rdFMCS, rdMolAlign
from rdkit.Geometry import Point3D
RDLogger.DisableLog("rdApp.*")
from cypstruct import pose as P
M = manifest(); MAS = master().set_index("sid"); SIDS = list(MAS.index)
GT = SCR / "gt"; K = 3; MIN_MCS = 8; NCONF = 50
def mol_of(sid): return Chem.MolFromSmiles(M.loc[sid, "smiles"])
def fp_of(m): return AllChem.GetMorganFingerprintAsBitVect(m, 2, 2048)
_CX = {}
def cxs(sid):
    if sid not in _CX:
        gp = GT / f"{sid}.pdb"; _CX[sid] = {c: P.load_structure(gp, ligand_code="LIG", assembly_chain=c) for c in ("A", "B")}
    return _CX[sid]
def crystal_to_smiles_coords(sid, chain):
    """coordinates of the crystal ligand in SMILES-atom order (graph isomorphism on heavy atoms), or None."""
    cx = cxs(sid)[chain]; m = mol_of(sid)
    if len(cx.lig_xyz) != m.GetNumAtoms(): return None
    el = [e.upper() for e in cx.lig_elem]
    ga = nx.from_numpy_array(P._adjacency(cx.lig_xyz, el)); nx.set_node_attributes(ga, {i: e for i, e in enumerate(el)}, "el")
    gb = nx.Graph(); gb.add_nodes_from((a.GetIdx(), {"el": a.GetSymbol().upper()}) for a in m.GetAtoms()); gb.add_edges_from((b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds())
    gm = GraphMatcher(gb, ga, node_match=categorical_node_match("el", ""))
    for iso in gm.isomorphisms_iter():            # smiles idx -> crystal idx
        return np.array([cx.lig_xyz[iso[i]] for i in range(m.GetNumAtoms())])
    return None
def tmpl_chain(sid):
    cx = cxs(sid); return "A" if len(cx["A"].lig_xyz) else "B"
# ---------------- phase 1 ----------------
def mcs_job(t):
    f = CACHE / f"mcs_{t}.json"
    if f.exists(): return json.load(open(f))
    mt = mol_of(t); ft = fp_of(mt); rows = []
    for T in SIDS:
        if T == t: continue
        mT = mol_of(T)
        r = rdFMCS.FindMCS([mt, mT], ringMatchesRingOnly=True, timeout=2, atomCompare=rdFMCS.AtomCompare.CompareElements, bondCompare=rdFMCS.BondCompare.CompareOrder)
        rows.append(dict(T=T, mcs_n=int(r.numAtoms), mcs_b=int(r.numBonds), smarts=r.smartsString, timeout=bool(r.canceled), tani=float(DataStructs.TanimotoSimilarity(ft, fp_of(mT)))))
    json.dump(rows, open(f, "w")); return rows
def select_templates(t, rows):
    """top-K templates per variant, ordered by (MCS atoms, Tanimoto)."""
    out = {}
    for v, ok in (("A", lambda T: MAS.loc[T, "pEC50"] >= 6.0), ("B", lambda T: MAS.loc[T, "pEC50"] == MAS.loc[T, "pEC50"]), ("C", lambda T: True)):
        cand = sorted([r for r in rows if ok(r["T"])], key=lambda r: (-r["mcs_n"], -r["tani"], r["T"]))
        out[v] = [r["T"] for r in cand[:K]]
    return out
# ---------------- phase 2 ----------------
def clash_cost(lig, el, prot, pel):
    d = np.linalg.norm(lig[:, None] - prot[None], axis=2)
    polar = np.isin(np.array(el), ["N", "O"])[:, None] & np.isin(np.array(pel), ["N", "O"])[None]
    thr = np.where(polar, 2.5, 2.9)
    return int((d < thr).sum()), float(np.clip(thr - d, 0, None).sum())
def build_pose(t, T, row, chain, rng_seed=7):
    """returns dict(sel=(coords,score,...), best=(coords,score,...)) for one (t,T,chain) or None."""
    cxt = cxs(t)[chain]; cxT = cxs(T); cT = tmpl_chain(T)
    tc = crystal_to_smiles_coords(T, cT)
    if tc is None: return dict(err="template_graph")
    # superpose template protein on t protein (pocket CA)
    ca_t = {r: cxt.prot_xyz[i] for i, (_c, r, a) in enumerate(cxt.prot_key) if a == "CA"}
    ca_T = {r: cxT[cT].prot_xyz[i] for i, (_c, r, a) in enumerate(cxT[cT].prot_key) if a == "CA"}
    cen = cxt.lig_xyz.mean(0); pk = [r for r in sorted(set(ca_t) & set(ca_T)) if np.linalg.norm(ca_t[r] - cen) < 14]
    if len(pk) < 8: return dict(err="few_pocket_ca")
    R, tr = kabsch(np.array([ca_T[r] for r in pk]), np.array([ca_t[r] for r in pk]))
    tc = tc @ R.T + tr
    pk_rmsd = float(np.sqrt(((np.array([ca_T[r] for r in pk]) @ R.T + tr - np.array([ca_t[r] for r in pk])) ** 2).sum(1).mean()))
    mt, mT = mol_of(t), mol_of(T); q = Chem.MolFromSmarts(row["smarts"])
    tms = list(dict.fromkeys(mt.GetSubstructMatches(q, uniquify=False, maxMatches=2000))); Tm = mT.GetSubstructMatch(q)
    if not tms or not Tm: return dict(err="mcs_match")
    rng = np.random.default_rng(rng_seed); idx = [0] + list(rng.permutation(len(tms) - 1)[:3] + 1) if len(tms) > 1 else [0]
    maps = [tms[i] for i in idx[:4]]
    mh = Chem.AddHs(mt); n_heavy = mt.GetNumAtoms(); el = [a.GetSymbol() for a in mt.GetAtoms()]
    prot = cxt.prot_xyz; pel = [k[2][0] for k in cxt.prot_key]
    per = max(1, NCONF // len(maps)); cands = []
    for mi, tm in enumerate(maps):
        cm = {int(a): Point3D(*map(float, tc[Tm[j]])) for j, a in enumerate(tm)}
        target = {int(a): tc[Tm[j]] for j, a in enumerate(tm)}
        ps = AllChem.ETKDGv3(); ps.randomSeed = rng_seed + mi; ps.useRandomCoords = True; ps.SetCoordMap(cm); ps.numThreads = 1; ps.maxIterations = 200; ps.timeout = 6
        m2 = Chem.Mol(mh); AllChem.EmbedMultipleConfs(m2, per, ps); cids = [c.GetId() for c in m2.GetConformers()]; mode = "coordmap"
        if not cids:
            ps2 = AllChem.ETKDGv3(); ps2.randomSeed = rng_seed + mi; ps2.useRandomCoords = True; ps2.numThreads = 1; ps2.timeout = 6
            AllChem.EmbedMultipleConfs(m2, per, ps2); cids = [c.GetId() for c in m2.GetConformers()]; mode = "freealign"
        if not cids: continue
        props = AllChem.MMFFGetMoleculeProperties(m2)
        amap = [(int(a), int(a)) for a in target]
        for cid in cids:
            conf = m2.GetConformer(cid)
            X = np.array(conf.GetPositions()); src = X[list(target)]; dst = np.array([target[a] for a in target])
            Rr, tt = kabsch(src, dst); X = X @ Rr.T + tt
            for a, tup in target.items(): X[a] = tup
            for i in range(m2.GetNumAtoms()): conf.SetAtomPosition(i, Point3D(*map(float, X[i])))
            e = np.nan
            if props is not None:
                ff = AllChem.MMFFGetMoleculeForceField(m2, props, confId=cid)
                for a in target: ff.AddFixedPoint(int(a))
                ff.Minimize(maxIts=1000); e = ff.CalcEnergy()
            xy = np.array(conf.GetPositions())[:n_heavy]
            nc, cc = clash_cost(xy, el, prot, pel)
            cands.append(dict(xyz=xy, n_clash=nc, clash=cc, e=e, mode=mode))
    if not cands: return dict(err="embed_failed")
    def sc(c):
        mod = dataclasses.replace(cxt, lig_xyz=c["xyz"], lig_elem=el, lig_name="LIG"); perm = P.best_ligand_mapping(M.loc[t, "smiles"], mod, cxt)
        return float(P.lddt_pli(mod, cxt, lig_perm=perm)) if perm is not None else np.nan
    key = lambda c: (c["n_clash"], c["clash"], c["e"] if c["e"] == c["e"] else 1e9)
    sel = min(cands, key=key); sel["score"] = sc(sel)
    # conformer-oracle (diagnostic): score the 12 lowest-clash candidates
    top = sorted(cands, key=key)[:12]
    for c in top:
        if "score" not in c: c["score"] = sc(c)
    best = max(top, key=lambda c: -1 if c["score"] != c["score"] else c["score"])
    f = lambda c: dict(xyz=np.round(c["xyz"], 2).tolist(), score=c["score"], n_clash=c["n_clash"], e=None if c["e"] != c["e"] else float(c["e"]), mode=c["mode"])
    return dict(sel=f(sel), best=f(best), n_cand=len(cands), n_maps=len(maps), pk_rmsd=pk_rmsd)
def pose_job(t):
    f = CACHE / f"pose_{t}.json"
    if f.exists(): return json.load(open(f))
    rows = json.load(open(CACHE / f"mcs_{t}.json")); byT = {r["T"]: r for r in rows}
    sel = select_templates(t, rows); need = sorted({T for v in sel.values() for T in v})
    res = dict(sid=t, sel=sel, pairs={})
    have = [c for c in ("A", "B") if len(cxs(t)[c].lig_xyz)]
    for T in need:
        row = byT[T]; out = dict(mcs_n=row["mcs_n"], tani=row["tani"], identical=bool(row["mcs_n"] == mol_of(t).GetNumAtoms() == mol_of(T).GetNumAtoms()), chains={})
        if row["mcs_n"] >= MIN_MCS:
            for c in have:
                try: out["chains"][c] = build_pose(t, T, row, c)
                except Exception as ex: out["chains"][c] = dict(err=f"{type(ex).__name__}: {ex}"[:150])
        res["pairs"][T] = out
    json.dump(res, open(f, "w")); return res
if __name__ == "__main__":
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    t0 = time.time()
    with mp.Pool(nproc) as pool:
        for i, _ in enumerate(pool.imap_unordered(mcs_job, SIDS, chunksize=1)):
            if i % 20 == 0: print("mcs", i, round(time.time() - t0), flush=True)
        for i, _ in enumerate(pool.imap_unordered(pose_job, SIDS, chunksize=1)):
            if i % 10 == 0: print("pose", i, round(time.time() - t0), flush=True)
    print("done")
