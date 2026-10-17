"""Step 3: query sets for G1/G1b.  python s3_queries.py <pxr|cyp> <out_dir> [limit]
For every crystal: pair table (ligand atom -> contacted residue (side-chain atom <= 4.5 A) with the residue's type, chi bin,
class and the atom's coordinates IN THAT RESIDUE'S FRAME) for the crystal pose and for every decoy:
  * pool poses superposed onto the crystal on pocket CA (residues with any atom within 8 A of the crystal ligand),
  * up to 200 uniform random rotations of the crystal ligand about its centroid (seed 20261015 + ligand index),
  keeping only decoys whose closest contact to the ligand-chain protein (+ crystal heme) is >= 2.2 A.
Protein for the query = the ligand's own chain.  Also stores baseline features and the G1b residue table."""
import sys, os, warnings
from pathlib import Path
import numpy as np, pandas as pd, gemmi
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(HERE))
from cypstruct import pose as P
from common import *
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher, categorical_node_match

which, OUT = sys.argv[1], Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
LIMIT = int(sys.argv[3]) if len(sys.argv) > 3 else None
NROT = 200


def res_table(cx):
    """resnum -> dict(rname, atoms{name:xyz}); heavy atoms of the loaded chain."""
    t = {}
    for (c, r, a), xyz in zip(cx.prot_key, cx.prot_xyz):
        t.setdefault(r, {"rname": cx.prot_res[(c, r)], "at": {}})["at"][a] = xyz
    out = {}
    for r, d in t.items():
        nm = d["rname"]
        at = d["at"]
        if nm not in AAI or nm == "GLY" or not all(k in at for k in ("N", "CA", "C")):
            continue
        rb = rot_bin(nm, at)
        if rb < 0:
            continue
        o, R = frame(at)
        sc = np.array([v for k, v in at.items() if k not in BACKBONE])
        if len(sc) == 0:
            continue
        out[r] = dict(rt=AAI[nm], rb=rb, o=o, R=R, sc=sc)
    return out


def mol_classes(smiles):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    cl, el = classes_from_rdkit(m)
    heavy = Chem.RemoveHs(m)
    G = nx.Graph()
    for a in heavy.GetAtoms():
        G.add_node(a.GetIdx(), el=a.GetSymbol().upper())
    for b in heavy.GetBonds():
        G.add_edge(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
    return np.array(cl), G


def classes_for_crystal(cx, smiles, ccd_cls=None):
    """class per crystal ligand atom. Primary: graph isomorphism crystal <-> SMILES; for CCD ligands also check vs CCD table."""
    n = len(cx.lig_xyz)
    cl_s, G = mol_classes(smiles)
    el = [e.upper() for e in cx.lig_elem]
    A = P._adjacency(cx.lig_xyz, el)
    H = nx.from_numpy_array(A.astype(int))
    for i, e in enumerate(el):
        H.nodes[i]["el"] = e
    out = None
    if len(el) == G.number_of_nodes():
        gm = GraphMatcher(H, G, node_match=categorical_node_match("el", ""))
        for iso in gm.isomorphisms_iter():
            out = np.array([cl_s[iso[i]] for i in range(n)]); break
    src = "smiles"
    if out is None and ccd_cls is not None:
        out = ccd_cls; src = "ccd"
    return out, src


def pairs_for_pose(lig_xyz, lig_cls, rtab, rnums, rtree_pts, rtree, rres):
    """pair records for one pose. returns arrays (atom, resnum_idx, rt, rb, cls, loc[3])."""
    hits = rtree.query_ball_point(lig_xyz, CONTACT)
    A, Rr, Rt, Rb, K, L = [], [], [], [], [], []
    for ai, hl in enumerate(hits):
        if not hl:
            continue
        for ridx in set(rres[hl].tolist()):
            d = rtab[rnums[ridx]]
            loc = d["R"] @ (lig_xyz[ai] - d["o"])
            A.append(ai); Rr.append(ridx); Rt.append(d["rt"]); Rb.append(d["rb"]); K.append(lig_cls[ai]); L.append(loc)
    return (np.array(A, np.int16), np.array(Rr, np.int16), np.array(Rt, np.uint8), np.array(Rb, np.uint8),
            np.array(K, np.uint8), np.array(L, np.float32).reshape(-1, 3))


def baseline(lig_xyz, prot_tree):
    d_pairs = prot_tree.query_ball_point(lig_xyz, CONTACT)
    n_c = sum(len(x) for x in d_pairs)
    n6 = np.array([len(x) for x in prot_tree.query_ball_point(lig_xyz, 6.0)])
    return n_c, float((n6 >= 12).mean())


def kabsch(Pm, Qr):
    pc, qc = Pm.mean(0), Qr.mean(0)
    H = (Pm - pc).T @ (Qr - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def build_one(lid, ref, smiles, pool_cxs, ccd_cls, idx, year, code):
    lig = ref.lig_xyz
    cls, src = classes_for_crystal(ref, smiles, ccd_cls)
    if cls is None:
        return None, "class_map_failed"
    rtab = res_table(ref)
    rnums = sorted(rtab)
    sc_pts, sc_res = [], []
    for k, r in enumerate(rnums):
        for p in rtab[r]["sc"]:
            sc_pts.append(p); sc_res.append(k)
    sc_pts = np.array(sc_pts); sc_res = np.array(sc_res)
    rtree = cKDTree(sc_pts)
    allp = ref.prot_xyz if len(ref.heme_xyz) == 0 else np.vstack([ref.prot_xyz, ref.heme_xyz])
    ptree = cKDTree(allp)
    prot_tree = cKDTree(ref.prot_xyz)
    poses = [("crystal", lig, cls)]
    rng = np.random.default_rng(SEED + idx)
    cen = lig.mean(0)
    n_clash = 0
    for R in Rotation.random(NROT, random_state=int(rng.integers(1 << 30))).as_matrix():
        x = (lig - cen) @ R.T + cen
        if ptree.query(x)[0].min() >= CLASH:
            poses.append(("rot", x, cls))
        else:
            n_clash += 1
    n_pool_in, n_pool_clash = 0, 0
    pocket = P.pocket_residues_from_structure(ref, radius=8.0)
    model_bins = {}
    for name, mcx in pool_cxs:
        try:
            al, fit, nfit = P.align_by_residue(mcx, ref, resnums=pocket)
            perm = P.best_ligand_mapping(smiles, mcx, ref)
            if perm is None:
                continue
        except Exception:
            continue
        x = al.lig_xyz
        c_m = cls[perm]                                  # class of model atom i = class of its mapped crystal atom
        n_pool_in += 1
        mt = res_table(al)
        model_bins[name] = {r: mt[r]["rb"] for r in mt}
        if ptree.query(x)[0].min() >= CLASH:
            poses.append(("pool:" + name, x, c_m))
        else:
            n_pool_clash += 1
    rows = dict(pose=[], kind=[], A=[], R=[], Rt=[], Rb=[], K=[], L=[], nc=[], bur=[])
    for pi, (kind, x, c) in enumerate(poses):
        a, rr, rt, rb, k, l = pairs_for_pose(x, c, rtab, rnums, None, rtree, sc_res)
        nc, bur = baseline(x, prot_tree)
        rows["pose"].append(np.full(len(a), pi, np.int16)); rows["A"].append(a); rows["R"].append(rr)
        rows["Rt"].append(rt); rows["Rb"].append(rb); rows["K"].append(k); rows["L"].append(l)
        rows["kind"].append(kind); rows["nc"].append(nc); rows["bur"].append(bur)
    # G1b residue table: pocket residues (side chain within 4.5 A of the crystal ligand), true bin, model bins
    ra = np.array(rnums)
    pocket_r = sorted({int(ra[j]) for j in set(sc_res[np.concatenate(rtree.query_ball_point(lig, CONTACT)).astype(int)].tolist())}) \
        if len(lig) else []
    mnames = [n for n, _ in pool_cxs]
    mb = np.full((len(pocket_r), len(mnames)), -1, np.int8)
    for j, r in enumerate(pocket_r):
        for m, n in enumerate(mnames):
            mb[j, m] = model_bins.get(n, {}).get(r, -1)
    info = dict(lid=lid, src=src, n_atoms=len(lig), n_rot_kept=sum(1 for p in poses if p[0] == "rot"), n_rot_clash=n_clash,
                n_pool_in=n_pool_in, n_pool_clash=n_pool_clash, year=year, code=code,
                n_pocket_res=len(pocket_r))
    z = dict(pose=np.concatenate(rows["pose"]), A=np.concatenate(rows["A"]), R=np.concatenate(rows["R"]),
             Rt=np.concatenate(rows["Rt"]), Rb=np.concatenate(rows["Rb"]), K=np.concatenate(rows["K"]),
             L=np.concatenate(rows["L"]), kinds=np.array(rows["kind"]), nc=np.array(rows["nc"]),
             bur=np.array(rows["bur"], np.float32), n_atoms=len(lig), res_nums=ra,
             res_rt=np.array([rtab[r]["rt"] for r in rnums], np.uint8), res_rb=np.array([rtab[r]["rb"] for r in rnums], np.uint8),
             pocket_r=np.array(pocket_r, np.int32), pocket_rt=np.array([rtab[r]["rt"] for r in pocket_r], np.uint8),
             pocket_rb=np.array([rtab[r]["rb"] for r in pocket_r], np.uint8), model_bins=mb, model_names=np.array(mnames))
    # for G1b: atoms contacting each pocket residue in the crystal pose = rows of pose 0
    np.savez_compressed(OUT / f"{lid}.npz", **z)
    return info, "ok"


def main():
    infos, fails = [], []
    if which == "pxr":
        from Bio import Align
        D = Path("D:/cyp_scratch/pxr_post")
        man = pd.read_csv(D / "manifest.csv")
        man = man[~man.model.isin(["boltz1", "decaf"])]
        al = Align.PairwiseAligner(); al.mode = "global"; al.match_score = 2; al.mismatch_score = -1
        al.open_gap_score = -3; al.extend_gap_score = -0.5

        def chain_seq(st, cid):
            rs = [r for r in st[0][cid] if gemmi.find_tabulated_residue(r.name) and gemmi.find_tabulated_residue(r.name).is_amino_acid()]
            return rs, "".join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in rs)

        def renumber(mp, gt_st, cid, tmp):
            ms = gemmi.read_structure(str(mp)); ms.setup_entities()
            mrs, mseq = chain_seq(ms, "A"); grs, gseq = chain_seq(gt_st, cid)
            aln = al.align(mseq, gseq)[0]; mp_ = {}
            for (a0, a1), (b0, b1) in zip(*aln.aligned):
                for k in range(a1 - a0):
                    mp_[a0 + k] = grs[b0 + k].seqid.num
            for i, r in enumerate(mrs):
                r.seqid.num = mp_.get(i, 100000 + i)
            for ch in ms[0]:
                for r in ch:
                    if not (gemmi.find_tabulated_residue(r.name) and gemmi.find_tabulated_residue(r.name).is_amino_acid()) and r.name.upper() not in ("HOH", "WAT"):
                        r.name = "LIG"
            ms.write_pdb(str(tmp))

        sids = sorted(man.sid.unique())[:LIMIT]
        tmp = OUT / "_tmp.pdb"
        for idx, sid in enumerate(sids):
            if (OUT / f"{sid}.npz").exists():
                continue
            try:
                gp = D / "gt" / f"{sid}.pdb"
                gst = gemmi.read_structure(str(gp)); gst.setup_entities()
                ref = None
                for c in ("A", "B"):
                    r_ = P.load_structure(gp, ligand_code="LIG", assembly_chain=c)
                    if len(r_.lig_xyz):
                        ref, chain = r_, c; break
                if ref is None:
                    fails.append((sid, "no LIG")); continue
                smi = man[man.sid == sid].smiles.iloc[0]
                pools = []
                for _, m in man[man.sid == sid].iterrows():
                    pf = D / "pool" / f"{m.model}__{sid.upper()}.pdb"
                    if not pf.exists():
                        continue
                    try:
                        renumber(pf, gst, chain, tmp)
                        pools.append((m.model, P.load_structure(tmp, ligand_code="LIG")))
                    except Exception:
                        pass
                info, st = build_one(sid, ref, smi, pools, None, idx, 2025, "LIG")
                if info is None:
                    fails.append((sid, st))
                else:
                    info["chain"] = chain; infos.append(info)
            except Exception as ex:
                fails.append((sid, f"{type(ex).__name__}: {ex}"[:150]))
            if idx % 20 == 0:
                print(idx, len(infos), len(fails), flush=True)
    else:
        val = pd.read_csv(ROOT / "data/processed/validation_ligands.csv")
        ccd = pd.read_parquet(Path("D:/cyp_scratch/pdbprior/ccd_atomclass.parquet"))
        scored = pd.read_csv(ROOT / "data/processed/poses_scored_val87b.csv")
        for idx, v in enumerate(val.itertuples()):
            if LIMIT and idx >= LIMIT: break
            lid = v.id
            if (OUT / f"{lid}.npz").exists():
                continue
            try:
                cif = ROOT / "data/reference/rcsb" / f"{v.pdb}.cif"
                ref = P.load_structure(cif, ligand_code=lid)
                if len(ref.lig_xyz) == 0:
                    fails.append((lid, "no ligand")); continue
                ref = P.load_structure(cif, ligand_code=lid, assembly_chain=ref.lig_chain)
                # CCD class table in the crystal's atom order (name-keyed) if available
                import gemmi as g
                st = g.read_structure(str(cif)); st.remove_alternative_conformations(); st.remove_hydrogens()
                names = None
                for r in st[0][ref.lig_chain]:
                    if r.name == lid:
                        names = [a.name for a in r if a.element.name not in ("H", "D")]; break
                cc = ccd[ccd.code == lid]
                ccd_cls = None
                if names is not None and len(cc) and len(names) == len(ref.lig_xyz):
                    mp = dict(zip(cc.atom, cc.cls))
                    if all(n in mp for n in names):
                        ccd_cls = np.array([mp[n] for n in names])
                    else: ccd_cls = None
                year = int(st.info["_pdbx_database_status.recvd_initial_deposition_date"][:4]) if "_pdbx_database_status.recvd_initial_deposition_date" in st.info else 0
                pools = []
                for k in range(20):
                    f = Path("D:/cyp_scratch/val87b_unsteered") / f"{lid}__unsteered__s1" / f"input_model_{k}.cif"
                    if f.exists():
                        pools.append((f"s{k}", P.load_structure(f)))
                info, stt = build_one(lid, ref, v.smiles, pools, ccd_cls, idx, year, lid)
                if info is None:
                    fails.append((lid, stt))
                else:
                    info["chain"] = ref.lig_chain; info["pdb"] = v.pdb
                    info["ccd_vs_smiles_agree"] = (None if ccd_cls is None else None)
                    infos.append(info)
            except Exception as ex:
                fails.append((lid, f"{type(ex).__name__}: {ex}"[:150]))
            if idx % 10 == 0:
                print(idx, len(infos), len(fails), flush=True)
    old = OUT / "info.csv"
    df = pd.DataFrame(infos)
    if old.exists() and len(df):
        df = pd.concat([pd.read_csv(old), df])
    if len(df): df.to_csv(old, index=False)
    pd.DataFrame(fails, columns=["id", "reason"]).to_csv(OUT / "fails.csv", mode="a", index=False)
    print("built", len(infos), "fails", len(fails), fails[:5])


main()
