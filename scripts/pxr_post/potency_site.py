"""Pocket-frame placement of every crystal ligand copy (common frame = chain A of x00011-1, all-shared-residue CA fit) and overlap with the POTENT ligands' occupied volume.
Outputs data/processed/pxr_post/potency_site.csv.  For each ligand: fraction of its heavy atoms within 1.5 A of any heavy atom of a DIFFERENT potent ligand (any copy),
distance from its centroid to the nearest other potent centroid, and the same against moderate ligands (control for 'any ligand sits there').  Descriptive.
"""
from potency_common import *
import gemmi
from scipy.spatial import cKDTree
D = master().set_index("sid"); GT = SCR / "gt"
def chain_ca(ch): return {r.seqid.num: np.array(r["CA"][0].pos.tolist()) for r in ch if r.find_atom("CA", "*")}
ref = None; atoms = {}
for sid in D.index:
    st = gemmi.read_structure(str(GT / f"{sid}.pdb")); st.remove_alternative_conformations(); md = st[0]
    cas = {c.name: chain_ca(c) for c in md}
    if ref is None: ref = cas["A"]
    for cn in ("A", "B"):
        ligs = [r for r in md[cn] if r.name == "LIG"] if cn in [c.name for c in md] else []
        if not ligs: continue
        com = sorted(set(ref) & set(cas[cn])); R, t = kabsch(np.array([cas[cn][k] for k in com]), np.array([ref[k] for k in com]))
        r0 = max(ligs, key=len)
        atoms[(sid, cn)] = np.array([a.pos.tolist() for a in r0 if a.element.name != "H"]) @ R.T + t
rows = []
tier = D.tier
def pool_of(tr, excl):
    xs = [v for (s, c), v in atoms.items() if tier[s] == tr and s != excl]
    return np.vstack(xs) if xs else np.zeros((0, 3)), [v.mean(0) for (s, c), v in atoms.items() if tier[s] == tr and s != excl]
for sid in D.index:
    ks = [(sid, c) for c in "AB" if (sid, c) in atoms]
    if not ks: rows.append(dict(sid=sid)); continue
    rec = dict(sid=sid)
    x = atoms[ks[0]]; rec["cx"], rec["cy"], rec["cz"] = x.mean(0)
    for tr in ("potent", "moderate"):
        pa, pc = pool_of(tr, sid)
        tree = cKDTree(pa); d, _ = tree.query(x)
        # best over copies (a copy may be the one in the shared pocket); report copy A and the max over copies
        fr = [float((tree.query(atoms[k])[0] <= 1.5).mean()) for k in ks]
        rec[f"ov_{tr}"] = fr[0]; rec[f"ov_{tr}_max"] = max(fr)
        rec[f"cent_{tr}"] = float(min(np.linalg.norm(c - x.mean(0)) for c in pc))
        rec[f"mind_{tr}"] = float(d.min()); rec[f"meand_{tr}"] = float(d.mean()); rec[f"ov1_{tr}"] = float((d <= 1.0).mean())
    rows.append(rec)
o = pd.DataFrame(rows); o.to_csv(OUT / "potency_site.csv", index=False)
np.savez_compressed(CACHE / "common_frame_lig.npz", **{f"{s}|{c}": v for (s, c), v in atoms.items()})
print(o.merge(D[["tier"]], left_on="sid", right_index=True).groupby("tier")[["ov_potent", "ov1_potent", "meand_potent", "cent_potent", "ov_moderate", "meand_moderate", "cent_moderate"]].median())
