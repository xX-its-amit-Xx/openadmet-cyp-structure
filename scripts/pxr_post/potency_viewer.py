"""Q3: viewer data -> data/processed/pxr_post/viewer/{tiers.json, structures.json, exemplar_rule.md}.
EXEMPLAR RULE (fixed before looking at structures; ties broken by sid):  from the final submission score ('final'):
  potent_best  = 4 highest-final potent ligands ; potent_worst = 4 lowest-final potent ligands ;
  weak_good    = 4 highest-final ligands of the weak tier (pEC50<5.5) ;
  weak_bad     = among weak-tier ligands flagged UNSTABLE (copy RMSD>1.5 A, or cross-copy LDDT<0.8, or off the main site, or ligand/pocket B ratio in the top tercile of weak),
                 the 4 lowest-final (filled from the lowest-final weak ligands if fewer than 4 are flagged).
Per ligand: crystal chain A, chain B (if present), submitted final, best pool pose, 6 further pool poses (evenly spaced over the remaining score-ranked poses), template-transfer
pose (variant C, top-MCS template).  One shared ligand atom ordering = the crystal display-chain ligand atom order; all in the display-chain crystal frame.  2-decimal precision."""
from potency_common import *
import json, zipfile, dataclasses, gemmi
from cypstruct import pose as P
from Bio import Align
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
VW = OUT / "viewer"; VW.mkdir(exist_ok=True)
D = pd.read_csv(OUT / "potency_master.csv").set_index("sid"); Q = pd.read_csv(OUT / "potency_q2_features.csv").set_index("sid")
M = manifest(); pool = pd.read_csv(OUT / "pool_scores.csv"); pool = pool[~pool.model.isin(EXCL)]
TX = pd.read_csv(OUT / "potency_transfer_ligands.csv")
al = Align.PairwiseAligner(); al.mode = "global"; al.match_score = 2; al.mismatch_score = -1; al.open_gap_score = -3; al.extend_gap_score = -0.5
def aa(r): t = gemmi.find_tabulated_residue(r.name); return bool(t and t.is_amino_acid())
def renumber(model_path, gt_st, cid, tmp):
    ms = gemmi.read_structure(str(model_path)); ms.setup_entities()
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
def ca_map(c): return {r: c.prot_xyz[i] for i, (_c, r, a) in enumerate(c.prot_key) if a == "CA"}
def fit(mod, ref):
    cm, cr = ca_map(mod), ca_map(ref); cen = ref.lig_xyz.mean(0)
    pk = [r for r in sorted(set(cm) & set(cr)) if np.linalg.norm(cr[r] - cen) < 14]
    return kabsch(np.array([cm[r] for r in pk]), np.array([cr[r] for r in pk]))
# ---- exemplar selection
def select():
    d = D.join(Q[["copy_rmsd", "x_mean", "main_site", "bfac_ratio"]], rsuffix="_q").copy(); d = d.reset_index()
    chosen = {}
    pot = d[d.tier == "potent"].sort_values(["final", "sid"]); chosen["potent_worst"] = list(pot.sid[:4]); chosen["potent_best"] = list(pot.sort_values(["final", "sid"], ascending=[False, True]).sid[:4])
    wk = d[d.tier == "weak"].copy(); chosen["weak_good"] = list(wk.sort_values(["final", "sid"], ascending=[False, True]).sid[:4])
    q3 = wk.bfac_ratio.quantile(2 / 3)
    wk["unstable"] = (wk.copy_rmsd > 1.5) | (wk.x_mean < 0.8) | (wk.main_site == 0) | (wk.bfac_ratio >= q3)
    bad = wk[wk.unstable].sort_values(["final", "sid"]); lst = list(bad.sid[:4])
    for s in wk.sort_values(["final", "sid"]).sid:
        if len(lst) >= 4: break
        if s not in lst: lst.append(s)
    chosen["weak_bad"] = lst
    return chosen
def lig_names(st, cid):
    ch = st[0][cid]; ligs = [r for r in ch if r.name == "LIG"]
    if not ligs: return None
    r = max(ligs, key=lambda r: len([a for a in r if a.element.name != "H"]))
    return [(a.name, a.element.name) for a in r if a.element.name != "H"]
def to_disp(mod, ref_c, ref_d, smi, tx_c2d, perm_c2d, aligned_already=False):
    """model Complex (own frame) -> (score, chain, coords in display-chain frame & display atom order)."""
    perm = P.best_ligand_mapping(smi, mod, ref_c)
    if perm is None: return None
    l = float(P.lddt_pli(mod, ref_c, lig_perm=perm)); xyz = mod.lig_xyz[:len(perm)]
    if not aligned_already: R, t = fit(mod, ref_c); xyz = xyz @ R.T + t
    if tx_c2d is not None: xyz = xyz @ tx_c2d[0].T + tx_c2d[1]
    out = np.zeros_like(xyz); full = perm if perm_c2d is None else perm_c2d[perm]
    out[full] = xyz; return l, out
def process(sid, group):
    gp = SCR / "gt" / f"{sid}.pdb"; st = gemmi.read_structure(str(gp)); st.setup_entities(); st.remove_alternative_conformations(); smi = M.loc[sid, "smiles"]
    cx = {c: P.load_structure(gp, ligand_code="LIG", assembly_chain=c) for c in ("A", "B")}; have = [c for c in "AB" if len(cx[c].lig_xyz)]
    disp = have[0]; ref = cx[disp]; names = lig_names(st, disp)
    # transforms / permutations from other chain into display frame
    tx = {disp: None}; pm = {disp: None}
    for c in have:
        if c == disp: continue
        R, t = fit(cx[c], ref); tx[c] = (R, t); pm[c] = P.best_ligand_mapping(smi, cx[c], ref)
    out = dict(sid=sid, group=group, smiles=smi, display_chain=disp, atoms=[[n, e] for n, e in names])
    # bonds from crystal coordinates
    A = P._adjacency(ref.lig_xyz, [e.upper() for e in ref.lig_elem]); out["bonds"] = [[int(i), int(j)] for i, j in zip(*np.where(np.triu(A, 1)))]
    # protein pocket
    d = np.linalg.norm(ref.prot_xyz[:, None] - ref.lig_xyz[None], axis=2).min(1) < 10.0; rs = {}
    for i in np.where(d)[0]:
        _c, rn, an = ref.prot_key[i]; rs.setdefault(rn, []).append([an, *np.round(ref.prot_xyz[i], 2).tolist()])
    out["pocket"] = [[rn, ref.prot_res.get(("A", rn)) or ref.prot_res.get(("B", rn)) or ref.prot_res.get((disp, rn)), a] for rn, a in sorted(rs.items())]
    poses = []
    def add(label, kind, engine, score, xyz, chain=None, extra=None):
        poses.append(dict(label=label, kind=kind, engine=engine, lddt_pli=None if score != score else round(float(score), 4), truth_chain=chain, xyz=np.round(xyz, 2).tolist(), **(extra or {})))
    add("crystal chain " + disp, "crystal", "crystal", 1.0, ref.lig_xyz, disp)
    for c in have:
        if c == disp: continue
        perm = pm[c]
        if perm is None: continue
        xyz = cx[c].lig_xyz[:len(perm)] @ tx[c][0].T + tx[c][1]; o = np.zeros_like(xyz); o[perm] = xyz
        add("crystal chain " + c, "crystal", "crystal", float(P.lddt_pli(cx[c], ref, lig_perm=perm)), o, c)
    tmp = CACHE / f"_tmp_view_{sid}.pdb"
    def model_pose(pf, label, kind, engine, extra=None):
        best = None
        for c in have:
            renumber(pf, st, c, tmp); mod = P.load_structure(tmp, ligand_code="LIG")
            r = to_disp(mod, cx[c], ref, smi, tx.get(c) if c != disp else None, pm.get(c) if c != disp else None)
            if r is not None and (best is None or r[0] > best[0]): best = (r[0], r[1], c)
        if best: add(label, kind, engine, best[0], best[1], best[2], extra)
    fin = M.loc[sid]
    with zipfile.ZipFile(SCR / "subs" / "prot_rescue8.zip") as z:
        fp = CACHE / f"_final_{sid}.pdb"; fp.write_bytes(z.read(f"{sid}.pdb"))
    model_pose(fp, "submitted final (" + str(D.loc[sid, "src"]) + ")", "final", str(D.loc[sid, "src"]))
    pl = pool[pool.sid == sid].dropna(subset=["lddt_pli"]).sort_values("lddt_pli", ascending=False)
    if len(pl):
        b = pl.iloc[0]; model_pose(SCR / "pool" / f"{b.model}__{sid.upper()}.pdb", "best pool pose (" + b.model + ")", "pool_best", b.model)
        rest = pl.iloc[1:]
        idx = sorted({int(round(i)) for i in np.linspace(0, len(rest) - 1, 6)}) if len(rest) else []
        for i in idx:
            r = rest.iloc[i]; model_pose(SCR / "pool" / f"{r.model}__{sid.upper()}.pdb", "pool pose (" + r.model + ")", "pool", r.model)
    # template-transfer pose
    tj = CACHE / f"pose_{sid}.json"
    if tj.exists():
        R_ = json.load(open(tj)); T = R_["sel"]["C"][0]; ch = R_["pairs"][T]["chains"]
        cands = [(c, v) for c, v in ch.items() if isinstance(v, dict) and "sel" in v and v["sel"]["score"] == v["sel"]["score"]]
        if cands:
            c, v = max(cands, key=lambda cv: cv[1]["sel"]["score"]); xyz = np.array(v["sel"]["xyz"]); m = Chem.MolFromSmiles(smi)
            mod = dataclasses.replace(cx[c], lig_xyz=xyz, lig_elem=[a.GetSymbol() for a in m.GetAtoms()])
            r = to_disp(mod, cx[c], ref, smi, tx.get(c) if c != disp else None, pm.get(c) if c != disp else None, aligned_already=True)
            if r: add(f"analog transfer from {T}", "transfer", "template:" + T, r[0], r[1], c, dict(template=T, mcs_n=R_["pairs"][T]["mcs_n"]))
    out["poses"] = poses; return out
if __name__ == "__main__":
    ch = select(); ex = [process(s, g) for g, ss in ch.items() for s in ss]
    json.dump(ex, open(VW / "structures.json", "w"), separators=(",", ":"))
    # tiers.json
    tj = []
    X = TX[(TX.strict == False)].pivot(index="sid", columns="variant", values=["mcs_sel", "tmpl_oracle", "mcs_n"]) if len(TX) else None
    for sid, r in D.iterrows():
        q = Q.loc[sid]
        rec = dict(sid=sid, smiles=M.loc[sid, "smiles"], pEC50=None if r.pEC50 != r.pEC50 else round(float(r.pEC50), 2), tier=r.tier, population=r.population, series=r.series, heavy=int(r.heavy),
                   final=round(float(r.final), 4), final_source=r.src, oracle_pool=round(float(r.oracle13), 4), best_engine=r.best_engine, copyAB_rmsd=None if r.copy_rmsd != r.copy_rmsd else round(float(r.copy_rmsd), 3),
                   cross_copy_lddt=None if r.x_mean != r.x_mean else round(float(r.x_mean), 4), exemplar=next((g for g, ss in ch.items() if sid in ss), None))
        for k in ("res", "rfree", "bfac_ratio", "lig_B", "pocket_B", "lig_occ_min", "buried_frac", "contacts_per_atom", "main_site", "meand_potent", "cent_potent", "LE", "n_anchor_hb", "n_anchor_hy"):
            v = q.get(k); rec[k] = None if v != v else round(float(v), 3)
        if X is not None and sid in X.index:
            for v in "ABC":
                for k in ("mcs_sel", "tmpl_oracle", "mcs_n"):
                    val = X.loc[sid, (k, v)] if (k, v) in X.columns else np.nan
                    rec[f"transfer_{v}_{k}"] = None if val != val else round(float(val), 4)
        tj.append(rec)
    json.dump(tj, open(VW / "tiers.json", "w"), separators=(",", ":"))
    with open(VW / "exemplar_rule.md", "w") as f: f.write(__doc__ + "\n\nSelected: " + json.dumps(ch, indent=1) + "\n")
    import os; print(sum(os.path.getsize(VW / x) for x in os.listdir(VW)) / 1e6, "MB"); print(ch)
