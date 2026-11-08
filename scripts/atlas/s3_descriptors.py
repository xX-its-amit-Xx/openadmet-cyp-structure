"""W9 step 3: template availability (R6), conservation (R7, CYP3A4 only), residue type (R8), ligand descriptors; writes the atlas tables.
python -P scripts/atlas/s3_descriptors.py"""
import sys, pickle
sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from common import *
from rdkit import Chem, RDLogger, DataStructs
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors, Crippen
RDLogger.DisableLog("rdApp.*")
CUT = {"CYP3A4": "2026-09-08", "PXR": "2026-03-16"}
al = aligner()
res = pd.read_csv(SC / "residues_geom_all.csv")
lig = pd.read_csv(OUT / "ligand_geom.csv")
pri = pd.read_csv(OUT / "prior_entries.csv")

def truth_chain_res(chal, sid):
    if chal == "CYP3A4":
        pg = pd.read_csv(ROOT / "data/processed/postmortem/per_ligand.csv").set_index("id")
        ch = pg.loc[sid, "primary_copy"][0]; p = CYP_TRUTH / f"{sid}.pdb"
    else:
        p = PXR_GT / f"{sid}.pdb"; st0 = gemmi.read_structure(str(p)); ch = next(c.name for c in st0[0] if any(r.name == "LIG" for r in c))
    return chain_res(prep(gemmi.read_structure(str(p)))[0][ch])

# ---- R6 template coverage on an anchor numbering per protein
cov = {}; anchors = {}
for chal in ("CYP3A4", "PXR"):
    sids = sorted(res[res.challenge == chal].id.unique()); anchors[chal] = truth_chain_res(chal, sids[0])
    ak, aseq = seq_of(anchors[chal]); resolved = {k: 0 for k in ak}; n = 0
    for _, e in pri[(pri.protein == chal) & (pri.release < CUT[chal])].iterrows():
        p = SC / "prior" / f"{e.entry}.cif"
        try:
            st = gemmi.read_structure(str(p)); st.remove_alternative_conformations(); m = st[0]
        except Exception:
            continue
        got = set(); ok = False
        for ch in m:
            cr = {}
            for r in ch:
                if is_aa(r) and any(a.name == "CA" for a in r) and r.seqid.num not in cr:
                    cr[r.seqid.num] = (r.name, {"CA": None})
            if len(cr) < 120: continue
            keys, s = seq_of(cr); aln = al.align(s, aseq)[0]
            ident = sum(s[a0 + k] == aseq[b0 + k] for (a0, a1), (b0, b1) in zip(*aln.aligned) for k in range(a1 - a0)) / max(1, len(s))
            if ident < 0.6: continue
            ok = True
            for (a0, a1), (b0, b1) in zip(*aln.aligned):
                for k in range(a1 - a0): got.add(ak[b0 + k])
        if ok:
            n += 1
            for k in got: resolved[k] += 1
    cov[chal] = {k: v / max(n, 1) for k, v in resolved.items()}; print(chal, "prior structures used", n, flush=True)
    pd.Series(cov[chal]).rename("template_cov").rename_axis("anchor_resnum").reset_index().to_csv(OUT / f"template_cov_{chal}.csv", index=False)

# ---- R7 conservation (CYP3A4)
def a3m_cons(path):
    seqs = []; cur = []
    for l in open(path):
        if l.startswith(">"):
            if cur: seqs.append("".join(cur)); cur = []
        elif not l.startswith("#"): cur.append("".join(c for c in l.strip() if not c.islower()))
    if cur: seqs.append("".join(cur))
    q = seqs[0]; L = len(q); seqs = [s for s in seqs if len(s) == L]
    AA = "ACDEFGHIKLMNPQRSTVWY"; ent = np.full(L, np.nan)
    for j in range(L):
        col = [s[j] for s in seqs if s[j] in AA]
        if len(col) >= 0.5 * len(seqs):
            c = np.array([col.count(a) for a in AA], float) / len(col); c = c[c > 0]; ent[j] = -(c * np.log(c)).sum() / np.log(20)
    return q, 1 - ent, len(seqs)
q, cons, nseq = a3m_cons(ROOT / "data/reference/cyp3a4.a3m"); print("a3m seqs", nseq, flush=True)
ak, aseq = seq_of(anchors["CYP3A4"]); aln = al.align(q.replace("-", ""), aseq)[0]
qpos = [i for i, c in enumerate(q) if c != "-"]; cons_anchor = {}
for (a0, a1), (b0, b1) in zip(*aln.aligned):
    for k in range(a1 - a0): cons_anchor[ak[b0 + k]] = cons[qpos[a0 + k]]

# ---- per-structure mapping to anchor, then join
TYPE = {**{a: "hydrophobic" for a in ("ALA", "VAL", "LEU", "ILE", "MET", "PRO")}, **{a: "aromatic" for a in ("PHE", "TYR", "TRP")},
        **{a: "polar" for a in ("SER", "THR", "ASN", "GLN", "CYS", "HIS")}, **{a: "charged" for a in ("ASP", "GLU", "LYS", "ARG")}, "GLY": "small"}
parts = []
for (chal, sid), g in res.groupby(["challenge", "id"]):
    g = g[(g.d_lig <= 12.0) & g.sc_rmsd.notna() & ~g.resname.isin(["GLY", "ALA"])].copy()
    mp = map_numbering(truth_chain_res(chal, sid), anchors[chal], al)
    g["anchor"] = g.resnum.map(mp)
    g["template_cov"] = g.anchor.map(cov[chal])
    g["cons"] = g.anchor.map(cons_anchor) if chal == "CYP3A4" else np.nan
    g["rtype"] = g.resname.map(TYPE)
    g["hard"] = (g.sc_rmsd >= 2.0).astype(int)
    parts.append(g)
R = pd.concat(parts); R["challenge"] = R.challenge.astype(str)
R.round(3).to_csv(OUT / "residues.csv", index=False); print("residues", R.shape, R.groupby("challenge").hard.mean().to_dict())

# ---- ligands
smi = {}
nb = pd.read_csv("D:/cyp_scratch/cyp_truth/cyp-challenge-TEST-BLINDED_structures.csv").set_index("Molecule_Name").SMILES.to_dict()
smi.update({("CYP3A4", k): v for k, v in nb.items()})
mf = pd.read_csv("D:/cyp_scratch/pxr_post/manifest.csv").drop_duplicates("sid").set_index("sid")
smi.update({("PXR", k): v for k, v in mf.smiles.items()})
priorfp = {}
for chal in CUT:
    fps = []
    for _, e in pri[(pri.protein == chal) & (pri.release < CUT[chal])].iterrows():
        for item in str(e.ligands).split("|"):
            if ":" in item:
                m = Chem.MolFromSmiles(item.split(":", 1)[1])
                if m is not None: fps.append(AllChem.GetMorganFingerprintAsBitVect(m, 2, 2048))
    priorfp[chal] = fps; print(chal, "prior ligand fps", len(fps))
# shipped scores
ps = pd.read_csv(ROOT / "data/processed/postmortem/per_ligand.csv").set_index("id")
sub = pd.read_csv(ROOT / "data/processed/pxr_post/submission_scores.csv"); sub = sub[sub.model == "SUB_prot_rescue8"].set_index("sid")
pool = pd.read_csv(ROOT / "data/processed/pxr_post/pool_scores.csv"); pool = pool[~pool.model.isin(["boltz1", "decaf"]) & pool.lddt_pli.notna()]
poorc = pool.groupby("sid").lddt_pli.max()
rows = []
for _, r in lig.iterrows():
    chal, sid = r.challenge, r.id; m = Chem.MolFromSmiles(smi.get((chal, sid), ""))
    d = r.to_dict()
    if m is not None:
        d.update(rotb=rdMolDescriptors.CalcNumRotatableBonds(m), tpsa=rdMolDescriptors.CalcTPSA(m), clogp=Crippen.MolLogP(m), rings=rdMolDescriptors.CalcNumRings(m),
                 fsp3=rdMolDescriptors.CalcFractionCSP3(m), charge=Chem.GetFormalCharge(m), stereo=len(Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False)))
        fp = AllChem.GetMorganFingerprintAsBitVect(m, 2, 2048); d["max_tanimoto_prior"] = max(DataStructs.BulkTanimotoSimilarity(fp, priorfp[chal])) if priorfp[chal] else np.nan
    if chal == "CYP3A4":
        d["shipped_repo"] = ps.loc[sid, "shipped_repo"]; d["shipped_mdl"] = ps.loc[sid, "shipped_mdl"]; d["oracle_repo"] = ps.loc[sid, "oracle_pb_repo"]; d["live"] = ps.loc[sid, "live"]
    else:
        d["shipped_repo"] = sub.lddt_pli.get(sid, np.nan); d["shipped_mdl"] = np.nan; d["oracle_repo"] = poorc.get(sid, np.nan); d["live"] = 1
    rows.append(d)
L = pd.DataFrame(rows)
rg = R.groupby(["challenge", "id"])
L = L.merge(rg.agg(pocket_template_cov=("template_cov", "mean"), pocket_Bz=("Bz", "mean"), pocket_loop_frac=("region", lambda s: (s == "loop").mean())).reset_index(), on=["challenge", "id"], how="left")
L["hard"] = (L.shipped_repo < 0.5).astype(int); L["hard_oracle"] = (L.oracle_repo < 0.5).astype(int); L["hard_mdl"] = (L.shipped_mdl < 0.5).astype(float)
L.round(4).to_csv(OUT / "ligands.csv", index=False); print(L.groupby("challenge")[["hard", "hard_oracle", "shipped_repo", "oracle_repo"]].mean())
