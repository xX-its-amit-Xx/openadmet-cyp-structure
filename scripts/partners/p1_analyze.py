"""P1 analysis (PREREG_designed_context.md): crystal-ligand ADMISSION in the predicted protein (FINDING 027 definition: after CA superposition on the crystal
by residue number, the closest crystal-ligand heavy atom to any predicted protein heavy atom is >= 2.2 A), plus M1/M2/M3 vs the same-engine monomer pool.
python scripts/partners/p1_analyze.py   (needs data/processed/engines/p1_{b5,porfmn,dimer}_scores.csv and D:/cyp_scratch/p1_MODE, protenix_a2b)"""
import sys, json, numpy as np, pandas as pd, gemmi
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src"))
from cypstruct import pose as P
val = pd.read_csv(ROOT / "data/processed/validation_ligands.csv").set_index("id")
pil = json.load(open(ROOT / "data/processed/engine_bakeoff_pilot_set.json"))["pilot_ligands"]
pil = [p if isinstance(p, str) else p.get("ligand", p.get("id")) for p in pil]
rel = pd.read_csv(ROOT / "data/processed/validation_release_dates.csv").set_index("id")
CUT = 2.2; refs = {}
def ref_of(L):
    if L not in refs:
        pdb = val.loc[L, "pdb"]; cif = ROOT / "data/reference/rcsb" / f"{pdb.upper()}.cif"; st = gemmi.read_structure(str(cif)); st.setup_entities()
        chain = next(c.name for c in st[0] if any(r.name.strip().upper() == L for r in c)); refs[L] = P.load_structure(cif, ligand_code=L, assembly_chain=chain)
    return refs[L]
def admit(path, L):
    m = P.load_structure(path); ref = ref_of(L); al, _r, _n = P.align_by_residue(m, ref)
    keep = [i for i, (c, r, a) in enumerate(al.prot_key) if not a.startswith("H")]
    from scipy.spatial import cKDTree
    return float(cKDTree(al.prot_xyz[keep]).query(ref.lig_xyz)[0].min())
def run(tag, d_dir, scores):
    s = pd.read_csv(scores); s = s[s.ligand.isin(pil)].copy(); out = []
    for L, f in zip(s.ligand, s["sample"]):
        try: out.append(admit(Path(d_dir) / L / f, L))
        except Exception: out.append(np.nan)
    s["min_contact"] = out; s["admit"] = s.min_contact >= CUT; return s
res = {}
res["monomer"] = run("monomer", "D:/cyp_scratch/protenix_a2b", ROOT / "data/processed/engines/protenix_a2b_scores.csv")
for m in ("b5", "porfmn", "dimer"):
    f = ROOT / f"data/processed/engines/p1_{m}_scores.csv"
    if f.exists(): res[m] = run(m, f"D:/cyp_scratch/p1_{m}", f)
def ci(x, n=20000):
    x = np.asarray(x, float); s = np.random.default_rng(1).choice(x, (n, len(x))).mean(1); return np.round(np.percentile(s, [2.5, 97.5]), 4)
def per_lig(s):
    g = s.groupby("ligand"); return pd.DataFrame(dict(m1=g.lddt_pli.mean(), orc=g.lddt_pli.max(), pb=g.pb_status.apply(lambda x: (x == "pass").mean()),
                                                      adm=g.admit.mean(), any_adm=g.admit.max().astype(float)))
base = per_lig(res["monomer"]); lines = []
for k, s in res.items():
    d = per_lig(s).reindex(base.index); un = [l for l in d.index if pd.to_datetime(rel.loc[l, "release"]) > pd.Timestamp("2023-06-01")]
    row = f"{k:8s} n_samples={len(s)} | admission (sample level) {s.admit.mean():.3f} | ligand-mean admission {d.adm.mean():.3f} | M1 {d.m1.mean():.4f} | oracle {d.orc.mean():.4f} | PB pass {d.pb.mean():.3f} | Fe-SG<3 {(s.sg_fe < 3).mean():.3f}"
    if k != "monomer":
        row += (f" || vs monomer: admission {d.adm.mean()-base.adm.mean():+.3f} CI {ci(d.adm-base.adm)} | M1 {d.m1.mean()-base.m1.mean():+.4f} CI {ci(d.m1-base.m1)}"
                f" | oracle {d.orc.mean()-base.orc.mean():+.4f} CI {ci(d.orc-base.orc)} | PB {d.pb.mean()-base.pb.mean():+.3f} | unseen(n={len(un)}) M1 {d.m1[un].mean()-base.m1[un].mean():+.4f}")
    lines.append(row); print(row)
pd.concat({k: s for k, s in res.items()}, names=["ctx"]).to_csv(ROOT / "data/processed/engines/p1_admission_samples.csv")
