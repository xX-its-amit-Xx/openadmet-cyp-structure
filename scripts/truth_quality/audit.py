"""Truth-quality audit (PREREG_truth_quality.md). python scripts/truth_quality/audit.py"""
import sys, json, numpy as np, pandas as pd, gemmi
from pathlib import Path
from scipy.stats import spearmanr
ROOT = Path(__file__).resolve().parents[2]
val = pd.read_csv(ROOT / "data/processed/validation_ligands.csv")
sc = pd.read_csv(ROOT / "data/processed/poses_scored_val87b.csv"); sc = sc[sc.arm == "unsteered"]
sel = json.load(open(ROOT / "data/processed/consensus_selector_val87b_unsteered.json"))["per_ligand"]
rows = []
for _, r in val.iterrows():
    L, pdb = r.id, r.pdb.upper()
    st = gemmi.read_structure(str(ROOT / f"data/reference/rcsb/{pdb}.cif")); st.setup_entities(); m = st[0]
    ns = gemmi.NeighborSearch(m, st.cell, 7).populate()
    best = None
    for ch in m:
        for res in ch:
            if res.name.strip().upper() != L: continue
            lig = [a for a in res if a.element.name != "H"]
            if not lig: continue
            near = set()
            for a in lig:
                for mk in ns.find_atoms(a.pos, "\0", radius=6.0):
                    cra = mk.to_cra(m)
                    if cra.residue.name != res.name or cra.residue.seqid != res.seqid:
                        if cra.residue.het_flag != "H": near.add((cra.chain.name, str(cra.residue.seqid), cra.atom.name, cra.atom.b_iso))
            pb = np.mean([x[3] for x in near]) if near else np.nan
            rec = dict(ligand=L, pdb=pdb, chain=ch.name, relB=np.mean([a.b_iso for a in lig]) / pb, ligB=np.mean([a.b_iso for a in lig]), protB=pb,
                       min_occ=min(a.occ for a in lig), altloc=any(a.altloc != "\0" for a in lig), n_heavy=len(lig))
            if best is None or rec["relB"] < best["relB"]: best = rec
    if best is None: continue
    try: best["resolution"] = float(st.resolution)
    except Exception: best["resolution"] = np.nan
    s = sc[sc.ligand == L].lddt_pli
    best.update(oracle=s.max(), mean=s.mean(), cls=r.cls)
    ms = sel[L]["medoid_sample"]; v = sc[(sc.ligand == L) & (sc["sample"].astype(str) == ms)].lddt_pli
    best["medoid_gain"] = (v.iloc[0] - s.mean()) if len(v) else np.nan
    rows.append(best)
d = pd.DataFrame(rows); d.to_csv(ROOT / "data/processed/truth_quality_audit.csv", index=False)
print(len(d), "ligands;", "altloc", int(d.altloc.sum()), "occ<1", int((d.min_occ < 1).sum()), "median relB", round(d.relB.median(), 2), "median res", d.resolution.median())
for o in ("oracle", "mean", "medoid_gain"):
    x = d.dropna(subset=["relB", o]); r = spearmanr(x.relB, x[o]); print(f"spearman relB vs {o}: {r.correlation:+.3f} p={r.pvalue:.4f} (n={len(x)})")
# partial spearman controlling for n_heavy (rank residuals)
from scipy.stats import rankdata
def resid(a, b):
    a, b = rankdata(a), rankdata(b); k = np.polyfit(b, a, 1); return a - np.polyval(k, b)
x = d.dropna(subset=["relB", "oracle"]); pr = spearmanr(resid(x.relB, x.n_heavy), resid(x.oracle, x.n_heavy)); print(f"partial (n_heavy) relB vs oracle: {pr.correlation:+.3f} p={pr.pvalue:.4f}")
d["tert"] = pd.qcut(d.relB, 3, labels=["well", "mid", "poor"]); print(d.groupby("tert", observed=True)[["oracle", "mean", "medoid_gain", "relB", "resolution"]].mean().round(3))
g = d[d.tert == "well"].oracle.values; w = d[d.tert == "poor"].oracle.values
rng = np.random.default_rng(1); bs = [rng.choice(g, len(g)).mean() - rng.choice(w, len(w)).mean() for _ in range(20000)]
print(f"oracle well - poor: {g.mean()-w.mean():+.3f} CI {np.round(np.percentile(bs,[2.5,97.5]),3)}")
print(d.groupby("cls")[["relB", "oracle"]].mean().round(3))
