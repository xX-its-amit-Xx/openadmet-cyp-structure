"""Stage 3: per-chain cavity + subpocket assignment (volume, centroid, extent, lining), and ligand-atom
occupancy per subpocket. Multiprocessing. Writes subpocket_per_chain.csv, subpocket_points.npz (pooled, thinned),
subpocket_lining.json (per chain residue sets) and ligand_subpocket_fractions.csv."""
import sys, os, json, pickle
from pathlib import Path
import numpy as np, pandas as pd
from multiprocessing import Pool
from scipy.spatial import cKDTree
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import geom, defs
PK, OUT = Path(sys.argv[1]), Path(sys.argv[2])
rows = pickle.load(open(PK, "rb"))
obs = pd.read_csv(OUT / "ligand_observations.csv")
V1 = geom.SP ** 3
far = obs[obs.min_fe > 15]
GC = [float(far.cx.mean()), float(far.cy.mean()), float(far.cz.mean())]
defs.GROOVE['center'] = GC
print('groove centre', GC, len(far))

def work(i):
    r = rows[i]
    c = geom.cavity(r, buried_frac=0.70, groove_center=GC, groove_r=defs.GROOVE['r'])
    ax, al = defs.anchor_atoms(r["prot_meta"], r["prot_f"])
    # anchor completeness
    have = {m[0] for m in r["prot_meta"]}
    comp = {n: (np.mean([x in have for x in defs.SUBPOCKETS[n][0]]) if defs.SUBPOCKETS[n][0] else 1.0) for n in defs.ORDER}
    out = dict(i=i, pdb=r["pdb"], chain=r["chain"], total_vol_probe=len(c["points"]) * V1 if c else np.nan,
               total_vol_ses=len(c["ses"]) * V1 if c else np.nan, comp=comp, sp={}, pts={})
    if c is None or len(c["points"]) == 0: return out
    main = c["points"]
    gro = c["groove"] if c["groove"] is not None else np.zeros((0, 3))
    key = lambda A: set(map(tuple, np.round(A / geom.SP).astype(int)))
    kk = key(main); extra = np.array([g for g in gro if tuple(np.round(g / geom.SP).astype(int)) not in kk]).reshape(-1, 3)
    allp = np.vstack([main, extra]); c = dict(c); c["points"] = allp
    lab = defs.assign(allp, ax, al)
    # SES-like points inherit label from nearest probe-center point (main component only)
    t = cKDTree(allp); _, j = t.query(c["ses"]); slab = lab[j]
    P = np.asarray(r["prot_f"]); tree = cKDTree(P)
    meta = r["prot_meta"]
    for k, n in enumerate(defs.ORDER):
        m = lab == k; ms = slab == k
        if m.sum() == 0:
            out["sp"][n] = dict(n=0, vol_probe=0.0, vol_ses=0.0); continue
        pts = c["points"][m]
        # lining residues: heavy atoms within 4.5 A of subpocket probe centres
        idx = set()
        for lst in tree.query_ball_point(pts, 4.5): idx.update(lst)
        resl = sorted({meta[q][0] for q in idx})
        out["sp"][n] = dict(n=int(m.sum()), vol_probe=float(m.sum() * V1), vol_ses=float(ms.sum() * V1),
                            cen=pts.mean(0).tolist(), sd=pts.std(0).tolist(), mn=pts.min(0).tolist(), mx=pts.max(0).tolist(),
                            lining=resl)
        out["pts"][n] = pts.astype(np.float32)
    out["unassigned_probe"] = float((lab < 0).sum() * V1)
    return out

if __name__ == "__main__":
    with Pool(20) as p:
        res = p.map(work, range(len(rows)), chunksize=1)
    pickle.dump(res, open(str(PK).replace("parsed", "sp_results"), "wb"))
    # per-chain table
    recs = []
    for o in res:
        for n in defs.ORDER:
            s = o["sp"].get(n, dict(n=0, vol_probe=np.nan, vol_ses=np.nan))
            recs.append(dict(pdb=o["pdb"], chain=o["chain"], subpocket=n, vol_probe=s.get("vol_probe"), vol_ses=s.get("vol_ses"),
                             anchors_complete=o["comp"][n], **({f"c{a}": v for a, v in zip("xyz", s["cen"])} if "cen" in s else {})))
    pd.DataFrame(recs).to_csv(OUT / "subpocket_per_chain.csv", index=False)
    print("done", len(res), np.nanmedian([o["total_vol_probe"] for o in res]), np.nanmedian([o["total_vol_ses"] for o in res]))
