"""Stage 4: pooled subpocket map (machine-readable) + ligand occupancy per subpocket and per class."""
import sys, json, pickle, collections
from pathlib import Path
import numpy as np, pandas as pd
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import defs
PK, OUT = Path(sys.argv[1]), Path(sys.argv[2])
rows = pickle.load(open(PK, "rb")); res = pickle.load(open(str(PK).replace("parsed", "sp_results"), "rb"))
obs = pd.read_csv(OUT / "ligand_observations.csv")
far = obs[obs.min_fe > 15]; defs.GROOVE["center"] = [float(far.cx.mean()), float(far.cy.mean()), float(far.cz.mean())]
idx = {(r["pdb"], r["chain"]): r for r in rows}
OCC_MIN_ATOMS, OCC_MIN_FRAC = 2, 0.10   # fixed a priori

# ---- 1. map ----
smap = dict(frame="heme frame of cypstruct.xengine.heme_frame: Fe at origin, z = porphyrin normal flipped away from Cys442 thiolate, x toward mean propionate-O direction (in-plane), y = z cross x; Angstrom",
            numbering="UniProt P08684 (== axial Cys442 numbering; offset 0 in all 142 chains)",
            method=dict(grid=f"{0.75} A cubic grid, box x,y +-24, z -9..30 around Fe; protein+heme heavy atoms only (no ligand, no water, no other chains)",
                        probe_accessible="grid point is a probe-centre if distance to nearest atom surface >= 1.4 A (vdW C1.70 N1.55 O1.52 S1.80 Fe1.40)",
                        buried="probe-centre is 'buried' if >=70% of 24 Fibonacci rays hit protein within 14 A (step 1.5 A); the cavity = 26-connected component of buried probe-centres containing the point nearest (0,0,4)",
                        vol_probe="N probe-centre points x 0.75^3 (a LOWER bound on the ligand-accessible volume: centres only)",
                        vol_ses="SES-like: grid points outside vdW within 1.4 A of any cavity probe-centre. Includes channel leakage; overstates the closed pocket (total median ~2,700 A3 vs ~1,000 A3 probe-centre). Use for relative comparisons only. Meaningless for surface_groove_P1",
                        assignment=f"iron_site = cylinder r<={defs.IRON_CYL['r']}, {defs.IRON_CYL['zlo']}<=z<={defs.IRON_CYL['zhi']}; surface_groove_P1 = sphere r={defs.GROOVE['r']} around {np.round(defs.GROOVE['center'],2).tolist()} (accessible points with >=40% buriedness); everything else = Voronoi on side-chain atoms of the seed residues (nearest anchor atom within {defs.ASSIGN_CUT} A), else unassigned",
                        statistics="per-chain values, chains with >=80% of the subpocket's seed residues modelled; pooled across 142 chains from 122 entries (not independent: many chains share an entry and series)"),
            subpockets={})
pool = collections.defaultdict(list)
for o in res:
    for n, p in o["pts"].items():
        if o["comp"][n] >= 0.8: pool[n].append(p)
for n in defs.ORDER:
    ch = [o for o in res if n in o["sp"] and o["sp"][n]["n"] > 0 and o["comp"][n] >= 0.8]
    d = dict(description=defs.SUBPOCKETS[n][1], seed_residues=defs.SUBPOCKETS[n][0], n_chains=len(ch))
    if ch:
        cen = np.array([o["sp"][n]["cen"] for o in ch])
        vp = np.array([o["sp"][n]["vol_probe"] for o in ch]); vs = np.array([o["sp"][n]["vol_ses"] for o in ch])
        P = np.vstack(pool[n]); C = np.cov(P.T); w, v = np.linalg.eigh(C); o_ = np.argsort(-w)
        lin = collections.Counter()
        for o in ch:
            for r_ in o["sp"][n]["lining"]: lin[r_] += 1
        rn = {m[0]: m[1] for m in rows[0]["prot_meta"]}
        for r in rows[:30]:
            for m in r["prot_meta"]: rn.setdefault(m[0], m[1])
        d.update(centroid_median=np.median(cen, 0).round(2).tolist(), centroid_iqr=[np.percentile(cen, 25, 0).round(2).tolist(), np.percentile(cen, 75, 0).round(2).tolist()],
                 extent_p5=np.percentile(P, 5, 0).round(2).tolist(), extent_p95=np.percentile(P, 95, 0).round(2).tolist(),
                 pca_sd=np.sqrt(w[o_]).round(2).tolist(), pca_axes=v[:, o_].T.round(3).tolist(),
                 volume_probe_centre_A3=dict(median=float(np.median(vp)), q1=float(np.percentile(vp, 25)), q3=float(np.percentile(vp, 75)), n=len(vp)),
                 volume_ses_like_A3=dict(median=float(np.median(vs)), q1=float(np.percentile(vs, 25)), q3=float(np.percentile(vs, 75))),
                 lining_residues_ge50pct=[f"{rn.get(k,'?')}{k}" for k, c in sorted(lin.items()) if c / len(ch) >= 0.5],
                 lining_residue_freq={f"{rn.get(k,'?')}{k}": round(c / len(ch), 2) for k, c in sorted(lin.items()) if c / len(ch) >= 0.2})
    smap["subpockets"][n] = d
# ---- 2. ligand atoms -> subpocket ----
recs = []
for _, o in obs.iterrows():
    r = idx[(o.pdb, o.chain)]
    l = [l for l in r["ligs"] if l["code"] == o.code and l["seq"] == o.seq and l["lchain"] == o.lchain][0]
    ax, al = defs.anchor_atoms(r["prot_meta"], r["prot_f"])
    lab = defs.assign(l["xyz_f"], ax, al)
    cnt = np.array([(lab == k).sum() for k in range(len(defs.ORDER))]); un = int((lab < 0).sum()); n = len(lab)
    z = l["xyz_f"][:, 2]
    # contact occupancy (not a partition): ligand atoms within 4.0 A of ANY heavy atom of the seed residues
    ct = {}
    Pm = np.asarray(r["prot_f"]); resarr = np.array([m[0] for m in r["prot_meta"]])
    X = l["xyz_f"]
    for k, nm in enumerate(defs.ORDER):
        if nm == "iron_site":
            ct[nm] = int(((np.hypot(X[:, 0], X[:, 1]) <= defs.IRON_CYL["r"]) & (X[:, 2] >= defs.IRON_CYL["zlo"]) & (X[:, 2] <= defs.IRON_CYL["zhi"])).sum())
        elif nm == "surface_groove_P1":
            ct[nm] = int((np.linalg.norm(X - np.array(defs.GROOVE["center"]), axis=1) <= defs.GROOVE["r"]).sum())
        else:
            m_ = np.isin(resarr, defs.SUBPOCKETS[nm][0])
            ct[nm] = int((np.linalg.norm(X[:, None] - Pm[m_][None], axis=2).min(1) < 4.0).sum()) if m_.any() else 0
    rec = dict(pdb=o.pdb, chain=o.chain, lchain=o.lchain, seq=o.seq, code=o.code, n_heavy=n, unassigned=un / n)
    for k, nm in enumerate(defs.ORDER):
        rec[f"f_{nm}"] = cnt[k] / n; rec[f"occ_{nm}"] = bool(cnt[k] >= OCC_MIN_ATOMS and cnt[k] / n >= OCC_MIN_FRAC)
    for nm in defs.ORDER: rec[f'ct_{nm}'] = ct[nm] > 0
    rec.update(slab_lt5=(z < 5).mean(), slab_5_9=((z >= 5) & (z < 9)).mean(), slab_9_14=((z >= 9) & (z < 14)).mean(), slab_ge14=(z >= 14).mean())
    recs.append(rec)
lf = pd.DataFrame(recs)
full = obs.merge(lf.drop(columns=["n_heavy"]), on=["pdb", "chain", "lchain", "seq", "code"])
full.to_csv(OUT / "ligand_subpocket_fractions.csv", index=False)
json.dump(smap, open(OUT / "subpocket_map.json", "w"), indent=1)
# ---- 3. class tables ----
fc = [f"f_{n}" for n in defs.ORDER] + ["unassigned", "slab_lt5", "slab_5_9", "slab_9_14", "slab_ge14"]
oc = [f"occ_{n}" for n in defs.ORDER] + [f"ct_{n}" for n in defs.ORDER]
out = []
def summarise(df, keycol, label):
    for k, g in df.groupby(keycol):
        n_lig = g.code.nunique(); n_ent = g.pdb.nunique()
        # per-unique-ligand mean first, to stop one series dominating
        pl = g.groupby("code")[fc + oc].mean()
        row = dict(scheme=label, cls=k, n_obs=len(g), n_unique_ligands=n_lig, n_entries=n_ent, small_n=n_lig < 8)
        for c in fc: row["mean_" + c] = g[c].mean(); row["lig_weighted_" + c] = pl[c].mean()
        for c in oc: row["frac_obs_" + c] = g[c].mean(); row["frac_lig_" + c] = pl[c].mean()
        out.append(row)
summarise(full, "site_class", "coordination_site")
summarise(full, "chem_class", "chemotype")
full["combo"] = full.site_class + " | " + full.chem_class
summarise(full, "combo", "site x chemotype")
pd.DataFrame(out).to_csv(OUT / "occupancy_by_class.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 50)
t = pd.DataFrame(out)
for sch in ["coordination_site", "chemotype"]:
    s = t[t.scheme == sch]
    print(sch); print(s[["cls", "n_obs", "n_unique_ligands", "n_entries"] + [f"mean_f_{n}" for n in defs.ORDER] + ["mean_unassigned"]].round(2).to_string(index=False))
    print(s[["cls"] + [f"frac_lig_ct_{n}" for n in defs.ORDER]].round(2).to_string(index=False))
