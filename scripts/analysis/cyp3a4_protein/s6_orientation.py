"""Stage 6: per-observation orientation descriptors in the heme frame + hydrogen-bond contacts to the polar anchors,
then class-level summaries and z-rotation nulls used to state falsifiable binding-mode hypotheses."""
import sys, json, pickle, collections
from pathlib import Path
import numpy as np, pandas as pd
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import defs
PK, OUT = Path(sys.argv[1]), Path(sys.argv[2])
rows = pickle.load(open(PK, "rb")); obs = pd.read_csv(OUT / "ligand_subpocket_fractions.csv")
far = obs[obs.min_fe > 15]; defs.GROOVE["center"] = [float(far.cx.mean()), float(far.cy.mean()), float(far.cz.mean())]
idx = {(r["pdb"], r["chain"]): r for r in rows}
rng = np.random.default_rng(1)

# polar atoms of the anchor residues: (residue, atom names) -- donors/acceptors capable of H-bonding a ligand N/O
POLAR = {"Ser119": (119, ["OG"]), "Arg105": (105, ["NE", "NH1", "NH2"]), "Arg106": (106, ["NE", "NH1", "NH2"]),
         "Arg212": (212, ["NE", "NH1", "NH2"]), "Asp214": (214, ["OD1", "OD2"]), "Glu374": (374, ["OE1", "OE2"]),
         "Thr224": (224, ["OG1"]), "Thr309": (309, ["OG1"]), "Arg372": (372, ["NE", "NH1", "NH2"]), "Ala370bb": (370, ["O", "N"]),
         "Ala305bb": (305, ["O"]), "Gly481bb": (481, ["O", "N"])}
HB = 3.5


def ring_plane_azimuth(X, el, k, heme_N_az):
    """ring through donor N k found by BFS on a covalent-radius bond graph (ring size <= 6, must be planar);
    returns the angle between the ring-plane normal and the heme normal, and the offset (0..45 deg) of the ring-plane
    trace in the heme plane from the nearest porphyrin N-Fe-N axis."""
    cov = {"C": .76, "N": .71, "O": .66, "S": 1.05, "F": .57, "CL": 1.02, "BR": 1.2, "P": 1.07}
    rr = np.array([cov.get(e.upper(), .8) for e in el])
    d = np.linalg.norm(X[:, None] - X[None], axis=2)
    A = (d < (rr[:, None] + rr[None] + 0.35)) & (d > 0.1)
    nb = np.where(A[k])[0]
    if len(nb) != 2: return None
    a, b = nb
    prev = {a: None}; q = [a]; depth = {a: 0}
    while q:
        u = q.pop(0)
        if u == b: break
        for v in np.where(A[u])[0]:
            if v == k or v in prev or depth[u] + 1 > 4: continue
            prev[v] = u; depth[v] = depth[u] + 1; q.append(v)
    if b not in prev: return None
    ring = [b]
    while prev[ring[-1]] is not None: ring.append(prev[ring[-1]])
    ring = ring + [k]
    if len(ring) > 6: return None
    P = X[ring]; c = P - P.mean(0); n = np.linalg.svd(c)[2][-1]
    if np.sqrt(((c @ n) ** 2).mean()) > 0.15: return None
    nz = np.degrees(np.arccos(min(1.0, abs(n[2]))))
    tr = np.cross([0, 0, 1.0], n)
    if np.linalg.norm(tr) < 1e-6: return dict(plane_normal_vs_z=float(nz), trace_offset=np.nan)
    psi = np.degrees(np.arctan2(tr[1], tr[0])) % 180
    off = min(min(abs(psi - a_ % 180), 180 - abs(psi - a_ % 180)) for a_ in heme_N_az)
    return dict(plane_normal_vs_z=float(nz), trace_offset=float(off), trace_psi=float(psi))


recs = []
for _, o in obs.iterrows():
    r = idx[(o.pdb, o.chain)]
    l = [l for l in r["ligs"] if l["code"] == o.code and l["seq"] == o.seq and l["lchain"] == o.lchain][0]
    X = l["xyz_f"]; el = l["elems"]
    dF = np.linalg.norm(X, axis=1); k = int(np.argmin(dF))
    cen = X.mean(0)
    az = float(np.degrees(np.arctan2(cen[1], cen[0])))
    rad = float(np.hypot(cen[0], cen[1]))
    elev = float(np.degrees(np.arctan2(cen[2], rad)))
    # farthest atom from donor/closest atom
    far_i = int(np.argmax(np.linalg.norm(X - X[k], axis=1)))
    ax, al = defs.anchor_atoms(r["prot_meta"], r["prot_f"])
    lab_far = defs.assign(X[far_i:far_i + 1], ax, al)[0]
    # planarity of the whole ligand: smallest PCA sd / largest
    c = X - cen; u, s, vt = np.linalg.svd(c, full_matrices=False)
    flat = float(s[2] / s[0]) if len(s) > 2 else np.nan
    plane_n_tilt = float(np.degrees(np.arccos(abs(vt[2][2])))) if len(s) > 2 else np.nan
    long_tilt = float(np.degrees(np.arccos(abs(vt[0][2]))))
    # heme N azimuths
    heme_N_az = [float(np.degrees(np.arctan2(p[1], p[0]))) for p, e in zip(r["heme_f"], r["heme_elem"]) if e.upper() == "N" and np.linalg.norm(p) < 2.6]
    rp = ring_plane_azimuth(X, el, k, heme_N_az) if (o.coordinating and o.donor_kind == "aromN" and len(heme_N_az) == 4) else None
    # H-bond-capable contacts
    P = {}
    meta = r["prot_meta"]; Pxyz = np.asarray(r["prot_f"])
    pol_lig = [i for i, e in enumerate(el) if e.upper() in ("N", "O")]
    hb = {}
    for nm, (rn, ans) in POLAR.items():
        sel = [i for i, m in enumerate(meta) if m[0] == rn and m[2] in ans]
        if sel and pol_lig:
            dd = np.linalg.norm(X[pol_lig][:, None] - Pxyz[sel][None], axis=2).min()
            hb[nm] = bool(dd <= HB)
        else:
            hb[nm] = False
    # vertical extent
    rec = dict(pdb=o.pdb, chain=o.chain, lchain=o.lchain, seq=o.seq, code=o.code, centroid_az=az, centroid_rad=rad, centroid_elev=elev, cen_z=cen[2],
               zmax=float(X[:, 2].max()), zmin=float(X[:, 2].min()), rg2=float(np.sqrt((c ** 2).sum(1).mean())),
               far_atom_subpocket=(defs.ORDER[lab_far] if lab_far >= 0 else "unassigned"), far_atom_dist_from_donor=float(np.linalg.norm(X[far_i] - X[k])),
               flatness=flat, plane_normal_tilt=plane_n_tilt, long_axis_tilt=long_tilt, n_polar=len(pol_lig),
               **{f"hb_{kx}": v for kx, v in hb.items()})
    if rp: rec.update({f"ring_{kx}": v for kx, v in rp.items()})
    recs.append(rec)
O = pd.DataFrame(recs)
full = obs.merge(O, on=["pdb", "chain", "lchain", "seq", "code"])
full.to_csv(OUT / "ligand_orientation_descriptors.csv", index=False)

# --- class summaries ---
def circ(a):
    a = np.radians(np.asarray(a)); C, S = np.cos(a).mean(), np.sin(a).mean()
    R = np.hypot(C, S); n = len(a); Z = n * R ** 2
    return dict(mean_deg=float(np.degrees(np.arctan2(S, C))), R=float(R), rayleigh_p=float(min(1.0, np.exp(np.sqrt(1 + 4 * n + 4 * (n ** 2 - (n * R) ** 2)) - (1 + 2 * n)))) if n > 1 else np.nan, n=n)

out = {}
for scheme, col in [("site_class", "site_class"), ("chem_class", "chem_class")]:
    for k, g in full.groupby(col):
        gl = g.groupby("code").first()  # one per unique ligand (first copy)
        d = dict(n_obs=len(g), n_unique_ligands=int(g.code.nunique()), small_n=bool(g.code.nunique() < 8))
        for c in ["cen_z", "centroid_rad", "long_axis_tilt", "plane_normal_tilt", "rg2", "zmax", "flatness", "far_atom_dist_from_donor", "min_fe"]:
            v = g[c].dropna()
            d[c] = dict(median=float(v.median()), p10=float(v.quantile(.1)), p90=float(v.quantile(.9))) if len(v) else None
        d["centroid_azimuth"] = circ(g.centroid_az)
        d["centroid_azimuth_per_unique_ligand"] = circ(gl.centroid_az)
        d["far_atom_subpocket"] = g.far_atom_subpocket.value_counts().to_dict()
        d["hbond_frac_obs"] = {c[3:]: float(g[c].mean()) for c in g.columns if c.startswith("hb_")}
        d["hbond_frac_unique_ligand"] = {c[3:]: float(gl[c].mean()) for c in g.columns if c.startswith("hb_")}
        if "ring_trace_offset" in g:
            v = g.ring_trace_offset.dropna()
            if len(v): d["ring_trace_offset_deg"] = dict(n=len(v), median=float(v.median()), p10=float(v.quantile(.1)), p90=float(v.quantile(.9)), frac_lt15=float((v < 15).mean()),
                                                      frac_ge30=float((v >= 30).mean()), uniform_expect_lt15=15 / 45)
            v2 = g.ring_plane_normal_vs_z.dropna()
            if len(v2): d["ring_plane_normal_vs_z_deg"] = dict(median=float(v2.median()), p10=float(v2.quantile(.1)), p90=float(v2.quantile(.9)))
        out[f"{scheme}:{k}"] = d
json.dump(out, open(OUT / "orientation_by_class.json", "w"), indent=1)
pd.set_option("display.width", 250)
print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk in ("n_obs", "n_unique_ligands", "cen_z", "long_axis_tilt", "plane_normal_tilt", "centroid_azimuth", "centroid_azimuth_per_unique_ligand", "far_atom_subpocket", "ring_trace_offset_deg", "ring_plane_normal_vs_z_deg", "hbond_frac_unique_ligand")} for k, v in out.items()}, indent=0, default=str)[:12000])
