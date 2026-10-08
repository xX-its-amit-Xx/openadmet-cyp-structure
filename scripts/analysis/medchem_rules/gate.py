"""Part C: the hand-it-the-answer gate. Evaluate every pose-level rule on the TRUE crystal pose.

For each of the 87 validation ligands (one observation = first chain by (chain, seqid); all 110
observations as a sensitivity), build the RDKit mol in coordinate order (reusing
scripts/structure/fragment_transfer._mol_from_3d), express ligand AND the surrounding protein in
the heme frame (Fe origin, z = porphyrin normal flipped away from the thiolate; the frame stored in
p450_atoms.parquet), and evaluate each predicate.

Chance level ("null") for every predicate = the hold rate after a uniformly random rigid rotation of
the crystal ligand about the Fe (protein fixed). That ignores clashes, so it is a GEOMETRIC chance
level, deliberately generous to the rule; sharpness = 1 - null.
"""
from __future__ import annotations
import importlib.util
import json
import sys
import warnings
import numpy as np
import pandas as pd
import gemmi
from rdkit import Chem
from mcr_common import *

warnings.filterwarnings("ignore")
spec = importlib.util.spec_from_file_location("ft", REPO / "scripts/structure/fragment_transfer.py")
ft = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ft)

RNG = np.random.default_rng(20261007)
N_ROT = 100
ANCHORS = {105: ("ARG", ["NE", "NH1", "NH2"]), 106: ("ARG", ["NE", "NH1", "NH2"]),
           119: ("SER", ["OG"]), 212: ("ARG", ["NE", "NH1", "NH2"]), 224: ("THR", ["OG1"]),
           372: ("ARG", ["NE", "NH1", "NH2"]), 374: ("GLU", ["OE1", "OE2"])}
PHE_ROOF = [57, 108, 213, 215, 219, 220, 241, 304]
SOM_WIN = (3.0, 6.5)


def frame_of(r):
    fe = np.frombuffer(r.fe, np.float32).astype(float)
    n = np.frombuffer(r.normal, np.float32).astype(float)
    x = np.frombuffer(r.xaxis, np.float32).astype(float)
    y = np.cross(n, x)
    return fe, np.stack([x, y, n])


def to_frame(xyz, fe, R):
    return (np.asarray(xyz) - fe) @ R.T


def load_protein(pdb, fe, R):
    st = gemmi.read_structure(str(REPO / f"data/reference/rcsb/{pdb}.cif"))
    st.setup_entities()
    best = {}
    for ch in st[0]:
        for res in ch:
            if res.het_flag == "H" or res.name in ("HEM", "HOH"):
                continue
            pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in res])
            if len(pts) == 0:
                continue
            d = np.linalg.norm(pts - fe, axis=1).min()
            k = res.seqid.num
            if d < 30 and (k not in best or d < best[k][0]):
                best[k] = (d, res)
    prot = {}
    for k, (_, res) in best.items():
        prot[k] = (res.name, {a.name: to_frame([a.pos.x, a.pos.y, a.pos.z], fe, R) for a in res})
    return prot


def ring_geom(pts):
    c = pts.mean(0)
    u, s, vt = np.linalg.svd(pts - c)
    return c, vt[-1]


def angle(a, b):
    c = abs(np.dot(a, b)) / (np.linalg.norm(a) * np.linalg.norm(b))
    return np.degrees(np.arccos(np.clip(c, -1, 1)))


def prep(mol, elems):
    """static per-ligand 2D facts keyed to coordinate indices"""
    c = {}
    don = [d for d in coordinating_atoms(mol, top_k=3) if d.aromatic]
    c["donor"] = don[0].atom_idx if don else None
    if don:
        a = mol.GetAtomWithIdx(c["donor"])
        ri = mol.GetRingInfo()
        rings = [set(r) for r in ri.AtomRings() if c["donor"] in r]
        ring = min(rings, key=len) if rings else set()
        c["donor_ring"] = sorted(ring)
        sub = 0
        for nb in a.GetNeighbors():
            for nn in nb.GetNeighbors():
                if nn.GetIdx() != c["donor"] and nn.GetIdx() not in ring:
                    sub += 1
        c["alpha_subst"] = sub
    tiers = som_tiers(mol)
    c["som_sites"] = [i for i, t in tiers.items() if t <= 3 and i != c["donor"]]
    c["som_t1"] = [i for i, t in tiers.items() if t == 1 and i != c["donor"]]
    c["carbon_tier_le3"] = {i for i, t in tiers.items() if t <= 3 and mol.GetAtomWithIdx(i).GetSymbol() == "C"}
    c["carbons"] = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "C"]
    ri = mol.GetRingInfo()
    c["arom_rings"] = [list(r) for r in ri.AtomRings()
                       if len(r) in (5, 6) and all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in r)]
    c["polar"] = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() in ("N", "O")]
    amine = {m[0] for m in mol.GetSubstructMatches(BASIC_AMINE)}
    c["basic_N"] = sorted(amine)
    acid = set()
    for p in ACID:
        for m in mol.GetSubstructMatches(p):
            acid.update(m)
    c["acid_atoms"] = sorted(acid)
    mb = []
    for k in STRICT_MBI:
        for m in mol.GetSubstructMatches(MBI[k]):
            mb.extend(m)
    c["mbi_atoms"] = sorted(set(mb))
    c["steroid_atoms"] = sorted({i for m in mol.GetSubstructMatches(STEROID_ANY) for i in m})
    return c


def rules(c, xyz, prot):
    """Return dict rule -> True/False/None (None = not applicable to this ligand)."""
    out = {}
    d = np.linalg.norm(xyz, axis=1)
    z = xyz[:, 2]
    D = c["donor"]
    if D is not None:
        out["G01_donor_N_at_Fe_1.9-2.6"] = bool(1.9 <= d[D] <= 2.6)
        out["G02_donor_is_nearest_atom_to_Fe"] = bool(np.argmin(d) == D and d[D] <= 2.6)
        out["G03_donor_axial_<=25deg_of_normal"] = bool(angle(xyz[D], np.array([0, 0, 1.0])) <= 25) if d[D] > 0.5 else False
        ring = c["donor_ring"]
        cen = xyz[ring].mean(0) if ring else None
        if cen is not None and d[D] > 0.5:
            v1 = -xyz[D]            # N -> Fe
            v2 = cen - xyz[D]       # N -> ring centroid
            ang = np.degrees(np.arccos(np.clip(v1 @ v2 / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-9), -1, 1)))
            out["G04_lone_pair_Fe-N-centroid_>=150deg"] = bool(ang >= 150)
            cc, nrm = ring_geom(xyz[ring])
            out["G05_donor_ring_plane_contains_normal(>=60deg)"] = bool(angle(nrm, np.array([0, 0, 1.0])) >= 60)
        else:
            out["G04_lone_pair_Fe-N-centroid_>=150deg"] = None
            out["G05_donor_ring_plane_contains_normal(>=60deg)"] = None
    else:
        for k in ("G01_donor_N_at_Fe_1.9-2.6", "G02_donor_is_nearest_atom_to_Fe", "G03_donor_axial_<=25deg_of_normal",
                  "G04_lone_pair_Fe-N-centroid_>=150deg", "G05_donor_ring_plane_contains_normal(>=60deg)"):
            out[k] = None
    out["G07_>=95pct_atoms_on_distal_face(z>-1)"] = bool((z > -1.0).mean() >= 0.95)
    # SOM
    s = c["som_sites"]
    out["G08_labile_site_within_3-6.5A_of_Fe"] = bool(((d[s] >= SOM_WIN[0]) & (d[s] <= SOM_WIN[1])).any()) if s else None
    s1 = c["som_t1"]
    out["G08b_dealkylation_site_within_3-6.5A"] = bool(((d[s1] >= SOM_WIN[0]) & (d[s1] <= SOM_WIN[1])).any()) if s1 else None
    cs = [i for i in c["carbons"]]
    if cs and c["carbon_tier_le3"]:
        # nearest carbon that is not directly the donor's neighbour
        nearest = cs[int(np.argmin(d[cs]))]
        out["G09_Fe-nearest_carbon_is_labile_site"] = bool(nearest in c["carbon_tier_le3"])
    else:
        out["G09_Fe-nearest_carbon_is_labile_site"] = None
    # shape
    cen = xyz - xyz.mean(0)
    ax = np.linalg.svd(cen)[2][0]
    out["G10_long_axis_within_60deg_of_normal"] = bool(angle(ax, np.array([0, 0, 1.0])) <= 60) if len(xyz) >= 8 else None
    out["G11_dmax_from_Fe_<=16A"] = bool(d.max() <= 16.0)
    # ionisable groups
    ion = c["basic_N"] + c["acid_atoms"]
    if ion:
        out["G12_ionisable_group_farther_from_Fe_than_centroid"] = bool(d[ion].mean() > d.mean())
    else:
        out["G12_ionisable_group_farther_from_Fe_than_centroid"] = None
    # aromatic flat over heme
    if c["arom_rings"]:
        ok = False
        for r in c["arom_rings"]:
            cc, nrm = ring_geom(xyz[r])
            if angle(nrm, np.array([0, 0, 1.0])) <= 30 and 3.0 <= cc[2] <= 6.5 and np.hypot(cc[0], cc[1]) <= 4.0:
                ok = True
        out["G16_aromatic_ring_stacked_flat_over_heme"] = ok
    else:
        out["G16_aromatic_ring_stacked_flat_over_heme"] = None
    m = c["mbi_atoms"]
    out["G17_MBI_motif_within_6.5A_of_Fe"] = bool((d[m] <= 6.5).any()) if m else None
    st = c["steroid_atoms"]
    out["G19_steroid_C6region_within_6.5A"] = bool((d[st] <= 6.5).any()) if st else None
    # protein rules
    if prot is not None:
        pol = c["polar"]
        any_hb = False
        per = {}
        for k, (rn, names) in ANCHORS.items():
            h = False
            if k in prot and prot[k][0] == rn:
                for nm in names:
                    if nm in prot[k][1] and pol:
                        if (np.linalg.norm(xyz[pol] - prot[k][1][nm], axis=1) <= 3.5).any():
                            h = True
            per[k] = h
            any_hb |= h
        out["G15_Hbond_to_any_anchor(S119,R105,R106,R212,T224,R372,E374)"] = bool(any_hb)
        out["G15a_Hbond_Ser119"] = per[119]
        out["G15b_Hbond_Arg212"] = per[212]
        out["G15c_Hbond_Thr224"] = per[224]
        out["G15d_Hbond_Arg105/106"] = bool(per[105] or per[106])
        out["G15e_Hbond_Glu374/Arg372"] = bool(per[374] or per[372])
        # Phe stacking
        def stack(ks):
            for k in ks:
                if k not in prot or prot[k][0] != "PHE":
                    continue
                a = prot[k][1]
                if not all(n in a for n in ("CG", "CD1", "CD2", "CE1", "CE2", "CZ")):
                    continue
                pc, pn = ring_geom(np.array([a[n] for n in ("CG", "CD1", "CD2", "CE1", "CE2", "CZ")]))
                for r in c["arom_rings"]:
                    lc, ln = ring_geom(xyz[r])
                    dist = np.linalg.norm(lc - pc)
                    ang = angle(ln, pn)
                    if (3.3 <= dist <= 4.8 and ang <= 30) or (dist <= 5.6 and ang >= 60):
                        return True
            return False
        if c["arom_rings"]:
            out["G13_aromatic_ring_pi_contact_with_Phe_roof(57,108,213,215,219,220,241,304)"] = stack(PHE_ROOF)
            out["G14_aromatic_ring_pi_contact_Phe304"] = stack([304])
            out["G14b_control_pi_contact_any_Phe_within_30A"] = stack([k for k, v in prot.items() if v[0] == "PHE"])
        else:
            out["G13_aromatic_ring_pi_contact_with_Phe_roof(57,108,213,215,219,220,241,304)"] = None
            out["G14_aromatic_ring_pi_contact_Phe304"] = None
            out["G14b_control_pi_contact_any_Phe_within_30A"] = None
        # control: H-bond to ANY side-chain polar atom (not anchor) within 30 A
    return out


def rand_rot():
    q = RNG.normal(size=4)
    q /= np.linalg.norm(q)
    a, b, cc, dd = q
    return np.array([[a*a+b*b-cc*cc-dd*dd, 2*(b*cc-a*dd), 2*(b*dd+a*cc)],
                     [2*(b*cc+a*dd), a*a-b*b+cc*cc-dd*dd, 2*(cc*dd-a*b)],
                     [2*(b*dd-a*cc), 2*(cc*dd+a*b), a*a-b*b-cc*cc+dd*dd]])


def main():
    strata = pd.read_csv(OUT / "ligand_strata.csv")
    strata = strata[strata.set == "val"].set_index("id")
    atoms = pd.read_parquet(REPO / "data/processed/p450_universe/p450_atoms.parquet")
    cof = pd.read_csv(REPO / "data/processed/p450_universe/p450_cofold_set.csv")
    smi_cof = dict(zip(cof["id"], cof["smiles"]))
    rows, nullrows, build = [], [], {"ok": 0, "fail": {}}
    prot_cache = {}
    for lid, srow in strata.iterrows():
        sub = atoms[(atoms.pdb == srow.pdb) & (atoms.lig == lid)].sort_values(["chain", "seqid"])
        for oi, r in enumerate(sub.itertuples()):
            xyz_raw = np.frombuffer(r.xyz, np.float32).reshape(-1, 3).astype(float)
            elems = [e for e in r.elems.split(",") if e]
            fe, R = frame_of(r)
            mol = None
            for smi in (srow.smiles, smi_cof.get(lid)):
                if smi:
                    mol, why = ft._mol_from_3d(xyz_raw, elems, smi)
                    if mol is not None:
                        break
            if mol is None:
                build["fail"][why] = build["fail"].get(why, 0) + 1
                continue
            build["ok"] += 1
            xyz = to_frame(xyz_raw, fe, R)
            key = (srow.pdb, r.chain)
            if srow.pdb not in prot_cache:
                try:
                    prot_cache[srow.pdb] = load_protein(srow.pdb, fe, R)
                except Exception as e:
                    prot_cache[srow.pdb] = None
            prot = prot_cache[srow.pdb] if oi == 0 or True else None
            c = prep(mol, elems)
            res = rules(c, xyz, prot)
            # numbering sanity
            ok119 = bool(prot and 119 in prot and prot[119][0] == "SER")
            for k, v in res.items():
                rows.append(dict(id=lid, pdb=srow.pdb, obs=oi, chain=r.chain, stratum=srow.stratum,
                                 crystal_cls=srow.crystal_cls, rule=k, holds=v, primary=(oi == 0),
                                 num_ok=ok119, alpha_subst=c.get("alpha_subst", np.nan)))
            if oi == 0:
                cen0 = xyz.mean(0)
                for _ in range(N_ROT):
                    Rr = rand_rot()
                    # (a) ORIENTATION null: rotate about the ligand centroid (centroid stays where the crystal put it)
                    rn = rules(c, (xyz - cen0) @ Rr.T + cen0, prot)
                    for k, v in rn.items():
                        if v is not None:
                            nullrows.append((lid, k, "cen", bool(v)))
                    # (b) Fe null: rotate about the iron (preserves every Fe distance)
                    rn = rules(c, xyz @ Rr.T, prot)
                    for k, v in rn.items():
                        if v is not None:
                            nullrows.append((lid, k, "fe", bool(v)))
    df = pd.DataFrame(rows)
    nl = pd.DataFrame(nullrows, columns=["id", "rule", "kind", "holds"])
    df.to_csv(OUT / "gate_per_ligand_rule.csv", index=False)
    nl_lig = nl.groupby(["id", "rule", "kind"]).holds.mean().unstack("kind").reset_index().rename(columns={"cen": "null_p", "fe": "null_fe"})
    nl_lig.to_csv(OUT / "gate_null_per_ligand.csv", index=False)
    json.dump(build, open(OUT / "gate_build.json", "w"), indent=1)
    print(build)
    return df, nl_lig


if __name__ == "__main__":
    main()
