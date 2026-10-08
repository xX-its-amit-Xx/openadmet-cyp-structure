"""Stage 7: falsifiable binding-mode hypotheses with crystal support, null rates, series-robustness, and the
crystal-form / era confound check on the conformational states."""
import sys, json, collections, glob
from pathlib import Path
import numpy as np, pandas as pd, gemmi
from scipy.stats import binomtest
from rdkit import Chem, DataStructs, RDLogger
RDLogger.DisableLog('rdApp.*')
from rdkit.Chem import AllChem
from rdkit.ML.Cluster import Butina
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[3]
OUT = Path(sys.argv[1])
D = pd.read_csv(OUT / "ligand_orientation_descriptors.csv")
smi = json.load(open(ROOT / "data/reference/ligand_smiles.json"))
smi.update({"TPF": "OC(Cn1cncn1)(Cn1cncn1)c1ccc(F)cc1F", "PMF": "O=S(=O)(F)Cc1ccccc1",
            "G0Y": "CC(C)(C)OC(=O)NC(Cc1ccccc1)CSC(Cc1ccccc1)C(=O)NCCc1cccnc1",
            "G1D": "CC(C)(C)OC(=O)NC(Cc1ccccc1)CNC(Cc1ccccc1)C(=O)NCCc1cccnc1"})

# ---- chemical series: Butina on Morgan2 Tanimoto distance 0.6 ----
codes = sorted(D.code.unique())
fps = [AllChem.GetMorganFingerprintAsBitVect(Chem.MolFromSmiles(smi[c]), 2, 2048) for c in codes]
dist = []
for i in range(1, len(fps)):
    s = DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i]); dist.extend([1 - x for x in s])
cl = Butina.ClusterData(dist, len(fps), 0.6, isDistData=True)
series = {}
for ci, members in enumerate(cl):
    for m in members: series[codes[m]] = ci
D["series"] = D.code.map(series)
# representative copy per ligand code per site class: best resolution
rep = D.sort_values("res").groupby(["code", "site_class"], as_index=False).first()
print("unique ligands", D.code.nunique(), "series", len(cl))
classes = {
    "coord_azole_pyridine": rep[rep.site_class == "coord_azole_pyridine"],
    "noncoord_typeI": rep[rep.site_class == "noncoord_typeI"],
    "peptidomimetic_macrocycle(coordinating)": rep[(rep.site_class == "coord_azole_pyridine") & (rep.chem_class == "peptidomimetic_macrocycle")],
    "planar_polyaromatic": rep[(rep.chem_class == "planar_polyaromatic") & (rep.site_class != "peripheral_site")],
    "charged_ionisable": rep[(rep.chem_class == "charged_ionisable") & (rep.site_class != "peripheral_site")],
    "steroid/peripheral": rep[rep.site_class == "peripheral_site"],
}
iso_tilt = lambda t: 1 - np.cos(np.radians(t))   # isotropic P(axis angle to z <= t)
H = []


def add(cls, hid, text, mask_fn, null, status_hint, falsify, note=""):
    g = classes[cls]; ok = mask_fn(g)
    n, k = len(g), int(ok.sum())
    bt = binomtest(k, n, null) if n else None
    # series robustness: drop each series, recompute support fraction
    fr = []
    for s in g.series.unique():
        gg = g[g.series != s]; fr.append(mask_fn(gg).mean() if len(gg) else np.nan)
    ser_sup = g.assign(_ok=ok.values).groupby('series')._ok.mean()
    H.append(dict(id=hid, series_supported=int((ser_sup >= 0.5).sum()), series_total=int(len(ser_sup)), cls=cls, statement=text, n_support=k, n_total=n, frac=round(k / n, 3) if n else None, null_rate=null,
                  binom_p=float(bt.pvalue) if bt else None, n_series=int(g.series.nunique()), min_frac_dropping_one_series=round(float(np.nanmin(fr)), 3) if fr else None,
                  status=status_hint, falsification=falsify, note=note))


A = "coord_azole_pyridine"
add(A, "A1", "The coordinating aromatic N lies 1.90-2.45 A from Fe (re-derivation of CLAIM B).", lambda g: (g.min_fe >= 1.9) & (g.min_fe <= 2.45), 0.0,
    "ESTABLISHED (re-derivation)", "A held-out azole/pyridine ligand with Fe-N > 2.6 A while the crystal is a Type II spectrum.",
    "null set to 0 only so the p is not misread; this is a definition-level fact already in FINDING B/019")
add(A, "A2", "The ligand centroid lies on the propionate side of the heme: azimuth of its centroid within +-45 deg of heme-frame +x.",
    lambda g: np.abs(((g.centroid_az + 180) % 360) - 180) <= 45, 0.25, "ESTABLISHED",
    "Fraction of held-out azole/pyridine crystals with |centroid azimuth| <= 45 deg falls below 0.80 (binomial lower bound), or any with centroid azimuth in [135,225] deg.",
    "null = uniform rotation about the heme normal. LIKELY ALREADY SATISFIED by co-folded poses (they sit in the same cavity) -> not expected to discriminate poses (cf. FINDING 010)")
add(A, "A3", "The coordinating ring plane is NOT eclipsed with the porphyrin N-Fe-N axes: its trace in the heme plane is >= 15 deg from the nearest pyrrole-N axis.",
    lambda g: g.ring_trace_offset >= 15, 2 / 3, "SUGGESTED", "Held-out azole/pyridine crystals with trace offset < 15 deg exceed 25% (null 33%, observed ~14%).",
    "null = uniform ring azimuth about the Fe-N axis (offset uniform on 0-45 deg). Anchor-local feature: FINDING 006/014/025 pattern says expect it to fail as a SELECTOR; it is a statement about crystals only")
add(A, "A4", "The ring plane is closer to staggered (>= 30 deg from the N-Fe-N axes) than uniform ring rotation would predict.",
    lambda g: g.ring_trace_offset >= 30, 1 / 3, "SUGGESTED", "Held-out fraction with offset >= 30 deg <= 0.33 (the uniform null).", "same caveats as A3")
add(A, "A5", "Ligands with >= 30 heavy atoms reach at least 9 A above the heme plane (max z >= 9 A).",
    lambda g: g.zmax >= 9.0, 0.5, "ESTABLISHED (for n_heavy>=30 subset see note)", "A held-out >=30-heavy-atom azole/pyridine ligand with all atoms below z = 9 A.",
    "null 0.5 is arbitrary (no meaningful null for a height), so ignore the p; use the fraction. computed over ALL azole/pyridine ligands here, see A5b for >=30 heavy atoms")
add(A, "A6", "A polar N/O of the ligand sits within 3.5 A of Ser119 OG (H-bond-capable contact).",
    lambda g: g.hb_Ser119.astype(bool), 0.5, "SUGGESTED", "Held-out azole/pyridine fraction with a Ser119 contact < 0.45.",
    "null 0.5 arbitrary; the fraction is the content. Ser119 conformation is rigid (one rotamer in 135/142 chains)")
g30 = classes[A][classes[A].n_heavy >= 30]
classes["azole_ge30_heavy"] = g30
add("azole_ge30_heavy", "A5b", "Azole/pyridine ligands with >= 30 heavy atoms reach z >= 9 A.", lambda g: g.zmax >= 9.0, 0.5, "ESTABLISHED", "A held-out >=30-heavy-atom azole/pyridine ligand with all atoms below z = 9 A.", "")
add("noncoord_typeI", "B1", "Type I (non-coordinating) active-site ligands approach Fe to between 3.0 and 6.0 A.", lambda g: (g.min_fe >= 3.0) & (g.min_fe <= 6.0), 0.0,
    "ESTABLISHED", "A held-out Type I ligand with closest atom to Fe > 7 A that still shows a substrate-like spectrum.", "definition-adjacent (Type I class was cut at Fe<=8 A)")
add("noncoord_typeI", "B2", "Type I ligands lie across the iron site: centroid height 4-9 A above the plane and long axis >= 40 deg from the heme normal.",
    lambda g: (g.cz >= 4) & (g.cz <= 9) & (g.long_axis_tilt_deg >= 40), 0.766 * 0.5, "SUGGESTED", "Held-out Type I ligands: < 60% satisfy it.",
    "null = isotropic axis (P(tilt>=40)=0.77) x 0.5 for the height window, rough")
add("noncoord_typeI", "B3", "Type I ligands contact Ser119 (polar N/O within 3.5 A).", lambda g: g.hb_Ser119.astype(bool), 0.5, "SUGGESTED", "Held-out fraction < 0.35.", "n small; null arbitrary")
P = "peptidomimetic_macrocycle(coordinating)"
add(P, "C1", "Large coordinating ligands (peptidomimetics/macrocycles) extend >= 11 A from the iron-bound donor to their farthest heavy atom.",
    lambda g: g.far_atom_dist_from_donor >= 11, 0.5, "ESTABLISHED", "A held-out peptidomimetic whose farthest atom is < 9 A from the donor.", "mostly ritonavir-analogue series; see n_series")
add(P, "C2", "Their farthest heavy atom is in the upper cavity (upper_cavity_P2), phe_roof, or the surface groove, not in the polar_BC/lateral pockets.",
    lambda g: g.far_atom_subpocket.isin(["upper_cavity_P2", "phe_roof", "surface_groove_P1"]), 3 / 11, "SUGGESTED",
    "Held-out fraction < 0.55.", "null = 3 of 11 subpockets, crude")
add(P, "C3", "Their ring plane (coordinating azole) is staggered, offset >= 30 deg from the N-Fe-N axes.", lambda g: g.ring_trace_offset >= 30, 1 / 3, "SUGGESTED", "Held-out fraction <= 0.33.", "")
add("planar_polyaromatic", "D1", "Planar polyaromatics lie flatter over the iron site: plane-normal within 55 deg of the heme normal.",
    lambda g: g.plane_normal_tilt <= 55, iso_tilt(55), "SPECULATIVE (small n)", "Held-out planar polyaromatics: < 50% satisfy it.", "n_unique_ligands = 9 (<10); their rg is small, 8.4 A far-atom distance")
add("planar_polyaromatic", "D2", "Planar polyaromatic coordinating ligands have their ring plane near-eclipsed with the N-Fe-N axes (< 15 deg).", lambda g: g.ring_trace_offset < 15, 1 / 3,
    "SPECULATIVE (small n)", "Held-out: <= 33% eclipsed.", "this is the opposite of the azole/pyridine class (A3) - needs the held-out set to be believed")
add("charged_ionisable", "E1", "Charged/ionisable ligands have the farthest atom in polar_E374 (Glu374 neighbourhood) in >= 40% of cases.",
    lambda g: g.far_atom_subpocket == "polar_E374", 1 / 11, "SPECULATIVE (n=10)", "Held-out charged ligands: < 20%.", "Glu374 H-bond at 3.5 A is NOT seen (0/10); this is a proximity (Voronoi) statement only")
add("steroid/peripheral", "F1", "Peripheral-site ligands (progesterone, caffeine second copy) do NOT contact the iron site and occupy the surface groove / upper cavity.",
    lambda g: g.min_fe > 8, 0.0, "SPECULATIVE (4 ligands, 3 progesterone entries are one structure series)", "A held-out ligand with density in both iron site and surface groove.", "")
Hd = pd.DataFrame(H)
Hd.to_csv(OUT / "binding_mode_hypotheses.csv", index=False)
json.dump(H, open(OUT / "binding_mode_hypotheses.json", "w"), indent=1, default=str)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
print(Hd[["id", "cls", "n_support", "n_total", "frac", "null_rate", "binom_p", "n_series", "min_frac_dropping_one_series", "status"]].to_string(index=False))

# ---- series structure per class (effective n) ----
ser = {c: dict(n_obs=int((D.site_class == c).sum()), n_unique=int(D[D.site_class == c].code.nunique()), n_series=int(D[D.site_class == c].series.nunique())) for c in D.site_class.unique()}
ser.update({c: dict(n_obs=int((D.chem_class == c).sum()), n_unique=int(D[D.chem_class == c].code.nunique()), n_series=int(D[D.chem_class == c].series.nunique())) for c in D.chem_class.unique()})
json.dump(ser, open(OUT / "series_structure.json", "w"), indent=1)
print(json.dumps(ser, indent=0))

# ---- confound: crystal form / era vs FG & Phe215 & Arg212 states, within the SAME ligand class ----
cells = {}
for f in glob.glob(str(ROOT / "data/reference/rcsb/*.cif")):
    pid = Path(f).stem[:4].upper()
    try:
        blk = gemmi.cif.read(f).sole_block()
        g1 = lambda k: (blk.find_value(k) or "?").strip("'\" ")
        rev = blk.find_values("_pdbx_audit_revision_history.revision_date")
        cells[pid] = dict(sg=g1("_symmetry.space_group_name_H-M"), a=round(float(g1("_cell.length_a")), 1) if g1("_cell.length_a") not in ("?", "1.000") else None,
                          b=g1("_cell.length_b"), c=g1("_cell.length_c"), method=g1("_exptl.method"), year=int(rev[0][:4]) if len(rev) else None)
    except Exception as e:
        print("cell fail", pid, e)
S = pd.read_csv(OUT / "conformational_states_per_chain.csv")
S["sg"] = S.pdb.map(lambda p: cells.get(p, {}).get("sg", "NA"))
S["cell"] = S.pdb.map(lambda p: "%s/%s/%s" % (cells.get(p, {}).get("a"), cells.get(p, {}).get("b"), cells.get(p, {}).get("c")))
S["year"] = S.pdb.map(lambda p: cells.get(p, {}).get("year"))
S["method"] = S.pdb.map(lambda p: cells.get(p, {}).get("method", "NA"))
S["era"] = S.year.map(lambda y: "<=2010" if y <= 2010 else ("2011-2017" if y <= 2017 else ("2018-2022" if y <= 2022 else ">=2023")))
S["cell_a"] = S.pdb.map(lambda p: cells.get(p, {}).get("a"))
S.to_csv(OUT / "conformational_states_per_chain_with_cells.csv", index=False)
res = {}
for state_col in ["FG_state", "BC_state"]:
    for cond, sub in [("all", S), ("coord_azole_pyridine only", S[S.cls == "coord_azole_pyridine"])]:
        t = pd.crosstab(sub.sg, sub[state_col]); res[f"{state_col}|{cond}|by_space_group"] = t.to_dict()
        t2 = pd.crosstab(sub.era, sub[state_col]); res[f"{state_col}|{cond}|by_era"] = t2.to_dict()
        t4 = pd.crosstab(sub.method, sub[state_col]); res[f"{state_col}|{cond}|by_method"] = t4.to_dict()
        t3 = pd.crosstab(sub.chem, sub[state_col]); res[f"{state_col}|{cond}|by_chemclass"] = t3.to_dict()
json.dump(res, open(OUT / "state_confound_tables.json", "w"), indent=1, default=str)
for k in ["FG_state|coord_azole_pyridine only|by_space_group", "FG_state|coord_azole_pyridine only|by_era", "FG_state|all|by_method", "BC_state|all|by_space_group", "BC_state|all|by_era"]:
    print(k); print(pd.DataFrame(res[k]).fillna(0).astype(int).to_string())
