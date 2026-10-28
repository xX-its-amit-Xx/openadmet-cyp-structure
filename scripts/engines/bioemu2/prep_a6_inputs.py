"""A6 (extension of A5 arm R to all 87 validation ligands; same conversion code): build BioEmu 2 propagate starting structures from Protenix A2b and Boltz (seed-7 10-draw) poses.

For each pilot ligand, each starting pose is rewritten as a CIF with chains A (protein) / B (HEM) / C (ligand, residue UNK) and the ligand atoms RENAMED to BioEmu's own
atom names for that ligand (bond graph of the pose perceived from its coordinates, VF2 isomorphism onto the BioEmu ligand graph read from an A4 raw sample; coordinates are
never altered). bioemu2.trajectory_io.map_cif_atom_order then maps the file into the System's atom order on Explorer (it raises on any missing atom).
Poses whose graph does not match are NOT repaired by any fallback; they are listed in prep_report.json and excluded.

python prep_propagate_inputs.py OUT_DIR      (needs src/ on path; run from repo root)
OUT_DIR/<lig>/{px_<k>,bz_<id>}.cif, OUT_DIR/index.csv, OUT_DIR/prep_report.json
"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd, gemmi, networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher, categorical_node_match
ROOT = Path(__file__).resolve().parents[3]; sys.path.insert(0, str(ROOT / "src"))
from cypstruct.pose import _adjacency

OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
TMPL = Path("D:/cyp_scratch/bioemu2_A5/templates87"); BZ = Path("D:/cyp_scratch/val87b_unsteered")
PXD = {**{l: Path("D:/cyp_scratch/protenix_a2b") / l for l in []}}
pil = set(json.load(open(ROOT / "data/processed/engine_bakeoff_pilot_set.json"))["pilot_ligands"])
LIGS = sorted(pd.read_csv(ROOT / "data/processed/validation_ligands.csv").id)
for l in LIGS: PXD[l] = Path("D:/cyp_scratch/protenix_a2b" if l in pil else "D:/cyp_scratch/protenix_a2c") / l
done5 = set(map(tuple, pd.read_csv("D:/cyp_scratch/bioemu2_A5/R_inputs/index.csv")[["ligand", "tag"]].values))  # already repaired in A5 (+ the one unmappable pose)
done5 |= {("MWV", "bz_19")}

# --- Boltz draw over all 87 ligands: a3_metrics.py convention (seed 7, sorted ligands, 10 of 20 by sample id) ---
b = pd.read_csv(ROOT / "data/processed/poses_scored_val87b.csv"); b = b[b.arm == "unsteered"].copy()
b["sample"] = b["sample"].astype(str).str.replace("input_model_", "").astype(int)
rng = np.random.default_rng(7); bz_pick = {}
for l in LIGS:
    bl = b[b.ligand == l].sort_values("sample"); pick = rng.choice(len(bl), 10, replace=False); bz_pick[l] = bl.iloc[pick]
chk = pd.read_csv(ROOT / "data/processed/engines/protenix87_a3_per_ligand.csv").set_index("ligand")
for l in LIGS: assert abs(bz_pick[l].lddt_pli.mean() - chk.loc[l, "b_mean"]) < 1e-9, l
pd.concat(bz_pick.values())[["ligand", "sample"]].to_csv(OUT / "boltz_draw87.csv", index=False)


def tmpl_graph(l):
    path = str(TMPL / l / "sample_0.cif"); st = gemmi.read_structure(path); ch = next(c for c in st[0] if c.name == "C"); res = ch[0]
    names = [a.name for a in res]; el = [a.element.name.upper() for a in res]
    G = nx.Graph(); [G.add_node(i, e=e) for i, e in enumerate(el)]
    idx = {n: i for i, n in enumerate(names)}
    blk = gemmi.cif.read(path).sole_block()
    for comp, a1, a2 in blk.find("_chem_comp_bond.", ["comp_id", "atom_id_1", "atom_id_2"]):
        if comp == res.name: G.add_edge(idx[a1], idx[a2])
    assert G.number_of_edges() > 0 and nx.is_connected(G), l
    return names, el, G


def pose_parts(path):
    st = gemmi.read_structure(str(path)); st.setup_entities(); prot, hem, lig = [], [], []
    for ch in st[0]:
        for r in ch:
            t = gemmi.find_tabulated_residue(r.name)
            if t is not None and t.is_amino_acid(): prot.append(r)
            elif r.name == "HEM": hem.append(r)
            else: lig.append(r)
    return st, prot, hem, lig


def convert(path, l, names, el, G):
    st, prot, hem, lig = pose_parts(path)
    if len(hem) != 1 or len(lig) != 1: return None, f"parts hem={len(hem)} lig={len(lig)}"
    lr = lig[0]; xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in lr]); pe = [a.element.name.upper() for a in lr]
    if len(pe) != len(el) or sorted(pe) != sorted(el): return None, "composition"
    adj = _adjacency(xyz, pe); H = nx.Graph(); [H.add_node(i, e=e) for i, e in enumerate(pe)]
    for i, j in zip(*np.nonzero(np.triu(adj, 1))): H.add_edge(int(i), int(j))
    gm = GraphMatcher(G, H, node_match=categorical_node_match("e", None))
    if not gm.is_isomorphic(): return None, "no_isomorphism"
    m = gm.mapping  # template node -> pose atom
    new = gemmi.Structure(); new.spacegroup_hm = "P 1"; new.cell = gemmi.UnitCell(1, 1, 1, 90, 90, 90); mdl = gemmi.Model("1")
    cA = gemmi.Chain("A")
    for k, r in enumerate(prot, 1):
        nr = gemmi.Residue(); nr.name = r.name; nr.seqid = gemmi.SeqId(k, " "); nr.het_flag = "A"
        for a in r:
            if a.name == "OXT": continue
            nr.add_atom(a)
        cA.add_residue(nr)
    mdl.add_chain(cA)
    cB = gemmi.Chain("B"); rb = gemmi.Residue(); rb.name = "HEM"; rb.seqid = gemmi.SeqId(1, " "); rb.het_flag = "H"
    for a in hem[0]: rb.add_atom(a)
    cB.add_residue(rb); mdl.add_chain(cB)
    cC = gemmi.Chain("C"); rc = gemmi.Residue(); rc.name = "UNK"; rc.seqid = gemmi.SeqId(1, " "); rc.het_flag = "H"
    for i, nm in enumerate(names):
        a = gemmi.Atom(); a.name = nm; a.element = gemmi.Element(el[i].capitalize()); a.pos = lr[m[i]].pos; a.occ = 1.0; a.b_iso = 0.0; rc.add_atom(a)
    cC.add_residue(rc); mdl.add_chain(cC); new.add_model(mdl)
    return new, None


def write_cif(st, path):
    """Plain atom_site mmCIF with label_asym_id == auth_asym_id (gemmi's own writer emits Axp/Bx1/Cx1, which bioemu2 rejects)."""
    L = ["data_pose", "loop_", "_atom_site.group_PDB", "_atom_site.id", "_atom_site.type_symbol", "_atom_site.label_atom_id", "_atom_site.label_alt_id",
         "_atom_site.label_comp_id", "_atom_site.label_asym_id", "_atom_site.label_entity_id", "_atom_site.label_seq_id", "_atom_site.pdbx_PDB_ins_code",
         "_atom_site.Cartn_x", "_atom_site.Cartn_y", "_atom_site.Cartn_z", "_atom_site.occupancy", "_atom_site.B_iso_or_equiv",
         "_atom_site.auth_seq_id", "_atom_site.auth_comp_id", "_atom_site.auth_asym_id", "_atom_site.auth_atom_id", "_atom_site.pdbx_PDB_model_num"]
    i = 0
    for ci, ch in enumerate(st[0], 1):
        for r in ch:
            grp = "ATOM" if ch.name == "A" else "HETATM"; seq = r.seqid.num if ch.name == "A" else "."
            for a in r:
                i += 1
                L.append(f"{grp} {i} {a.element.name} {a.name} . {r.name} {ch.name} {ci} {seq} ? {a.pos.x:.3f} {a.pos.y:.3f} {a.pos.z:.3f} 1.00 0.00 {r.seqid.num} {r.name} {ch.name} {a.name} 1")
    Path(path).write_text(chr(10).join(L) + chr(10), encoding="utf-8")


rows, fails = [], []
for l in LIGS:
    names, el, G = tmpl_graph(l); od = OUT / l; od.mkdir(exist_ok=True)
    jobs = []
    if l not in pil: jobs += [(f"px_{p.stem.split('_')[1]}", p) for p in sorted(PXD[l].glob("sample_*.cif"))]
    jobs += [(f"bz_{s}", BZ / f"{l}__unsteered__s1" / f"input_model_{s}.cif") for s in bz_pick[l]["sample"]]
    for tag, p in jobs:
        if (l, tag) in done5: continue
        new, why = convert(p, l, names, el, G)
        if new is None: fails.append(dict(ligand=l, tag=tag, why=why)); continue
        write_cif(new, od / f"{tag}.cif"); rows.append(dict(ligand=l, tag=tag, src=str(p), arm=tag[:2]))
pd.DataFrame(rows).to_csv(OUT / "index.csv", index=False); json.dump(dict(n_ok=len(rows), n_fail=len(fails), fails=fails), open(OUT / "prep_report.json", "w"), indent=1)
print("ok", len(rows), "fail", len(fails), fails[:10])
