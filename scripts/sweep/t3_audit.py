"""T3 stage 1: microstate input audit on the 87 VALIDATION ligands only (no test-ligand SMILES are read).
Input molecule  : SMILES in data/processed/validation_ligands.csv (what the engines were fed).
Crystal molecule: the deposited chemical component (RCSB CCD <code>.cif, cached in C:/Temp/cyp_t3_ccd) built with RDKit
                  from its _chem_comp_atom / _chem_comp_bond tables (explicit H, formal charge, Kekule bond orders, ideal
                  coordinates -> 3D stereo). The component is the one the deposited entry (data/reference/rcsb/<PDB>.cif)
                  names for the ligand; heavy-atom count of that residue in the entry is checked against it.
Compared (heavy-atom graph mapped by element-labelled isomorphism; the mapping with the FEWEST mismatches is used, which
can only under-count mismatches):  net formal charge; per-atom charge; H on ring nitrogens (count and WHICH ring N);
total H; tetrahedral stereocentres defined in the input that are absent in the crystal component or of opposite parity.
    python scripts/sweep/t3_audit.py
"""
import json
from pathlib import Path
import pandas as pd
import gemmi, networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher, categorical_node_match
from rdkit import Chem, RDLogger
from rdkit.Geometry import Point3D
RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parents[2]
CCD = Path("C:/Temp/cyp_t3_ccd"); OUT = ROOT / "data/processed/sweep"
ORD = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE, "TRIP": Chem.BondType.TRIPLE, "QUAD": Chem.BondType.QUADRUPLE}
UNSPEC = Chem.ChiralType.CHI_UNSPECIFIED


def ccd_mol(code):
    b = gemmi.cif.read(str(CCD / (code + ".cif"))).sole_block()
    t = b.find("_chem_comp_atom.", ["atom_id", "type_symbol", "charge", "pdbx_stereo_config",
                                    "pdbx_model_Cartn_x_ideal", "pdbx_model_Cartn_y_ideal", "pdbx_model_Cartn_z_ideal",
                                    "model_Cartn_x", "model_Cartn_y", "model_Cartn_z"])
    names, rw, stereo, xyz = [], Chem.RWMol(), [], []
    for r in t:
        el = r[1].capitalize() if len(r[1]) > 1 else r[1]
        a = Chem.Atom(el)
        a.SetFormalCharge(int(r[2]) if r[2] not in ("?", ".") else 0)
        a.SetNoImplicit(True)
        rw.AddAtom(a); names.append(r[0]); stereo.append(r[3])
        c = [r[4], r[5], r[6]]
        if any(x in ("?", ".") for x in c):
            c = [r[7], r[8], r[9]]
        xyz.append([float(x) for x in c])
    ix = {n: i for i, n in enumerate(names)}
    for r in b.find("_chem_comp_bond.", ["atom_id_1", "atom_id_2", "value_order"]):
        rw.AddBond(ix[r[0]], ix[r[1]], ORD[r[2]])
    m = rw.GetMol()
    conf = Chem.Conformer(m.GetNumAtoms())
    for i, p in enumerate(xyz):
        conf.SetAtomPosition(i, Point3D(*p))
    m.AddConformer(conf)
    Chem.SanitizeMol(m)
    Chem.AssignStereochemistryFrom3D(m)
    heavy = Chem.RemoveHs(m)
    hv_names = [names[i] for i, a in enumerate(m.GetAtoms()) if a.GetAtomicNum() > 1]
    hv_stereo = {j: stereo[ix[n]] for j, n in enumerate(hv_names)}
    return heavy, hv_stereo


def graph(m):
    g = nx.Graph()
    for a in m.GetAtoms():
        g.add_node(a.GetIdx(), el=a.GetSymbol())
    for bnd in m.GetBonds():
        g.add_edge(bnd.GetBeginAtomIdx(), bnd.GetEndAtomIdx())
    return g


def perm_parity(p):
    p = list(p); s = 0
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]; p[i], p[j] = p[j], p[i]; s ^= 1
    return s


def ring_nh(m):
    return {a.GetIdx(): a.GetTotalNumHs() for a in m.GetAtoms()
            if a.GetSymbol() == "N" and a.IsInRing() and a.GetTotalNumHs() > 0}


def compare(mi, mc, cc_stereo, cap=20000):
    ci = {a.GetIdx(): a.GetChiralTag() for a in mi.GetAtoms()}
    gm = GraphMatcher(graph(mi), graph(mc), node_match=categorical_node_match("el", ""))
    best = None
    nhi = set(ring_nh(mi)); nhc = set(ring_nh(mc))
    for k, iso in enumerate(gm.isomorphisms_iter()):
        if k >= cap:
            break
        dq = sum(abs(mi.GetAtomWithIdx(i).GetFormalCharge() - mc.GetAtomWithIdx(j).GetFormalCharge()) for i, j in iso.items())
        dh = sum(abs(mi.GetAtomWithIdx(i).GetTotalNumHs() - mc.GetAtomWithIdx(j).GetTotalNumHs()) for i, j in iso.items())
        npos = len({iso[i] for i in nhi} ^ nhc)
        st_abs = st_opp = 0
        for i, tag in ci.items():
            if tag == UNSPEC:
                continue
            j = iso[i]; ac = mc.GetAtomWithIdx(j)
            if ac.GetChiralTag() == UNSPEC or cc_stereo.get(j, "N") == "N":
                st_abs += 1; continue
            ni = [b.GetOtherAtomIdx(i) for b in mi.GetAtomWithIdx(i).GetBonds()]
            nc = [b.GetOtherAtomIdx(j) for b in ac.GetBonds()]
            if len(ni) != len(nc):
                st_abs += 1; continue
            mapped = [nc.index(iso[x]) for x in ni]
            same = (tag == ac.GetChiralTag()) ^ bool(perm_parity(mapped))
            if not same:
                st_opp += 1
        score = (dq + npos + st_abs + st_opp, dq, dh)
        if best is None or score < best[0]:
            best = (score, dict(d_charge_atomwise=dq, d_H_atomwise=dh, ring_N_H_position_diff=npos,
                                stereo_absent=st_abs, stereo_opposite=st_opp, n_iso_checked=k + 1))
        if score[0] == 0 and dh == 0:
            break
    return best[1] if best else None


def main():
    val = pd.read_csv(ROOT / "data/processed/validation_ligands.csv")
    rows = []
    for _, r in val.iterrows():
        code, smi, pdb = str(r.id), r.smiles, str(r.pdb).upper()
        rec = dict(ligand=code, pdb=pdb, cls=r.cls)
        mi = Chem.RemoveHs(Chem.MolFromSmiles(smi))
        mc, cc_stereo = ccd_mol(code)
        st = gemmi.read_structure(str(ROOT / "data/reference/rcsb" / (pdb + ".cif")))
        n_res = [sum(1 for at in res if at.element.name != "H") for ch in st[0] for res in ch if res.name.strip().upper() == code]
        rec["entry_heavy_atoms"] = n_res[0] if n_res else -1
        rec["ccd_heavy_atoms"] = mc.GetNumAtoms(); rec["input_heavy_atoms"] = mi.GetNumAtoms()
        rec["input_charge"] = Chem.GetFormalCharge(mi); rec["crystal_charge"] = Chem.GetFormalCharge(mc)
        rec["input_ringN_H"] = sum(ring_nh(mi).values()); rec["crystal_ringN_H"] = sum(ring_nh(mc).values())
        rec["input_totalH"] = sum(a.GetTotalNumHs() for a in mi.GetAtoms()); rec["crystal_totalH"] = sum(a.GetTotalNumHs() for a in mc.GetAtoms())
        rec["input_stereocentres_defined"] = sum(1 for a in mi.GetAtoms() if a.GetChiralTag() != UNSPEC)
        rec["crystal_stereocentres_defined"] = sum(1 for a in mc.GetAtoms() if a.GetChiralTag() != UNSPEC and cc_stereo.get(a.GetIdx(), "N") != "N")
        if mi.GetNumAtoms() != mc.GetNumAtoms() or sorted(a.GetSymbol() for a in mi.GetAtoms()) != sorted(a.GetSymbol() for a in mc.GetAtoms()):
            rec["status"] = "HEAVY_ATOM_COMPOSITION_DIFFERS"; rows.append(rec); continue
        cmp_ = compare(mi, mc, cc_stereo)
        if cmp_ is None:
            rec["status"] = "NO_GRAPH_ISOMORPHISM"; rows.append(rec); continue
        rec.update(cmp_); rec["status"] = "ok"; rows.append(rec)
    df = pd.DataFrame(rows)
    ok = df.status == "ok"
    df["mm_charge"] = ok & ((df.input_charge != df.crystal_charge) | (df.d_charge_atomwise.fillna(0) > 0))
    df["mm_tautomer_ringNH"] = ok & ((df.input_ringN_H != df.crystal_ringN_H) | (df.ring_N_H_position_diff.fillna(0) > 0))
    df["mm_total_H"] = ok & (df.input_totalH != df.crystal_totalH)
    df["mm_stereo_absent"] = ok & (df.stereo_absent.fillna(0) > 0)
    df["mm_stereo_opposite"] = ok & (df.stereo_opposite.fillna(0) > 0)
    df["mm_nonok_status"] = ~ok
    df["mismatch_primary"] = df.mm_charge | df.mm_tautomer_ringNH | df.mm_stereo_absent | df.mm_stereo_opposite | df.mm_nonok_status
    df["mismatch_any_incl_totalH"] = df.mismatch_primary | df.mm_total_H
    df.to_csv(OUT / "t3_audit.csv", index=False)
    summ = dict(n=len(df), status_counts=df.status.value_counts().to_dict(),
                n_mismatch_primary=int(df.mismatch_primary.sum()), n_mismatch_incl_totalH=int(df.mismatch_any_incl_totalH.sum()),
                by_type={c: int(df[c].sum()) for c in ["mm_charge", "mm_tautomer_ringNH", "mm_stereo_absent", "mm_stereo_opposite", "mm_total_H", "mm_nonok_status"]},
                entry_vs_ccd_heavy_mismatch=int((df.entry_heavy_atoms != df.ccd_heavy_atoms).sum()),
                G0_threshold=9, G0_met=bool(df.mismatch_primary.sum() >= 9))
    json.dump(summ, open(OUT / "t3_audit_summary.json", "w"), indent=1)
    print(json.dumps(summ, indent=1))
    cols = ["ligand", "status", "input_charge", "crystal_charge", "input_ringN_H", "crystal_ringN_H", "input_totalH", "crystal_totalH",
            "stereo_absent", "stereo_opposite", "ring_N_H_position_diff"]
    print(df[df.mismatch_any_incl_totalH][cols].to_string())


if __name__ == "__main__":
    main()
