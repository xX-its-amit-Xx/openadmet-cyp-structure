"""A5 arm C: choose, per ligand, ONE ligand atom for the single contact HEM FE <-> ligand atom (max 6 A).
The API cannot express 'any ligand heavy atom' (a ligand token must name an atom), so the label-free stand-in is the graph-centre atom of the ligand
(minimum topological eccentricity; ties broken by atom name). No crystal information, no donor chemistry, no predicted pose is used.
python make_contacts.py RAW_TMPL_DIR OUT.json   (RAW_TMPL_DIR/<lig>/sample_0.cif = A4 raw BioEmu sample, used only for atom names and bonds)"""
import sys, json
from pathlib import Path
import gemmi, networkx as nx
res = {}
for d in sorted(p for p in Path(sys.argv[1]).iterdir() if p.is_dir()):
    st = gemmi.read_structure(str(d / "sample_0.cif")); ch = next(c for c in st[0] if c.name == "C")
    G = nx.Graph(); G.add_nodes_from(a.name for a in ch[0])
    for c in st.connections:
        if c.partner1.chain_name == "C" and c.partner2.chain_name == "C": G.add_edge(c.partner1.atom_name, c.partner2.atom_name)
    assert nx.is_connected(G), d.name
    res[d.name] = sorted(nx.center(G))[0]
json.dump(res, open(sys.argv[2], "w"), indent=1); print(res)
