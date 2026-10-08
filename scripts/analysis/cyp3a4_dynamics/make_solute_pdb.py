#!/usr/bin/env python3
"""solute.pdb (protein + HEM, first nsolute atoms of system_leap.pdb) for mdtraj. usage: make_solute_pdb.py <builddir>"""
import sys, json
B = sys.argv[1]; n = json.load(open(f"{B}/info.json"))["nsolute_atoms"]
out = []; k = 0
for l in open(f"{B}/system_leap.pdb"):
    if l.startswith(("ATOM", "HETATM")):
        if k >= n: break
        out.append(l); k += 1
    elif l.startswith(("TER", "CRYST1")): out.append(l)
open(f"{B}/solute.pdb", "w").write("".join(out) + "END\n"); print("solute atoms", k)
