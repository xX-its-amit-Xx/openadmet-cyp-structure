#!/usr/bin/env python3
"""Make complex_noH.pdb for tleap from RCSB 1TQN: chain A, altloc A, protein + HEM, waters/ligands dropped,
Cys442 -> CYM (thiolate), TER at the 282-285 gap (no residues invented) and at the chain end.
Writes res_map.json (original residue number for every solute residue, in file order).
usage: prep_complex.py 1TQN.pdb outdir"""
import sys, json, os
src, out = sys.argv[1:3]
os.makedirs(out, exist_ok=True)
prot, hem, resmap = [], [], []
last = None; prev_num = None
for l in open(src):
    if not l.startswith(("ATOM", "HETATM")): continue
    if l[16] not in (" ", "A") or l[21] != "A": continue
    l = l[:16] + " " + l[17:]
    nm, num = l[17:20], int(l[22:26])
    if l.startswith("ATOM"):
        if nm == "CYS" and num == 442: l = l[:17] + "CYM" + l[20:]
        if prev_num is not None and num - prev_num > 1:
            prot.append("TER\n")
        if num != prev_num: resmap.append(num)
        prev_num = num
        prot.append(l)
    elif nm == "HEM":
        hem.append(l.replace("HETATM", "HETATM"))
resmap.append(600)
open(f"{out}/complex_noH.pdb", "w").write("".join(prot) + "TER\n" + "".join(hem) + "TER\nEND\n")
json.dump(resmap, open(f"{out}/res_map.json", "w"))
print("protein residues", len(resmap) - 1, "heme atoms", len(hem), "gap TERs", sum(1 for x in prot if x == "TER\n"))
