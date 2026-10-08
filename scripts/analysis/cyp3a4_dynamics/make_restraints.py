#!/usr/bin/env python3
"""Heme-coordination restraints for AMBER (the Giammona heme set has no Fe-S term).
Reads system_leap.pdb; writes disang.rst (Fe-SG distance 100 kcal/mol/A^2, 4 x N-Fe-SG angles 50 kcal/mol/rad^2,
all at the starting 1TQN geometry) and info.json (nsolute atoms, indices, r0, angles).
usage: make_restraints.py <builddir>"""
import sys, json, math
B = sys.argv[1]
at = {}; nsol = 0; stop = False
for l in open(f"{B}/system_leap.pdb"):
    if not l.startswith(("ATOM", "HETATM")): continue
    rn = l[17:20].strip(); an = l[12:16].strip(); ser = int(l[6:11])
    if rn in ("WAT", "HOH", "Na+", "Cl-"): stop = True
    if not stop: nsol += 1
    xyz = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
    if rn == "HEM" and an in ("FE", "NA", "NB", "NC", "ND"): at[an] = (ser, xyz)
    if rn == "CYM" and an == "SG": at["SG"] = (ser, xyz)
assert len(at) == 6, at
def d(a, b): return math.dist(at[a][1], at[b][1])
def ang(a, b, c):
    u = [at[a][1][i] - at[b][1][i] for i in range(3)]; v = [at[c][1][i] - at[b][1][i] for i in range(3)]
    return math.degrees(math.acos(sum(x * y for x, y in zip(u, v)) / math.dist(u, (0, 0, 0)) / math.dist(v, (0, 0, 0))))
r0 = d("FE", "SG"); angs = {n: ang(n, "FE", "SG") for n in ("NA", "NB", "NC", "ND")}
o = [f"&rst iat={at['FE'][0]},{at['SG'][0]}, r1=0.0, r2={r0:.3f}, r3={r0:.3f}, r4=99.0, rk2=100.0, rk3=100.0, /"]
for n, a in angs.items():
    o.append(f"&rst iat={at[n][0]},{at['FE'][0]},{at['SG'][0]}, r1=0.0, r2={a:.2f}, r3={a:.2f}, r4=180.0, rk2=50.0, rk3=50.0, /")
open(f"{B}/disang.rst", "w").write("\n".join(o) + "\n")
json.dump(dict(nsolute_atoms=nsol, r_FeS_A=r0, angles_deg=angs, idx={k: v[0] for k, v in at.items()}), open(f"{B}/info.json", "w"), indent=1)
print(open(f"{B}/info.json").read())
