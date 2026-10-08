#!/usr/bin/env python3
"""Hydrogen-mass repartitioning of an AMBER prmtop (plain python; AMBER's bundled parmed is broken with numpy 2).
Every non-water hydrogen gets mass 3.024; the difference is removed from the heavy atom it is bonded to.
usage: hmr.py in.prmtop out.prmtop"""
import sys, re
src, dst = sys.argv[1:3]
txt = open(src).read()
blocks = re.split(r"(?m)^(?=%FLAG )", txt)
def get(flag):
    for i, b in enumerate(blocks):
        if b.startswith(f"%FLAG {flag}"):
            lines = b.split("\n"); fmt = lines[1]; body = "\n".join(lines[2:])
            return i, fmt, body
    raise KeyError(flag)
def ints(body): return [int(x) for x in body.split()]
_, _, mass_body = get("MASS"); im, mfmt, _ = get("MASS")
mass = [float(x) for x in mass_body.split()]
_, _, bh = get("BONDS_INC_HYDROGEN"); bh = ints(bh)
_, _, rl = get("RESIDUE_LABEL"); labels = re.findall(r".{1,4}", "".join(rl.split("\n")).replace("\n", ""))
labels = [l.strip() for l in labels]
_, _, rp = get("RESIDUE_POINTER"); rp = ints(rp)
natom = len(mass)
res_of = [0] * natom
for r, start in enumerate(rp):
    end = rp[r + 1] - 1 if r + 1 < len(rp) else natom
    for a in range(start - 1, end): res_of[a] = r
water = {i for i, l in enumerate(labels) if l in ("WAT", "HOH")}
HM = 3.024; moved = 0
for k in range(0, len(bh), 3):
    a, b = bh[k] // 3, bh[k + 1] // 3
    for h, x in ((a, b), (b, a)):
        if abs(mass[h] - 1.008) < 0.05 and res_of[h] not in water:
            d = HM - mass[h]; mass[h] = HM; mass[x] -= d; moved += 1
lines = [mfmt]
vals = ["%16.8E" % m for m in mass]
for i in range(0, len(vals), 5): lines.append("".join(vals[i:i + 5]))
blocks[im] = "%FLAG MASS\n" + "\n".join(lines) + "\n"
open(dst, "w").write("".join(blocks))
print("hydrogens repartitioned:", moved, "min heavy mass:", min(m for m in mass if m > 3.5))
