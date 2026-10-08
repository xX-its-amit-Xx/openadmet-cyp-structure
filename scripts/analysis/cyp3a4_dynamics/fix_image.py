#!/usr/bin/env python3
"""Re-image the heme next to Cys442 in an AMBER netCDF restart.  usage: fix_image.py <rst7> <build_dir>
Why: with iwrap=1 pmemd wraps each MOLECULE separately; the heme is a separate molecule (no Fe-S bond in the Giammona set),
so it can land in a different periodic image than the protein, and AMBER NMR restraints (Fe-S) are NOT minimum-image ->
huge force, 'illegal memory access' on restart.  Found when rep2 failed 3x at segment 7 (vlimit exceeded, vmax 37 at step 0)."""
import sys, json, itertools, os
import numpy as np
from scipy.io import netcdf_file
f, B = sys.argv[1:3]
info = json.load(open(f"{B}/info.json"))
hj = f"{B}/heme_atoms.json"
if not os.path.exists(hj):
    ser = [int(l[6:11]) for l in open(f"{B}/system_leap.pdb") if l.startswith(("ATOM", "HETATM")) and l[17:20] == "HEM"]
    json.dump([min(ser), max(ser)], open(hj, "w"))
h0, h1 = json.load(open(hj))
fe, sg = info["idx"]["FE"] - 1, info["idx"]["SG"] - 1
n = netcdf_file(f, "a", mmap=False)
c = np.array(n.variables["coordinates"][:], dtype=float)
L = np.array(n.variables["cell_lengths"][:], dtype=float); ang = np.radians(np.array(n.variables["cell_angles"][:], dtype=float))
a, b, cc = L; al, be, ga = ang
A = np.array([a, 0, 0]); Bv = np.array([b * np.cos(ga), b * np.sin(ga), 0])
cx = cc * np.cos(be); cy = cc * (np.cos(al) - np.cos(be) * np.cos(ga)) / np.sin(ga)
C = np.array([cx, cy, np.sqrt(cc ** 2 - cx ** 2 - cy ** 2)])
d0 = np.linalg.norm(c[fe] - c[sg]); best = (d0, (0, 0, 0))
for i, j, k in itertools.product(range(-2, 3), repeat=3):
    s = i * A + j * Bv + k * C
    d = np.linalg.norm(c[fe] + s - c[sg])
    if d < best[0] - 1e-6: best = (d, (i, j, k))
if best[1] != (0, 0, 0):
    i, j, k = best[1]; s = i * A + j * Bv + k * C
    c[h0 - 1:h1] += s
    n.variables["coordinates"][:] = c
    print(f"{f}: heme re-imaged by {best[1]}; Fe-SG {d0:.2f} -> {best[0]:.2f} A")
else:
    print(f"{f}: heme already in the protein's image; Fe-SG {d0:.2f} A")
n.close()
