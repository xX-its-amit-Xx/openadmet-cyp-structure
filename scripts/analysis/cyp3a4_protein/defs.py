"""Subpocket definitions (seed residues, CYP3A4 / UniProt P08684 numbering = axial Cys442 numbering).
Seeds come from the task brief + FINDING/targets.py priors; the P1 (surface peripheral) anchors and the
I-helix / lateral-floor extensions were chosen AFTER looking at residue contact frequencies of the crystal
ligands (reported in the output), so they are descriptive, not blind."""
R = lambda *a: [x for s in a for x in (range(s[0], s[1] + 1) if isinstance(s, tuple) else [s])]
SUBPOCKETS = {
    # name: (anchor residues, one-line description)
    "iron_site":        ([], "geometric: cylinder r_xy<=4.2 A, 1.5<=z<=5.5 A above the heme (distal face, over Fe)"),
    "i_helix_wall":     (R(300, 301, 305, 306, 308, 309, 312), "I-helix wall lying across the distal heme face (Ile301, Ala305, Thr309)"),
    "lateral_floor":    (R(369, 370, 371, 372, 481, 482), "heme edge / beta-sheet floor (Ile369, Ala370, Arg372, Leu482)"),
    "phe_roof":         (R(108, 213, 215, 241, 304), "Phe cluster roof: Phe108, Phe213, Phe215, Phe241, Phe304"),
    "bc_loop":          (R(98, 99, 100, 101, 102, 103, 104, 107, (109, 118), 120, 121), "B-C loop / B' region (Pro107, Met114, Ile120)"),
    "polar_BC":         (R(105, 106, 119), "Arg105, Arg106, Ser119 polar cluster"),
    "polar_FG":         (R(212, 214, 224), "Arg212, Asp214, Thr224 polar cluster"),
    "polar_E374":       (R(374), "Glu374 (proximal-lateral acid, Arg375/Arg105 neighbourhood)"),
    "fg_channel":       (R((204, 211), 216), "F-F' loop / F/G channel entry (Leu210, Leu211, Leu216)"),
    "upper_cavity_P2":  (R(57, 76, 217, 219, 220, 221, 223, 239, 240), "upper cavity / channel mouth (2nd-ligand site of 2V0M, 8DYC, caffeine 8SO; Phe57, Phe219, Phe220, Asp217, Val240)"),
    "surface_groove_P1": ([], "geometric sphere (r=7 A) around the progesterone/caffeine surface site (1W0F, 5A1P/R, 8SO1/2; Fe distance >15 A)"),
}
ORDER = list(SUBPOCKETS)
IRON_CYL = dict(r=4.2, zlo=1.5, zhi=5.5)
GROOVE = dict(center=None, r=7.0)  # centre filled in at run time from the ligand table (obs with min Fe distance > 15 A)
ASSIGN_CUT = 6.5  # A, max distance to nearest anchor atom for assignment
BACKBONE = {"N", "C", "O", "OXT", "CA"}
def anchor_atoms(prot_meta, prot_xyz):
    """-> (xyz (M,3), label idx (M,)) for side-chain atoms of anchor residues (CA for GLY, CB for ALA included)."""
    import numpy as np
    res2sp = {}
    for i, n in enumerate(ORDER):
        for r in SUBPOCKETS[n][0]:
            res2sp[r] = i
    xs, ls = [], []
    for (c, rn, an, el), p in zip(prot_meta, prot_xyz):
        if c in res2sp and (an not in BACKBONE or (rn == "GLY" and an == "CA")):
            xs.append(p); ls.append(res2sp[c])
    return np.array(xs), np.array(ls)
def assign(points, ax, al, iron_first=True):
    import numpy as np
    from scipy.spatial import cKDTree
    out = np.full(len(points), -1, int)
    if len(ax):
        d, j = cKDTree(ax).query(points)
        out = np.where(d <= ASSIGN_CUT, al[j], -1)
    if GROOVE["center"] is not None:
        gm = np.linalg.norm(points - np.array(GROOVE["center"]), axis=1) <= GROOVE["r"]
        out = np.where(gm, ORDER.index("surface_groove_P1"), out)
    if iron_first:
        rxy = np.hypot(points[:, 0], points[:, 1])
        m = (rxy <= IRON_CYL["r"]) & (points[:, 2] >= IRON_CYL["zlo"]) & (points[:, 2] <= IRON_CYL["zhi"])
        out = np.where(m, ORDER.index("iron_site"), out)
    return out
