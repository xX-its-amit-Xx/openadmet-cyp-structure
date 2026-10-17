"""Shared definitions for the PDB-wide residue-frame interaction prior (PREREG_pdb_interaction_prior.md).

Every constant here is fixed by the pre-registration or, where the prereg is silent, chosen
BEFORE any gate outcome was seen and recorded in FINDING_051 ("literal-reading decisions").
"""
import numpy as np

SEED = 20261015
CLASSES = ["arC", "alC", "O_acc", "O_OH", "O_carboxylate", "N_amide", "N_amine+", "N_arom",
           "halogen", "S", "N_other", "other"]
NC = len(CLASSES)
AA = ["ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET",
      "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"]
AAI = {a: i for i, a in enumerate(AA)}
NAA = 20
GLY = AAI["GLY"]
BACKBONE = {"N", "CA", "C", "O", "OXT"}
CONTACT = 4.5            # side-chain atom - ligand atom distance defining a (residue, atom) pair
SIGMA = 0.5              # A, gaussian smoothing
GRID = 0.5               # A
HALF = 8.0               # +-8 A box
NG = int(round(2 * HALF / GRID))   # 32 voxels per axis
ALPHA = 20.0             # pseudocount mass (weighted records) of the all-residue background
FLOOR = float(np.log(0.01))   # lowest per-term value; also the value for "no precedent"
HEAVY_MIN, HEAVY_MAX = 8, 60
CLASH = 2.2

# crystallisation additives / buffers / cryoprotectants; sugars are removed by CCD type
ADDITIVES = set("""PEG PGE PG4 PGO 1PE P6G PE4 PE5 PE8 PE3 PE7 PG0 PG5 PG6 PGR 2PE PEU XPE 12P 15P 7PE
EDO GOL SO4 PO4 ACT ACY DMS MPD MRD MPO FMT TRS EPE MES BME IPA EOH IOH BU3 1BO PDO CIT TLA MLI MLA
BTB BTN TAM CAC DTT DTV DTU MOH NH4 NO3 SCN IMD CO3 OAA FLC TFA TBU PGQ P33 P2N PG3 144 CXS CHT
BCT 1PG B3P ACN DIO TEP SGM EGL ETE ETX NHE HEZ 2OP PGW BEN""".split())


# ---------------------------------------------------------------- ligand atom classes
def classify_graph(elem, arom, nH, bonds):
    """elem: list[str upper]; arom: list[bool]; nH: list[int] explicit H count; bonds: (i, j, order) among
    HEAVY atoms with order in {1,2,3} (aromaticity is carried by `arom`). Returns a class index per atom.
    Topology-based and charge-agnostic so CCD graphs and RDKit-from-SMILES graphs classify identically."""
    n = len(elem)
    nbr = [[] for _ in range(n)]
    for i, j, o in bonds:
        nbr[i].append((j, o)); nbr[j].append((i, o))

    def terminalO(k):
        return [j for j, o in nbr[k] if elem[j] == "O" and len(nbr[j]) == 1]

    def dbl(k, el):
        return any(elem[j] == el and o >= 2 for j, o in nbr[k])

    out = []
    for i in range(n):
        e = elem[i]
        if e == "C":
            c = 0 if arom[i] else 1
        elif e == "N":
            if arom[i]:
                c = 7
            elif any(elem[j] in ("C", "S", "P") and (dbl(j, "O") or dbl(j, "S") or
                                                        (elem[j] in ("S", "P") and len(terminalO(j)) >= 1))
                     for j, o in nbr[i]):
                c = 5                                     # acyl / sulfonyl / phosphoryl / urea / carbamate N
            elif nbr[i] and all(o == 1 for j, o in nbr[i]) and \
                    all((not arom[j]) and all(oo == 1 for kk, oo in nbr[j]) for j, o in nbr[i]):
                c = 6                                     # basic aliphatic amine (protonation-state agnostic)
            else:
                c = 10                                    # nitrile, imine, amidine, aniline, nitro, ...
        elif e == "O":
            if len(nbr[i]) == 1:
                x = nbr[i][0][0]
                t = len(terminalO(x))
                if (elem[x] in ("C", "P") and t >= 2) or (elem[x] == "S" and t >= 3):
                    c = 4                                 # carboxylate/phosphate/sulfonate oxygen
                else:
                    c = 3 if nH[i] >= 1 else 2
            else:
                c = 3 if nH[i] >= 1 else 2
        elif e in ("F", "CL", "BR", "I"):
            c = 8
        elif e == "S":
            c = 9
        else:
            c = 11
        out.append(c)
    return out


def classes_from_rdkit(mol):
    """Atom classes for a RDKit mol WITH explicit Hs added by the caller (Chem.AddHs); heavy-atom order kept."""
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    pos = {k: n for n, k in enumerate(heavy)}
    elem = [mol.GetAtomWithIdx(k).GetSymbol().upper() for k in heavy]
    arom = [mol.GetAtomWithIdx(k).GetIsAromatic() for k in heavy]
    nH = [sum(1 for nb in mol.GetAtomWithIdx(k).GetNeighbors() if nb.GetAtomicNum() == 1) for k in heavy]
    bonds = []
    for b in mol.GetBonds():
        a, c = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if a in pos and c in pos:
            o = b.GetBondTypeAsDouble()
            o = 1 if o == 1.5 else int(round(o))
            bonds.append((pos[a], pos[c], o))
    return classify_graph(elem, arom, nH, bonds), elem


# ---------------------------------------------------------------- residue frames
CHI1 = {"ARG": "CG", "ASN": "CG", "ASP": "CG", "CYS": "SG", "GLN": "CG", "GLU": "CG", "HIS": "CG",
        "ILE": "CG1", "LEU": "CG", "LYS": "CG", "MET": "CG", "PHE": "CG", "PRO": "CG", "SER": "OG",
        "THR": "OG1", "TRP": "CG", "TYR": "CG", "VAL": "CG1"}
CHI2 = {"ARG": ("CG", "CD"), "ASN": ("CG", "OD1"), "ASP": ("CG", "OD1"), "GLN": ("CG", "CD"),
        "GLU": ("CG", "CD"), "HIS": ("CG", "ND1"), "ILE": ("CG1", "CD1"), "LEU": ("CG", "CD1"),
        "LYS": ("CG", "CD"), "MET": ("CG", "SD"), "PHE": ("CG", "CD1"), "PRO": ("CG", "CD"),
        "TRP": ("CG", "CD1"), "TYR": ("CG", "CD1")}


def dihedral(p0, p1, p2, p3):
    b0 = p0 - p1
    b1 = p2 - p1
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = (p3 - p2) - np.dot(p3 - p2, b1) * b1
    x = np.dot(v, w)
    y = np.dot(np.cross(b1, v), w)
    return float(np.degrees(np.arctan2(y, x)))


def chi_bin(angle):
    """g+ (0..120) -> 0, t (120..240) -> 1, g- (240..360 == -120..0) -> 2"""
    a = angle % 360.0
    return 0 if a < 120 else (1 if a < 240 else 2)


def rot_bin(resname, at):
    """at: dict atomname -> xyz. Returns 0..8 (3*chi1bin + chi2bin; a missing chi axis is bin 0), or -1 if the
    atoms needed for the chi angles are absent (residue is then skipped)."""
    if resname not in CHI1:
        return 0                                          # ALA (GLY is never used)
    if any(k not in at for k in ("N", "CA", "CB", CHI1[resname])):
        return -1
    b1 = chi_bin(dihedral(at["N"], at["CA"], at["CB"], at[CHI1[resname]]))
    b2 = 0
    if resname in CHI2:
        a, b = CHI2[resname]
        if any(k not in at for k in (a, b)):
            return -1
        b2 = chi_bin(dihedral(at["CA"], at["CB"], at[a], at[b]))
    return 3 * b1 + b2


def frame(at):
    """Backbone N-CA-C frame: origin CA, x = CA->C, z = x cross (CA->N), y = z cross x. (origin, 3x3 rows=axes)."""
    ca = at["CA"]
    x = at["C"] - ca
    x = x / np.linalg.norm(x)
    z = np.cross(x, at["N"] - ca)
    z = z / np.linalg.norm(z)
    y = np.cross(z, x)
    return ca, np.stack([x, y, z])
