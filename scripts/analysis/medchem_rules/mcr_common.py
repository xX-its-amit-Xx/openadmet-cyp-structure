"""Shared definitions for the med-chem rule catalogue: SMARTS, strata, 2D classifier.

Everything 2D here is computable on a blind SMILES. Nothing reads a structure.
"""
from __future__ import annotations
import sys
from pathlib import Path
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors, Lipinski

RDLogger.DisableLog("rdApp.*")
REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "src"))
from cypstruct.chem import coordinating_atoms  # noqa: E402

OUT = REPO / "data" / "processed" / "medchem_rules"


def P(s):
    m = Chem.MolFromSmarts(s)
    assert m is not None, s
    return m


# ---- motif SMARTS ---------------------------------------------------------
MBI = {
    "methylenedioxyphenyl": P("c1cc2OCOc2cc1"),
    "terminal_alkyne": P("[CX2;H1]#[CX2]"),
    "furan": P("c1ccoc1"),
    "thiophene": P("c1ccsc1"),
    "hydrazine": P("[NX3][NX3]"),
    "alkylamine_nitroso": P("[NX3;H0,H1;!$(N-[C,S]=[O,S,N]);!$(N-a);!$(N-N)]([CH3,CH2])"),  # WEAK, never primary
}
STRICT_MBI = ["methylenedioxyphenyl", "terminal_alkyne", "furan", "thiophene", "hydrazine"]
ACID = [P("[CX3](=O)[OX2H1,OX1-]"), P("c1nn[nH]n1"), P("c1nnn[nH]1"), P("C(=O)[NH]S(=O)(=O)"),
        P("[SX4,PX4](=O)(=O)[OX2H1,OX1-]"), P("P(=O)([OH])")]
BASIC_AMINE = P("[NX3;H0,H1,H2;!$(N-[C,S,P]=[O,S,N]);!$(N-a);!$(N-[#7,#8]);!$(N-C#N)]([CX4])")
STEROID_ANY = P("[#6]1~[#6]~[#6]~[#6]2~[#6](~[#6]1)~[#6]~[#6]~[#6]1~[#6]~2~[#6]~[#6]~[#6]2~[#6]~[#6]~[#6]~[#6]~1~2")
AMIDE = P("C(=O)[NX3]")
SULFONAMIDE = P("S(=O)(=O)[NX3]")
ARYL_ETHER = P("[CH3,CH2][OX2]c")
# labile-site tiers (SMARTCyp-style reasoning; tier ORDER is folk, unverified)
SOM_T1 = P("[CX4;H1,H2,H3;$(C-[OX2]),$(C-[NX3;!$(N-C=O);!$(N-S(=O)=O)])]")   # O-/N-dealkylation carbons
SOM_T1S = P("[CX4;H1,H2,H3;$(C-[NX3;$(N-C=O)])]")  # amide N-alkyl (slower)
SOM_T2 = P("[CX4;H1,H2,H3;$(C-a),$(C-C=C)]")        # benzylic / allylic
SOM_T3 = P("[cH;$(c1ccc([OX2,NX3])cc1),$(c1cc([OX2,NX3])ccc1)]")  # activated aromatic CH
SOM_S = P("[SX2;!$(S-a);!a]")                       # thioether S
SOM_N = P("[NX3;H0;!$(N-[C,S]=[O,S,N]);!$(N-a);!a]")   # tertiary alkylamine N
SOM_T4 = P("[CX4;H1,H2,H3]")                        # any other sp3 C-H


def match_idx(mol, patt, which=0):
    return sorted({m[which] for m in mol.GetSubstructMatches(patt)})


def som_tiers(mol):
    """dict atom_idx -> tier (1 best .. 4)."""
    t = {}
    for tier, patt in ((1, SOM_T1), (1.5, SOM_T1S), (2, SOM_T2), (3, SOM_T3), (4, SOM_T4)):
        for i in match_idx(mol, patt):
            t.setdefault(i, tier)
    for i in match_idx(mol, SOM_S):
        t[i] = 2.5
    for i in match_idx(mol, SOM_N):
        t.setdefault(i, 3.5)
    return t


def largest_fused_arom(mol):
    ri = mol.GetRingInfo()
    rings = [set(r) for r in ri.AtomRings() if all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in r)]
    best = 0
    seen = [False] * len(rings)
    for s in range(len(rings)):
        if seen[s]:
            continue
        comp, stack = 0, [s]
        seen[s] = True
        while stack:
            k = stack.pop()
            comp += 1
            for j in range(len(rings)):
                if not seen[j] and len(rings[k] & rings[j]) >= 2:
                    seen[j] = True
                    stack.append(j)
        best = max(best, comp)
    return best


def max_ring(mol):
    return max([len(r) for r in mol.GetRingInfo().AtomRings()] + [0])


def alpha_subst(mol, donor_idx):
    """Non-ring-path substituents on the two alpha atoms of an aromatic N donor (true ortho hindrance).
    NB: coordinating_atoms().steric_neighbors counts BETA (meta) substituents too; this does not."""
    a = mol.GetAtomWithIdx(donor_idx)
    rings = [set(r) for r in mol.GetRingInfo().AtomRings() if donor_idx in r]
    ring = min(rings, key=len) if rings else set()
    sub = 0
    for nb in a.GetNeighbors():
        for nn in nb.GetNeighbors():
            if nn.GetIdx() != donor_idx and nn.GetIdx() not in ring:
                sub += 1
    return sub


def describe(smiles):
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None
    heavy = m.GetNumHeavyAtoms()
    d = coordinating_atoms(m, top_k=3)
    arom_donors = [x for x in d if x.aromatic]
    best = d[0] if d else None
    adon = arom_donors[0] if arom_donors else None
    allc = [x for x in coordinating_atoms(m, top_k=20) if x.aromatic and x.prior >= 0.6]
    for x in allc:
        x.a = alpha_subst(m, x.atom_idx)
    n_unh = sum(1 for x in allc if x.a == 0)
    donor_class = "none" if not allc else ("unhindered" if n_unh else "hindered_only")
    return dict(
        alpha_subst=alpha_subst(m, adon.atom_idx) if adon else -1,
        n_arom_cand=len(allc), n_unhindered_cand=n_unh, donor_class=donor_class,
        smiles=smiles, heavy=heavy, mw=Descriptors.MolWt(m), clogp=Crippen.MolLogP(m),
        tpsa=rdMolDescriptors.CalcTPSA(m), hbd=Lipinski.NumHDonors(m),
        rotb=rdMolDescriptors.CalcNumRotatableBonds(m),
        n_arom_rings=rdMolDescriptors.CalcNumAromaticRings(m), fsp3=rdMolDescriptors.CalcFractionCSP3(m),
        fused_arom=largest_fused_arom(m), max_ring=max_ring(m), n_amide=len(m.GetSubstructMatches(AMIDE)),
        donor_pattern=best.pattern if best else "", donor_score=round(best.score, 3) if best else 0.0,
        donor_idx=best.atom_idx if best else -1, donor_crowd=best.steric_neighbors if best else -1,
        has_arom_donor=bool(arom_donors),
        mbi=";".join(k for k in STRICT_MBI if m.HasSubstructMatch(MBI[k])),
        mbi_weak=m.HasSubstructMatch(MBI["alkylamine_nitroso"]),
        acid=any(m.HasSubstructMatch(a) for a in ACID),
        basic_amine=m.HasSubstructMatch(BASIC_AMINE),
        steroid=m.HasSubstructMatch(STEROID_ANY),
        sulfonamide=m.HasSubstructMatch(SULFONAMIDE), aryl_ether=m.HasSubstructMatch(ARYL_ETHER),
        charge_perm=any(a.GetFormalCharge() != 0 and
                        not any(n.GetFormalCharge() == -a.GetFormalCharge() for n in a.GetNeighbors())
                        for a in m.GetAtoms()),
    )


STRATA = ["S1_typeII_Ndonor", "S2_typeI_substrate", "S3_macro_peptidomimetic", "S4_planar_polyaromatic",
          "S5_steroid_lipophilic", "S6_charged_acidic", "S7_mech_based_inactivator"]


def classify(rec):
    """Primary stratum by priority; deterministic, 2D only."""
    if rec["mw"] >= 600 or rec["max_ring"] >= 12 or (rec["n_amide"] >= 3 and rec["heavy"] >= 35):
        return "S3_macro_peptidomimetic"
    if rec["n_arom_cand"] > 0:
        return "S1_typeII_Ndonor"
    if rec["mbi"]:
        return "S7_mech_based_inactivator"
    if rec["acid"] or rec["charge_perm"]:
        return "S6_charged_acidic"
    if rec["steroid"]:
        return "S5_steroid_lipophilic"
    if rec["fused_arom"] >= 3 or (rec["n_arom_rings"] >= 3 and rec["fsp3"] < 0.15):
        return "S4_planar_polyaromatic"
    return "S2_typeI_substrate"


def chemotype(rec):
    if rec["sulfonamide"]:
        return "sulfonamide"
    if rec["basic_amine"]:
        return "basic_amine"
    if rec["aryl_ether"]:
        return "aryl_ether_or_NMe"
    if rec["n_amide"]:
        return "amide"
    return "other_lipophilic"
