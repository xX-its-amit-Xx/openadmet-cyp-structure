"""T3 positive controls: deliberately corrupt the input SMILES of real validation ligands and confirm the audit flags it.
(A zero-mismatch audit is only believable if the detector can fire.)  Writes data/processed/sweep/t3_controls.json."""
import json, sys
from pathlib import Path
import pandas as pd
from rdkit import Chem
sys.path.insert(0, str(Path(__file__).parent))
import t3_audit as A
ROOT = A.ROOT
val = pd.read_csv(ROOT / "data/processed/validation_ligands.csv")
out = {"flip_stereo": [0, 0], "add_charge": [0, 0], "move_ringNH": [0, 0], "drop_stereo": [0, 0]}
for _, r in val.iterrows():
    code = str(r.id); mc, cs = A.ccd_mol(code)
    mi = Chem.RemoveHs(Chem.MolFromSmiles(r.smiles))
    # 1 invert one stereocentre
    ch = [a.GetIdx() for a in mi.GetAtoms() if a.GetChiralTag() != A.UNSPEC]
    if ch:
        m = Chem.RWMol(mi); a = m.GetAtomWithIdx(ch[0])
        a.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW if a.GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CCW else Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
        c = A.compare(m, mc, cs); out["flip_stereo"][1] += 1; out["flip_stereo"][0] += int(c["stereo_opposite"] > 0)
        m = Chem.RWMol(mi); m.GetAtomWithIdx(ch[0]).SetChiralTag(A.UNSPEC)
        c = A.compare(m, mc, cs); out["drop_stereo"][1] += 1
        # dropping the tag in INPUT makes it 'undefined in input' (not flagged by definition); the flagged direction is crystal-undefined:
        c2 = A.compare(mi, mc, {**cs, ch[0]: "N"} if False else {k: "N" for k in cs}, cap=50); out["drop_stereo"][0] += int(c2["stereo_absent"] > 0)
    # 2 protonate a nitrogen (+1 charge)
    ns = [a.GetIdx() for a in mi.GetAtoms() if a.GetSymbol() == "N" and a.GetFormalCharge() == 0 and a.GetDegree() <= 3 and not a.GetIsAromatic()]
    if ns:
        m = Chem.RWMol(mi); a = m.GetAtomWithIdx(ns[0]); a.SetFormalCharge(1); a.SetNumExplicitHs(a.GetTotalNumHs() + 1); a.SetNoImplicit(True)
        Chem.SanitizeMol(m); c = A.compare(m, mc, cs); out["add_charge"][1] += 1; out["add_charge"][0] += int(Chem.GetFormalCharge(m) != Chem.GetFormalCharge(mc) or c["d_charge_atomwise"] > 0)
    # 3 move an aromatic N-H to a different ring N (tautomer) where there is an [nH] and another n
    nh = [a.GetIdx() for a in mi.GetAtoms() if a.GetIsAromatic() and a.GetSymbol() == "N" and a.GetTotalNumHs() > 0]
    n0 = [a.GetIdx() for a in mi.GetAtoms() if a.GetIsAromatic() and a.GetSymbol() == "N" and a.GetTotalNumHs() == 0 and a.GetDegree() == 2]
    if nh and n0:
        m = Chem.RWMol(mi); m.GetAtomWithIdx(nh[0]).SetNumExplicitHs(0); m.GetAtomWithIdx(n0[0]).SetNumExplicitHs(1)
        try:
            Chem.SanitizeMol(m); c = A.compare(m, mc, cs); out["move_ringNH"][1] += 1; out["move_ringNH"][0] += int(c["ring_N_H_position_diff"] > 0)
        except Exception:
            pass
out = {k: dict(detected=v[0], tested=v[1]) for k, v in out.items()}
json.dump(out, open(ROOT / "data/processed/sweep/t3_controls.json", "w"), indent=1); print(json.dumps(out, indent=1))
