"""Shared helpers for the CYP3A4 post-mortem (FINDING 056).

Truth = 20 released cryo-EM structures (trimer, chains A/B/C, native numbering which equals
our model numbering residue-for-residue: verified 20/20 files, 100% name agreement).
A "truth copy" is one (protein chain, LIG residue) pair; the portal metric (OpenStructure
LDDT-PLI) scores a model ligand against reference ligands and keeps the best, so we
score against every copy and take the max (and also report alternative conventions).
Run scripts with `python -P` (gemmi lives in user site; -I would hide it). Truth files are
parsed as text only, never executed.
"""
from __future__ import annotations
import sys, warnings
from dataclasses import replace
from pathlib import Path
import numpy as np
import gemmi
warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from cypstruct import pose as P  # noqa: E402
from cypstruct.xengine import heme_frame  # noqa: E402

TRUTH = Path("C:/Temp/cyp_structure/cyp_truth/structures_unblinded")
POOL = Path("D:/cyp_scratch/pm/pool_drop")
SUB = Path("D:/cyp_scratch/pm/sub")
IDS = sorted(p.stem for p in TRUTH.glob("OCNT-*.pdb"))


class TruthCopy:
    def __init__(self, oc, chain, lig_resnum, cx, lig_b, lig_occ, lig_altloc):
        self.oc, self.chain, self.lig_resnum, self.cx = oc, chain, lig_resnum, cx
        self.lig_b, self.lig_occ, self.lig_altloc = lig_b, lig_occ, lig_altloc
        fe = cx.fe
        self.dmin_fe = float(np.linalg.norm(cx.lig_xyz - fe, axis=1).min()) if fe is not None else float("nan")
        self.name = f"{chain}{lig_resnum}"


def load_truth(oc: str) -> list[TruthCopy]:
    path = TRUTH / f"{oc}.pdb"
    st = gemmi.read_structure(str(path)); st.setup_entities()
    copies = []
    raw = gemmi.read_structure(str(path))
    for ch in raw[0]:
        for r in ch:
            if r.name != "LIG":
                continue
            alt = int(any(a.altloc != "\0" for a in r))
            bs = [a.b_iso for a in r]; occ = [a.occ for a in r]
            cx = P.load_structure(path, ligand_code="LIG", ligand_chain=ch.name, assembly_chain=ch.name)
            # load_structure keeps the largest LIG in the chain; override with THIS residue
            st2 = gemmi.read_structure(str(path)); st2.remove_alternative_conformations(); st2.remove_hydrogens()
            res = [x for x in st2[0][ch.name] if x.name == "LIG" and x.seqid.num == r.seqid.num][0]
            cx = replace(cx, lig_xyz=np.array([[a.pos.x, a.pos.y, a.pos.z] for a in res]),
                         lig_elem=[a.element.name for a in res])
            copies.append(TruthCopy(oc, ch.name, r.seqid.num, cx, float(np.mean(bs)), float(np.mean(occ)), alt))
    return copies


def score_vs_copy(model: P.Complex, tc: TruthCopy, smiles: str | None = None):
    """(lddt_pli, bisy_rmsd, lddt_lp, perm_ok) of a model against one truth copy."""
    ref = tc.cx
    perm = P.best_ligand_mapping(smiles or "", model, ref)
    if perm is None:
        return (float("nan"),) * 3 + (False,)
    l = float(P.lddt_pli(model, ref, lig_perm=perm))
    b = float(P.bisy_rmsd(model, ref, lig_perm=perm))
    try:
        lp = float(P.lddt_lp(model, ref))
    except Exception:
        lp = float("nan")
    return l, b, lp, True


def score_all(model, copies, smiles=None):
    out = {}
    for tc in copies:
        out[tc.name] = score_vs_copy(model, tc, smiles)
    return out


def to_heme_frame_transform(cx):
    """Rigid (R, t) taking this complex into its own heme frame (Fe origin, z = distal normal)."""
    fr = heme_frame(cx.heme_xyz, cx.heme_elem, cx.axial_sg)
    if fr is None:
        return None
    fe, n, x = fr
    y = np.cross(n, x)
    M = np.stack([x, y, n])          # rows = new axes
    return M, -(M @ fe)


# ---- two readings of LDDT-PLI (Amendment 2) -------------------------------------------
def lddt_reading(model, ref, perm, reading, radius=6.0, thr=(0.5, 1, 2, 4)):
    """reading 'repo'  = reference contacts only (repo scorer, primary; matches PXR board to 0.001).
       reading 'mdl'   = also counts model-only contacts to reference binding-site residues
                         (portal-replica CANDIDATE, unconfirmed: live-10 0.4405 vs board 0.4326)."""
    ri = {(r, a): i for i, (_c, r, a) in enumerate(ref.prot_key)}
    mi = {(r, a): i for i, (_c, r, a) in enumerate(model.prot_key)}
    shared = sorted(set(ri) & set(mi))
    if not shared:
        return float("nan")
    R = np.array([ri[k] for k in shared]); M = np.array([mi[k] for k in shared])
    resn = np.array([k[0] for k in shared])
    lr = ref.lig_xyz[perm]; lm = model.lig_xyz[:len(perm)]
    dr = np.linalg.norm(lr[:, None] - ref.prot_xyz[R][None], axis=2)
    dm = np.linalg.norm(lm[:, None] - model.prot_xyz[M][None], axis=2)
    mask = dr < radius
    if reading == "mdl":
        env = np.isin(resn, list(set(resn[mask.any(0)])))
        mask = mask | ((dm < radius) & env[None])
    if not mask.any():
        return float("nan")
    diff = np.abs(dm[mask] - dr[mask])
    return float(np.mean([(diff < t).mean() for t in thr]))


def score_pose_all(model, copies):
    """Per truth copy: dict(repo, mdl, bisy, lp, ok). Mapping by RMSD-best isomorphism (as repo)."""
    out = {}
    for tc in copies:
        ref = tc.cx
        perm = P.best_ligand_mapping("", model, ref)
        if perm is None:
            out[tc.name] = dict(repo=np.nan, mdl=np.nan, bisy=np.nan, lp=np.nan, ok=False); continue
        try:
            lp = float(P.lddt_lp(model, ref))
        except Exception:
            lp = float("nan")
        out[tc.name] = dict(repo=lddt_reading(model, ref, perm, "repo"), mdl=lddt_reading(model, ref, perm, "mdl"),
                            bisy=float(P.bisy_rmsd(model, ref, lig_perm=perm)), lp=lp, ok=True)
    return out
