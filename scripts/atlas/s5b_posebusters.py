"""W9 step 5b: the organisers' PoseBusters gate (the repo's own `_pb_one`) on truths (CYP3A4 20, PXR 184) and the PXR pool (CYP3A4 pool PB is already on disk).
Resumable, single process.  python -P scripts/atlas/s5b_posebusters.py [max_seconds]"""
import sys, time, csv
sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent)); sys.path.insert(0, str(__import__("pathlib").Path(__file__).parents[1] / "submit"))
from common import *
from submission_audit import _pb_one
from posebusters import PoseBusters
from rdkit import RDLogger; RDLogger.DisableLog("rdApp.*")
TMP = SC / "pb_tmp"; TMP.mkdir(exist_ok=True); OUTF = SC / "pb_results.csv"
budget = float(sys.argv[1]) if len(sys.argv) > 1 else 1e9; t0 = time.time()
done = set()
if OUTF.exists():
    d = pd.read_csv(OUTF); done = set(zip(d.kind, d.id, d.pose))
else:
    OUTF.write_text("kind,challenge,id,pose,status,n_failed,failed\n")
pb = PoseBusters(config="dock")
nb = pd.read_csv("D:/cyp_scratch/cyp_truth/cyp-challenge-TEST-BLINDED_structures.csv").set_index("Molecule_Name").SMILES.to_dict()
mf = pd.read_csv("D:/cyp_scratch/pxr_post/manifest.csv").drop_duplicates("sid").set_index("sid").smiles.to_dict()
pg = pd.read_csv(ROOT / "data/processed/postmortem/per_ligand.csv")
jobs = []
for _, r in pg.iterrows(): jobs.append(("truth", "CYP3A4", r["id"], r["id"], CYP_TRUTH / f"{r['id']}.pdb", r.primary_copy[0], int(r.primary_copy[1:]), nb[r["id"]]))
for p in sorted(PXR_GT.glob("x*.pdb")): jobs.append(("truth", "PXR", p.stem, p.stem, p, None, None, mf.get(p.stem)))
PP = pd.read_csv(ROOT / "data/processed/pxr_post/pool_scores.csv"); PP = PP[~PP.model.isin(["boltz1", "decaf"]) & PP.lddt_pli.notna()]
for _, b in PP.iterrows(): jobs.append(("pool", "PXR", b.sid, b.model, PXR_POOL / f"{b.model}__{b.sid.upper()}.pdb", None, None, mf.get(b.sid)))

def write_tmp(kind, path, chain, num):
    st = gemmi.read_structure(str(path)); st.remove_alternative_conformations(); st.setup_entities()
    if kind == "truth":
        if chain is None: chain = next(c.name for c in st[0] if any(r.name == "LIG" for r in c))
        m = gemmi.Model("1"); c = gemmi.Chain("A")
        src = st[0][chain]; ligs = [r for r in src if r.name == "LIG" and (num is None or r.seqid.num == num)]; lig = max(ligs, key=len)
        for r in src:
            if is_aa(r) or r.name == "HEM": c.add_residue(r)
        l2 = gemmi.Chain("L"); lr = gemmi.Residue(); lr.name = "LIG"; lr.seqid.num = 1
        for a in lig: lr.add_atom(a)
        l2.add_residue(lr); m.add_chain(c); m.add_chain(l2); s2 = gemmi.Structure(); s2.add_model(m)
    else:
        m = gemmi.Model("1"); c = gemmi.Chain("A"); l2 = gemmi.Chain("L"); lr = gemmi.Residue(); lr.name = "LIG"; lr.seqid.num = 1
        for r in st[0]["A"]:
            if is_aa(r): c.add_residue(r)
        for ch in st[0]:
            for r in ch:
                if not is_aa(r) and r.name not in ("HOH", "WAT") and len(lr) == 0:
                    for a in r: lr.add_atom(a)
        l2.add_residue(lr); m.add_chain(c); m.add_chain(l2); s2 = gemmi.Structure(); s2.add_model(m)
    out = TMP / "x.pdb"; s2.write_pdb(str(out)); return out

n = 0
with open(OUTF, "a", newline="") as fh:
    w = csv.writer(fh)
    for kind, chal, sid, pose, path, chain, num, smi in jobs:
        if (kind, sid, pose) in done: continue
        if time.time() - t0 > budget: break
        try:
            tmp = write_tmp(kind, path, chain, num); r = _pb_one(pb, tmp, smi)
            w.writerow([kind, chal, sid, pose, r.get("status"), r.get("n_failed"), r.get("failed")])
        except Exception as ex:
            w.writerow([kind, chal, sid, pose, "error_" + type(ex).__name__, "", repr(ex)[:80]])
        n += 1
        if n % 25 == 0: fh.flush(); print(n, round(time.time() - t0), flush=True)
print("this run", n, "jobs total", len(jobs))
