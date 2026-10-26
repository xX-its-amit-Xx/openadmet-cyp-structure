"""T4 step 0: reproduce the incumbent medoid number from the shipped xeng column + scored poses."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src"))
from cypstruct import xengine as X
ps = pd.read_csv(ROOT / "data/processed/poses_scored_val87b.csv")
print(ps.arm.value_counts().to_dict())
u = ps[ps.arm == "unsteered"][["ligand", "sample", "lddt_pli", "cls"]]
xe = pd.read_csv(ROOT / "data/processed/xeng_val87b.csv")
d = xe.merge(u, on=["ligand", "sample"], how="inner"); print(len(xe), len(u), len(d), d.ligand.nunique(), d.lddt_pli.isna().sum())
sel = X.select(d)
rand = d.groupby("ligand").lddt_pli.mean(); orc = d.groupby("ligand").lddt_pli.max()
s = sel.set_index("ligand").lddt_pli
print("random %.4f oracle %.4f selected %.4f gain %+.4f" % (rand.mean(), orc.mean(), s.mean(), s.mean() - rand.mean()))
