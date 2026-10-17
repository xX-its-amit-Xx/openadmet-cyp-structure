"""Step 0b: BioLiP2 ligand-site table with the prereg exclusions.
    python s0_sites.py <work_dir>     (needs biolip_all.parquet from the raw BioLiP.txt.gz and ccd_*.parquet)
Exclusions (PREREG): non-organic (no carbon), <8 or >60 heavy atoms, sugars (CCD type *saccharide*),
crystallisation additives (common.ADDITIVES), nucleic-acid / peptide pseudo-ligands."""
import sys, json
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from common import ADDITIVES

W = Path(sys.argv[1])
d = pd.read_parquet(W / "biolip_all.parquet")
meta = pd.read_parquet(W / "ccd_meta.parquet").drop_duplicates("code").set_index("code")
ok_codes = set(pd.read_parquet(W / "ccd_atomclass.parquet")["code"].unique())
log = {"biolip_rows": int(len(d)), "biolip_entries": int(d.pdb.nunique())}
step = lambda name, m: (log.__setitem__(name, int(m.sum())), None)
pseudo = d.code.isin(["rna", "dna", "peptide"])
log["drop_nucleic_peptide"] = int(pseudo.sum())
d = d[~pseudo]
add = d.code.isin(ADDITIVES)
log["drop_additive"] = int(add.sum())
d = d[~add]
sug = d.code.map(lambda c: ("saccharide" in str(meta.type.get(c, "")).lower()))
log["drop_sugar"] = int(sug.sum())
d = d[~sug]
nm = ~d.code.isin(ok_codes)
log["drop_inorganic_or_size_or_unknown"] = int(nm.sum())
d = d[~nm].copy()
d["res"] = pd.to_numeric(d.res, errors="coerce")
d["site"] = d.pdb + "_" + d.chain + "_" + d.code + "_" + d.lchain + "_" + d.lserial
log["sites_kept"] = int(len(d)); log["entries_kept"] = int(d.pdb.nunique()); log["codes_kept"] = int(d.code.nunique())
d.drop(columns=["bsres"]).to_parquet(W / "sites.parquet")
json.dump(log, open(W / "sites_log.json", "w"), indent=1)
print(json.dumps(log, indent=1))
print(d.code.value_counts().head(25).to_string())
