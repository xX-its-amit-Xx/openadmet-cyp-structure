"""Index composition (caveat table).  python s6_composition.py <work_dir>"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from prior import *
W = Path(sys.argv[1])
rec, st = load_records(W); st = attach_flags(st, W)
sj = pd.read_parquet(W / "sites.parquet", columns=["pdb", "chain", "code", "lchain", "lresnum", "ec", "uniprot"])
sj["pdb"] = sj.pdb.str.lower(); sj["lres"] = sj.lresnum.str.strip()
sj = sj.drop_duplicates(["pdb", "lchain", "lres", "code"])
st = st.merge(sj[["pdb", "lchain", "lres", "code", "ec"]], on=["pdb", "lchain", "lres", "code"], how="left")
ec = st.ec.fillna("").str.strip().str[:1]
ec = ec.where(ec.isin(list("123456")), "none/unannotated")
names = {"1": "oxidoreductase", "2": "transferase", "3": "hydrolase", "4": "lyase", "5": "isomerase", "6": "ligase"}
ec = ec.map(lambda x: names.get(x, x))
st["ecname"] = ec
cof = {"HEM", "HEC", "HEA", "HEB", "PEB", "PCB", "FAD", "FMN", "NAD", "NAP", "NDP", "NAI", "ADP", "ATP", "ANP", "AGS", "GDP", "GTP", "GNP", "AMP", "COA", "SAM", "SAH", "PLP", "TPP", "H4B", "BCL", "CLA", "CHL", "BLA", "RET"}
st["cofactor"] = st.code.isin(cof)
out = dict(
    ec_unweighted=(st.ecname.value_counts(normalize=True).round(4)).to_dict(),
    ec_cluster_weighted=(st.groupby("ecname").w.sum() / st.w.sum()).round(4).to_dict(),
    cofactor_like_unweighted=float(st.cofactor.mean()), cofactor_like_weighted=float((st.w * st.cofactor).sum() / st.w.sum()),
    heme_unweighted=float(st.code.isin(["HEM", "HEC", "HEA", "HEB"]).mean()),
    top_codes_weighted=(st.groupby("code").w.sum().sort_values(ascending=False).head(15) / st.w.sum()).round(4).to_dict(),
    n_clusters=int(st.cluster.nunique()), max_cluster_sites=int(st.groupby("cluster").size().max()),
    year_median=float(st.year.median()), frac_year_ge_2023=float((st.year >= 2023).mean()),
    class_share_of_records={CLASSES[k]: float(v) for k, v in zip(range(NC), np.bincount(rec["k"], minlength=NC) / len(rec["k"]))},
    class_share_weighted={CLASSES[k]: float(v) for k, v in zip(range(NC), np.bincount(rec["k"], weights=st.w.values[rec["site"]], minlength=NC) / st.w.values[rec["site"]].sum())},
    residue_share_of_records={AA[k]: round(float(v), 4) for k, v in zip(range(NAA), np.bincount(rec["r"], minlength=NAA) / len(rec["r"]))},
    sites_per_ligand_median_atoms=float(st.nat.median()),
    resolution_median=float(st.resn[st.resn > 0].median()), frac_nmr_or_nores=float((st.resn <= 0).mean()),
    sites_removed_fam_nr=int(st.fam_nr.sum()), sites_removed_fam_p450=int(st.fam_p450.sum()))
json.dump(out, open(W / "results" / "composition.json", "w"), indent=1)
print(json.dumps(out, indent=1))
