"""Step 1: family-exclusion flags per ENTRY and 30%-identity cluster per chain.
Entry is family-P450 if any BioLiP chain has (a) >=30% identity / >=50% query coverage hit to CYP3A4 (mmseqs) or
(b) UniProt accession in Pfam PF00067.  Entry is family-NR if any chain hits the PXR LBD or is in PF00104/PF00105.
Outputs entry_flags.parquet (pdb, fam_p450, fam_nr) and chain_cluster.parquet (pdb, chain, cluster)."""
import sys, pandas as pd
from pathlib import Path
W = Path(sys.argv[1])
ch = pd.read_parquet(W / "chains_all.parquet")
hits = pd.read_csv(W / "mm/fam_hits.m8", sep="\t", header=None, names=["q", "t", "pid", "qc", "tc", "e"])
clu = pd.read_csv(W / "mm/clu_cluster.tsv", sep="\t", header=None, names=["rep", "sid"])
ch = ch.merge(clu, on="sid", how="left")
pf = lambda n: set(open(W / f"fam/{n}.txt").read().split())
p450, nr = pf("PF00067"), pf("PF00104") | pf("PF00105")
ch["uni"] = ch.uniprot.str.strip().str.upper()
ch["h_cyp"] = ch.sid.isin(set(hits[hits.q == "cyp3a4"].t)) | ch.uni.isin(p450)
ch["h_nr"] = ch.sid.isin(set(hits[hits.q == "pxr_lbd"].t)) | ch.uni.isin(nr)
ch["h_cyp_seq"] = ch.sid.isin(set(hits[hits.q == "cyp3a4"].t)); ch["h_nr_seq"] = ch.sid.isin(set(hits[hits.q == "pxr_lbd"].t))
e = ch.groupby("pdb").agg(fam_p450=("h_cyp", "any"), fam_nr=("h_nr", "any")).reset_index()
e["pdb"] = e.pdb.str.lower()
e.to_parquet(W / "entry_flags.parquet")
ch[["pdb", "chain", "rep"]].rename(columns={"rep": "cluster"}).to_parquet(W / "chain_cluster.parquet")
print("entries", len(e), "P450 entries", int(e.fam_p450.sum()), "NR entries", int(e.fam_nr.sum()))
print("chains: seq-hit cyp", int(ch.h_cyp_seq.sum()), "pfam-only cyp", int((ch.h_cyp & ~ch.h_cyp_seq).sum()),
      "| seq-hit nr", int(ch.h_nr_seq.sum()), "pfam-only nr", int((ch.h_nr & ~ch.h_nr_seq).sum()))
print("clusters", ch.rep.nunique(), "unique seqs", ch.sid.nunique())
