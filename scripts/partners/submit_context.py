"""PREREG_designed_context.md stage P1: co-fold CYP3A4 in partner contexts on OpenProtein (protenix_v2, uploaded MSA, A2b recipe).
python scripts/partners/submit_context.py MODE --csv ligands.csv --tag TAG [--n N]
MODE: dimer (2 x [CYP3A4 + heme + ligand]); trimer (3 x ...; needs a self-hosted engine, OpenProtein caps total protein length at 1400); b5 (CYP3A4 + heme + ligand + cytochrome b5 1-104); porfmn (CYP3A4 + heme + ligand + POR FMN domain 66-231).
Password comes from OPENPROTEIN_PASS in the environment, never from a file. The CYP3A4 chain is always chain A with heme H and ligand L, so the scorer sees the same names as in the monomer pool."""
import sys, argparse
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "scripts" / "cofold"))
import openprotein_cofold as o
B5 = "MAEQSDEAVKYYTLEEIQKHNHSKSTWLILHHKVYDLTKFLEEHPGGEEVLREQAGGDATENFEDVGHSTDAREMSKTFIIGELHPDDRPKLNKPPETLITTIDSSSSWWTNWVIPA"[:104]
POR = ("MGDSHVDTSSTVSEAVAEEVSLFSMTDMILFSLIVGLLTYWFLFRKKKEEVPEFTKIQTLTSSVRESSFVEKMKKTGRNIIVFYGSQTGTAEEFANRLSKDAHRYGMRGMSADPEEYDLADLSSLPEIDNALVVFCMATYGEGDPTDNAQDFYDWLQETDVDLSGVKFAVFGLGNKTYEHFNAMGKYVDKRLEQLGAQRIFELGLGDDDGNLEEDFITWREQFWPAVCEHFGVEATGEESSIRQYELVVHTDIDAAKVYMGEMGRLKSYENQKPPFDAKNPFLAAVTTNRKLNQGTERHL"
       "MHLELDISDSKIRYESGDHVAVYPANDSALVNQLGKILGADLDVVMSLNNLDEESNKKHPFPCPTSYRTALTYYLDITNPPRTNVLYELAQYASEPSEQELLRKMASSSGEGKELYLSWVVEARRHILAILQDCPSLRPPIDHLCELLPRLQARYYSIASSSKVHPNSVHICAVVVEYETKAGRINKGVATNWLRAKEPAGENGGRALVPMFVRKSQFRLPFKATTPVIMVGPGTGVAPFIGFIQERAWLRQQGKEVGETLLYYGCRRSDEDYLYREELAQFHRDGALTQLNVAFSREQSHKVYVQHLLKQDREHLWKLIEGGAHIYVCGDARNMARDVQNTFYDIVAELGAMEHAQAVDYIKKLMTKGRYSLDVWS")[65:231]
ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=["dimer", "trimer", "b5", "porfmn"]); ap.add_argument("--csv", required=True)
ap.add_argument("--tag", required=True); ap.add_argument("--n", type=int, default=0); ap.add_argument("--replicates", type=int, default=10); a = ap.parse_args()
def build(seq, smiles, msa=None):
    from openprotein.molecules.chains import Ligand
    from openprotein.molecules.complex import Complex
    from openprotein.molecules.protein import Protein
    def prot(s, m):
        p = Protein.from_expr(s); p.set_msa(m if m is not None else Protein.NullMSA); return p
    cx = Complex(); cx.set_chain("A", prot(seq, msa)); cx.set_chain("H", Ligand(ccd="HEM")); cx.set_chain("L", Ligand(smiles=smiles))
    if a.mode in ("dimer", "trimer"):
        for p, h, l in ((("B", "I", "M"), ("C", "J", "N")) if a.mode == "trimer" else (("B", "I", "M"),)):
            cx.set_chain(p, prot(seq, msa)); cx.set_chain(h, Ligand(ccd="HEM")); cx.set_chain(l, Ligand(smiles=smiles))
    elif a.mode == "b5":
        cx.set_chain("P", prot(B5, None)); cx.set_chain("Q", Ligand(ccd="HEM"))   # b5 carries its own heme
    else:
        cx.set_chain("P", prot(POR, None)); cx.set_chain("Q", Ligand(ccd="FMN"))
    return cx
o.build_complex = build
df = o.ligand_set(a.n or None, csv=a.csv)
print(o.submit("protenix_v2", df, samples=1, tag=a.tag, batch=1, replicates=a.replicates))
