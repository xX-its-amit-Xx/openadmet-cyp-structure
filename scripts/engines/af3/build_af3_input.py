"""Build an AlphaFold3 input JSON (alphafoldserver-free, data pipeline skipped) for CYP3A4 + HEM + ligand.

UNTESTED against a real AF3 install (no weights were obtainable; see report). Schema follows
google-deepmind/alphafold3 docs/input.md (dialect "alphafold3", version 2):
  protein A: unpairedMsa supplied (A3M text), pairedMsa "", templates []  -> no database search
  ligand B = CCD HEM, ligand C = SMILES
  bondedAtomPairs: [["A",442,"SG"],["B",1,"FE"]]  (Cys442 SG -- heme Fe)
Usage: python build_af3_input.py ligands.json out_dir [--seeds 1 2 ...]   (ligands.json = {id: smiles})
"""
import argparse, json, pathlib

REPO = pathlib.Path(__file__).resolve().parents[3]

def cyp3a4_seq():
    rec = (REPO / "data/external/cyp_sequences.fasta").read_text().split(">")[1]
    return "".join(rec.split("\n")[1:]).strip()

def build(name, smiles, seeds, a3m):
    seq = cyp3a4_seq()
    assert seq[441] == "C", "construct numbering: residue 442 must be Cys"
    return {
        "name": name, "dialect": "alphafold3", "version": 2, "modelSeeds": seeds,
        "sequences": [
            {"protein": {"id": "A", "sequence": seq, "unpairedMsa": a3m, "pairedMsa": "", "templates": []}},
            {"ligand": {"id": "B", "ccdCodes": ["HEM"]}},
            {"ligand": {"id": "C", "smiles": smiles}},
        ],
        "bondedAtomPairs": [[["A", 442, "SG"], ["B", 1, "FE"]]],
    }

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("ligands"); ap.add_argument("out_dir")
    ap.add_argument("--seeds", type=int, nargs="+", default=[1])
    ap.add_argument("--a3m", default=str(REPO / "data/reference/cyp3a4.a3m"))
    a = ap.parse_args()
    a3m = pathlib.Path(a.a3m).read_text()
    out = pathlib.Path(a.out_dir); out.mkdir(parents=True, exist_ok=True)
    for k, smi in json.loads(pathlib.Path(a.ligands).read_text()).items():
        (out / f"{k}.json").write_text(json.dumps(build(k, smi, a.seeds, a3m)))
