"""A6: write a BioEmu-named topology CIF (atom names + ligand bonds, UNK residue) per ligand WITHOUT any sampling, via the same code path as bioemu2.cli._write_propagation_output.
Run on Explorer in the bioemu2 venv:  python make_templates.py lig.json OUT_DIR   -> OUT_DIR/<lig>/sample_0.cif (same layout as the A4 raw samples used by prep_propagate_inputs.py)."""
import sys, json, os
from pathlib import Path
sys.path.insert(0, os.environ.get("BE", "/scratch/shenoy.am/engines/bioemu2"))
from run_bioemu2 import build_system, read_cyp3a4, FASTA
from bioemu2.structure import AllAtomStructure
from bioemu2.sampling import save_topology_cif
seq = read_cyp3a4(FASTA); out = Path(sys.argv[2])
for lig, smi in json.load(open(sys.argv[1])).items():
    system = build_system(seq, smi); st = AllAtomStructure.from_system(system, mode="equilibrium", contacts=None)
    (out / lig).mkdir(parents=True, exist_ok=True); save_topology_cif(st, system, st.coords, out / lig / "sample_0.cif"); print(lig, "ok", flush=True)
