"""Rename BioEmu 2's SMILES-ligand residue UNK -> LIG so score_engine.py treats it as the query ligand (gemmi sees UNK as an amino acid).
python convert_outputs.py RAW_DIR OUT_DIR   (RAW_DIR/<lig>/sample_k.cif -> OUT_DIR/<lig>/sample_k.cif; coordinates untouched)."""
import sys, shutil
from pathlib import Path
import gemmi
raw, out = Path(sys.argv[1]), Path(sys.argv[2])
for ld in sorted(p for p in raw.iterdir() if p.is_dir()):
    (out / ld.name).mkdir(parents=True, exist_ok=True)
    for f in sorted(ld.glob("sample_*.cif")):
        st = gemmi.read_structure(str(f)); st.setup_entities(); n = 0
        for ch in st[0]:
            for r in ch:
                if r.name == "UNK": r.name = "LIG"; n += 1
        assert n == 1, (f, n)
        st.make_mmcif_document().write_file(str(out / ld.name / f.name))
    for extra in ("manifest.json", "physicality.json"):
        if (ld / extra).exists(): shutil.copy(ld / extra, out / ld.name / extra)
    print(ld.name, "converted", flush=True)
