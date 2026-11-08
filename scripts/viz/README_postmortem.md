# CYP3A4 post-mortem page (FINDING 056)

Static page: overview table, residue error map, per-ligand 3D inspector (truth / submitted / pool oracle / top-entry scores only), before/after for the F/G loop and Arg212, Phe213, Phe215, Phe304, Ile369.

Regenerate (needs the structure bundles, which are NOT in the repo; they come from `scripts/postmortem/pm_bundle.py` and live in `D:/cyp_scratch/cyp_postmortem/<ligand>/`):

    python scripts/viz/build_postmortem.py --bundles D:/cyp_scratch/cyp_postmortem --out D:/cyp_scratch/dashboard_pm

Output folder (about 55 MB: 40 MB full PDBs for the download links, 13 MB pocket-trimmed viewer data) is self-contained; open `postmortem.html` directly (file://) or serve the folder statically. The only runtime network fetch is 3Dmol.js 2.4.2 from jsdelivr. Structure copies are deliberately not committed.
Tables are read from `data/processed/postmortem/`. Top-entry panel is scores only; other teams' poses are not public.
