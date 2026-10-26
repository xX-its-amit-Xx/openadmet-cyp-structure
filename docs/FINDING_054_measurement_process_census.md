# FINDING 054 - measurement-process census (T2): NOT TESTABLE, the public CYP3A4 set contains zero cryo-EM entries (G0 FAIL)

Pre-registered as T2 in `docs/PREREG_inductive_bias_sweep.md` (gates frozen before the run). Code `scripts/sweep/t2_census.py`; table `data/processed/sweep/t2_method_census.csv`.

## Status
**G0 FAILED: 0 cryo-EM entries (rule needed >= 5 with a bound non-solvent, non-heme ligand).** By the frozen rule T2 stops here. **This is data absence, not a negative result:** the F/G-loop CA comparison and pocket-opening proxy were not run, because there is nothing to compare against. No claim is made about whether a crystal-to-cryo-EM pocket shift exists.

## Counts
- 116 unique PDB ids in `data/processed/cyp3a4_reference_geometry.parquet` (151 chain rows). All 116 mmCIFs present in `data/reference/rcsb/`.
- `_exptl.method` read from each deposited file: **X-RAY DIFFRACTION 116 / 116**; electron microscopy 0; other 0.
- Entries with at least one non-solvent, non-heme HETATM residue (frozen-in-script solvent/additive exclusion list): 109 X-ray, 0 cryo-EM.

## Consequences
- The ligand-overlap question (how cryo-EM ligands relate to the 87 validation ligands) cannot be answered: no cryo-EM ligand exists in the local reference set. Nothing was scored.
- The candidate explanation for the 0.13 gap between our 0.527 validation estimate and the 0.395 plain-Boltz leaderboard baseline (a crystal-to-cryo-EM pocket shift) stays untested, not refuted.
- The reference set was harvested before the OpenADMET cryoEM structures were released, and the challenge's ligand-bound cryoEM models are not in it. T2 becomes testable only when such entries are deposited in the PDB and added to the harvest (re-run `scripts/sweep/t2_census.py` after refreshing the reference table); the threshold of 5 would then apply unchanged.

## Caveats
- The census covers only entries in the harvested table; it does not query RCSB for newer CYP3A4 cryo-EM depositions, which would be the next step (and would be a change to the data, not to the gate).
- The method label is read from the deposited file only, per the prereg.
