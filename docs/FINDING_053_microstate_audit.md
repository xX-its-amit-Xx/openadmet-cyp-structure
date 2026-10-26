# FINDING 053 - the 87 validation ligands were fed to the engines in the crystal's own microstate: T3 is NOT MATERIAL (G0: 0 of 87 mismatch, bar was 9)

Pre-registered as experiment T3 in `docs/PREREG_inductive_bias_sweep.md`. Code `scripts/sweep/t3_audit.py` (audit) and `scripts/sweep/t3_controls.py` (positive controls); tables `data/processed/sweep/t3_audit.csv`, `t3_audit_summary.json`, `t3_controls.json`. Validation ligands only; no test-ligand SMILES were read.

## Status
**G0 FAILED to find a problem: NOT MATERIAL, the idea stops.** Mismatches on charge, ring-nitrogen hydrogens/tautomer, or defined-versus-absent/opposite stereocentres: **0 of 87** (gate: >= 10%, 9 of 87). By the frozen rule the matched-headroom comparison of pool mean and oracle was **not run**, no follow-up re-folding pre-registration is licensed, and test-ligand SMILES were not audited.

## What was compared
- **Input**: the SMILES in `data/processed/validation_ligands.csv`, exactly what the engines were fed.
- **Crystal**: the deposited chemical component (CCD) that the entry `data/reference/rcsb/<PDB>.cif` names for the ligand. The entry files carry only `_chem_comp` headers (no bonds, no charges, no hydrogens), so the component definition was fetched from RCSB (`files.rcsb.org/ligands/download/<code>.cif`, public, cached in `C:/Temp/cyp_t3_ccd`) and the molecule rebuilt in RDKit from its `_chem_comp_atom` / `_chem_comp_bond` tables: explicit hydrogens, formal charges, bond orders, ideal coordinates for 3D stereo (falling back to model coordinates), and the component's own `pdbx_stereo_config` to decide which centres the component leaves unspecified.
- **Mapping**: element-labelled heavy-atom graph isomorphism (input to crystal), choosing the mapping with the fewest mismatches, which can only undercount. All 87 pairs had identical heavy-atom composition and an isomorphism (status ok 87/87).
- **Tests per ligand**: net formal charge; per-atom charge under the mapping; total hydrogens on ring nitrogens and WHICH ring nitrogens carry them (tautomer); total hydrogens (reported separately, not part of the gate); each stereocentre defined in the input checked for absence in the component and for opposite parity (neighbour-permutation-corrected chiral tag, so a CIP relabel from a substituent change cannot fake an inversion).

## Result
| check | ligands flagged (of 87) |
|---|---|
| net or per-atom formal charge differs | 0 |
| ring-N hydrogen count or position differs (tautomer) | 0 |
| input stereocentre absent in the crystal component | 0 |
| input stereocentre of opposite parity | 0 |
| total hydrogen count differs (extra, not gated) | 0 |
| **any of the four gated checks** | **0** |

Coverage of the test is not trivial: 71 ligands carry stereocentres (181 defined in the input, 181 defined in the components, identical per ligand), 12 have a ring N-H, and all 87 are neutral in both representations. Formal charge is therefore uninformative as a mismatch axis on this set (nothing is charged), which matches the engines having been fed neutral SMILES for neutral components.

## Controls (a zero is only believable if the detector can fire)
Corrupting the real inputs and re-running the same comparison (`t3_controls.py`):
- invert one stereocentre: detected in **71 of 71** ligands;
- component treated as unspecified at every centre (the absent case): **71 of 71**;
- add a +1 charge on a nitrogen: **78 of 78**;
- move a ring N-H to another ring nitrogen: detected in **1 of 2** testable ligands. That axis is weakly tested: only 2 ligands have both an N-H and a free aromatic N to move it to, and a heavy-atom-graph mapping cannot distinguish an H moved between graph-equivalent nitrogens. With 12 ring N-H ligands, the zero on the tautomer axis rests on the count check (inputs and components agree on ring-N hydrogen totals for all 87) plus the position check, and should be read with that limit.

## Other observations
- Heavy-atom count of the ligand residue in the deposited entry versus the component: equal for 85 of 87. The two exceptions are not microstate problems: DEJ (6BDI) has two copies in the entry (74 = 2 x 37), and MF8 (5G5J) is partly modelled (9 of 11 heavy atoms present), which is a truth-quality question rather than an input-SMILES one.
- The input SMILES are not the component's own string (only 1 of 87 matches the component's OpenEye canonical SMILES character for character), so they were canonicalised independently; the audit shows they describe the same molecules and microstates anyway.
- The audit compares molecule definitions, not whether the physical ligand in the crystal is protonated differently from its component (the depositors' CCD choice is the best available record of the modelled state). It also does not look at protonation of the protein or the heme.

## Verdict under the frozen gate
**NOT MATERIAL** (0 of 87 mismatches; threshold 9). The microstate-input explanation for the 0.13 gap between the pool oracle and selection, and for any ligand-specific failure, is closed on the validation set: the engines were given the crystal's own tautomer, charge and stereochemistry. The earlier tautomer-reference experiment (IDEAS.md B3: +0.049 vs sweep +0.041, delta inside noise) is consistent with this. Matched-headroom analysis: not run, by gate order. Test-ligand SMILES: not audited (not licensed).

## Reproduce
`python scripts/sweep/t3_audit.py; python scripts/sweep/t3_controls.py` (needs network once to cache the 87 component files).
