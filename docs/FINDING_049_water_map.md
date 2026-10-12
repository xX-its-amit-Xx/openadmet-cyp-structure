# FINDING 049 - a conserved-crystal-water map does NOT recognise the right pose (G1 FAIL; G2/G3 not run)

Pre-registered in `docs/PREREG_water_map.md` (committed before any water was placed). Code `scripts/water_map/run.py`; caches and tables in `data/processed/water_map/` (`structures.csv`, `waters.parquet`, `pose_qc.csv`, `g1.json`, `g1_per_ligand.csv`; the large `grids.npz`/`poses.pkl` are caches and are not committed).

## Status
**G1 (hand the answer) FAILED on all four frozen conditions.** By the frozen rule the programme stops here: G2 and G3 were not run and nothing touched the 20 test ligands.

## Data actually built
- 116 entries, one observation per entry (the chain of its first row in the reference-geometry table). Common frame 1TQN chain A, CA superposition on the 387 rigid-core residues matched by residue number. Core RMSD median 0.56 A, max 1.23 A; **none exceeded 1.5 A**. Boltz poses (1,740) all renumbered at offset 0 with residue-name identity 1.00, core RMSD 0.45 +/- 0.03 A (max 0.61).
- Resolution gate removed 17 entries (> 2.8 A), leaving **99 eligible structures**. 2,888 deposited waters in the chosen chains; **322 kept within 14 A of Fe** after the frozen cleaning (occupancy >= 0.5 passes ~100%, B-ratio ~91%, >= 2 H-bond partners only 42%, which is the binding filter). 27 of the 99 eligible entries have no deposited waters at all (many are modern entries without modelled solvent); per the prereg wording they still count in the coverage denominator as "dry". The map is therefore sparse (peak rho 0.33; 78 A^3 above 0.05).
- Leave-one-ligand-out plus same-Butina-0.6-cluster exclusion left 50-99 structures per ligand (median 50 for the large series).

## G1 numbers (87 ligands; percentile of W(crystal) among crystal + 20 Boltz poses; 0.5 = chance)
| score | median pct | bootstrap 95% CI (median) | one-sided Wilcoxon vs 0.5 |
|---|---|---|---|
| **W (frozen score)** | **0.60** (mean 0.568) | [0.50, 0.95] | **p = 0.081** |
| reward-only (N/O) | 0.80 | [0.45, 0.95] | p = 0.0117 |
| penalty-only (C) | 0.60 | [0.35, 0.85] | p = 0.097 |
| occupancy control (mean rho_l over heavy atoms) | 0.35 | [0.20, 0.70] | p = 0.77 |
| W residualised on occupancy (within ligand) | 0.70 | [0.50, 0.80] | p = 0.077 |

- Rotated-map null (2,000 uniform SO(3) rotations about Fe, same rotation for all ligands): null median-of-medians mean 0.517, **99th percentile 0.95**; observed 0.60 is exceeded by **29.7%** of null draws. (The null p99 is high because the per-ligand percentiles are bimodal and tie-heavy, so the median statistic is coarse.)
- Partial rank correlation of W with truth (crystal = 1.0, poses = LDDT-PLI), controlling for the occupancy score, within-ligand ranks pooled: **+0.009, ligand-bootstrap CI [-0.054, +0.070]** (needs > 0 with CI excluding 0).
- Conditions: median >= 0.70 FAIL (0.60); Wilcoxon p < 0.01 FAIL (0.081); above null p99 FAIL; partial > 0 with CI excluding 0 FAIL.

## Verdict per gate
- **G1: FAIL.** The crystal is not recognised by the conserved-water map. The occupancy map is also below chance (0.35), consistent with FINDING 030.
- **G2, G3: not run (gate order).**

## Caveats / things worth knowing
- **Bimodal per-ligand outcome:** 42 ligands sit at percentile >= 0.7 and 31 at <= 0.3, with few in between. W flips between recognising and anti-recognising the crystal ligand, which averages to near chance; it is not a uniformly absent signal, but nothing in the frozen rule lets it be selected on.
- Reward-only reaches p = 0.0117 and median 0.80, close to but outside the frozen Wilcoxon threshold; it is a reported variant, explicitly not decisive, and was chosen post hoc by nobody (the variants were pre-listed). It would also fail the rotated-null and partial-correlation conditions as far as W does; the partial-correlation was only computed for W.
- The map is sparse (322 waters, 99 structures, ~40 scaffolds): this is the prereg's own caveat 2 in numbers. A failure says the conserved-water signal is not recoverable from these data, not that waters do not matter.
- Interpretation choices (most literal reading, not tuned): one chain per entry; coverage = protein heavy atom within 5 A; entries with no deposited waters count as dry; occupancy-control score = mean rho_l over all ligand heavy atoms; waters taken only from the observed chain; H-bond partners = any N/O of protein/ligand/heme (non-water) at 2.5-3.4 A; Gaussian unit-peak, 0.5 A grid.
- **Process note:** the first G1 run queried the grid with absolute rather than Fe-relative coordinates and returned percentile exactly 0.5 for every ligand and every variant (the "too clean" tell); this was a bug, fixed before any gate decision, and all reported numbers come from the corrected run.
