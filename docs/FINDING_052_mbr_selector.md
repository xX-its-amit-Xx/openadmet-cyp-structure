# FINDING 052 - metric-aligned minimum-Bayes-risk selection does NOT pass its frozen gate (+0.0154 over the incumbent, CI includes 0)

Pre-registered as experiment T4 in `docs/PREREG_inductive_bias_sweep.md` (gates frozen before any scoring). Code `scripts/sweep/t4_repro_incumbent.py`, `t4_pairwise.py`, `t4_analyze.py`; tables in `data/processed/sweep/` (`t4_pairwise_lddt.csv`, `t4_per_ligand.csv`, `t4_refcheck.csv`, `t4_results.json`). Validation ligands only; nothing touched the 20 test ligands.

## Status
**PASS not achieved.** The point estimate of MBR minus the shipped medoid is **+0.0154**, above the +0.010 bar, but the frozen rule also requires the 20,000-draw ligand-bootstrap CI (seed 1) to exclude 0, and it does not: **[-0.0023, +0.0337]** (fraction of bootstrap means <= 0: 0.044, i.e. one-sided 0.044, two-sided ~0.09). The prereg defines FAIL as "within +/-0.010 of the incumbent or worse"; this result is outside that band on the positive side without clearing the CI condition, so the gate text leaves no named verdict between PASS and FAIL. Recorded here as **NOT PASS (indeterminate-positive)**: nothing is promoted, the shipped selector is unchanged, and the gates were not altered.

## Harness check (done first, as required)
- Incumbent from the shipped column `xeng_val87b.csv` through `cypstruct.xengine.select()`, merged to the unsteered scored poses (1,740 rows, 87 ligands, no NaN): **selected 0.6164, random 0.5769, oracle 0.6975, gain +0.0395**. Selected reproduces the expected 0.6164 exactly. The brief quoted "+0.0381"; that figure is paired with a random baseline of 0.5784 in FINDING 012. On this pool's own random mean (0.5769) the gain is +0.0395 (the same number `docs/DROP_RUN_2026-09-23.md` and the README use). The 0.0014 difference is the baseline, not the selection; I judged this a reproduction and proceeded.
- Reference set: the raw Protenix and Protenix-v2 poses (op1 pool, only the first file of each replicate was needed) were pulled back from `onedrive:rclone-offload/cyp-structure/pool/op1` to `D:/cyp_scratch/op1_ref`, deduplicated with the shipped rule (one per engine-replicate, heme-frame tolerance 0.05 A), and compared with the frozen `reference_set_cyp3a4.npz`: **87 of 87 ligands identical** (624 poses, depth min 6 / median 7 / max 12, mean 7.17). So the references MBR uses are exactly the incumbent's.

## What T4 computed
Utility of Boltz candidate i = mean over that ligand's independent reference poses r of `LDDT-PLI(model = i, reference = r)`, with each reference pose (its own co-folded protein plus ligand) acting as pseudo-truth. Scorer `cypstruct.pose.lddt_pli`; atom mapping `best_ligand_mapping(smiles, model, ref)` for every pair, exactly as `scripts/engines/score_engine.py`. **12,480 pairs; 0 unmappable, 0 NaN.** The pose with the highest utility is selected. No fitted parameters. Pairwise values cached in `t4_pairwise_lddt.csv`.

## Results (87 ligands, ligand bootstrap 20,000 draws, seed 1, percentile 95% CI)
| | selected | gain over random | gain over incumbent |
|---|---|---|---|
| random (pool mean) | 0.5769 | - | - |
| incumbent medoid (Chamfer) | 0.6164 | +0.0395 [+0.0234, +0.0565] | - |
| **MBR (LDDT-PLI vs references)** | **0.6318** | **+0.0549 [+0.0367, +0.0748]** | **+0.0154 [-0.0023, +0.0337]** |
| pool oracle | 0.6975 | | |

MBR and the incumbent choose the same pose for 27 of 87 ligands (31%). Gain over incumbent as a share of the remaining oracle gap: 0.0154 of 0.0811.

### By class
| class | n | random | incumbent | MBR | MBR - incumbent [95% CI] | MBR - random [95% CI] |
|---|---|---|---|---|---|---|
| Type II (coordinated) | 72 | 0.6026 | 0.6410 | 0.6506 | +0.0096 [-0.0053, +0.0245] | +0.0479 [+0.0317, +0.0655] |
| Type I (active site), descriptive | 15 | 0.4533 | 0.4983 | 0.5415 | +0.0432 [-0.0305, +0.1208] | +0.0882 [+0.0214, +0.1641] |

The point gain over the incumbent is positive in both classes, so the second PASS clause ("not confined to Type II alone") would be met on point estimates; but the primary clause fails first. Type I is n=15 and its CI is wide (FINDING 007: noise at n=14 is several times the pooled floor), so the larger Type I gain is not evidence of anything on its own.

### PoseBusters-gated (`engines/boltz_pb.csv`; 85.1% of poses pass, every ligand has at least one passing pose)
| scoring | random | incumbent | MBR | MBR - incumbent [95% CI] |
|---|---|---|---|---|
| score of the selected pose, 0 if it fails PB | 0.4926 | 0.5480 | 0.5615 | +0.0135 [-0.0273, +0.0559] |
| best PASSING pose by each criterion (random = mean over passing poses) | 0.5764 | 0.6130 | 0.6247 | +0.0117 [-0.0052, +0.0292] |

Both gated versions keep the same sign and similar size, with CIs that include 0. MBR minus gated random is +0.0689 [+0.0266, +0.1092] and +0.0483 [+0.0310, +0.0674]; the incumbent's are +0.0554 and +0.0366.

## Verdict under the frozen gate
Gain over incumbent +0.0154 >= +0.010: yes. CI excludes 0: **no**. Therefore **PASS is not achieved**; no selector change is licensed. What the data do support, descriptively: MBR is a real selector (its gain over random sits far above the FINDING 007 noise floor, +0.0139 p95 / +0.0191 p99 on a fresh 4,000-draw null; 0 of 4,000 beat it), and it is at least as good as the incumbent in every stratum on point estimates. They do not support the claim that it is better than the incumbent.

## POST-HOC (not part of the gate; cannot change the verdict)
- Within-ligand Spearman against true LDDT-PLI, mean over ligands: MBR utility **+0.348** (positive on 78% of ligands), negative Chamfer `-xeng` **+0.258** (76%). MBR utility and `-xeng` correlate +0.62 within ligand, so most of the signal is shared.
- Where the two picks differ (60 ligands): MBR is higher on 35, the incumbent on 25; mean difference +0.0223 on those ligands. A sign test on 35 vs 25 is not significant (two-sided binomial p = 0.25).
- A pose-level correlation of 0.63 between MBR utility and truth (pooled, ligand-demeaned) exists, but references are co-folder predictions that share a systematic CYP3A4 orientation error (FINDING 024), so it describes agreement within the family of predictions, not independent evidence of correctness.
- Nothing here was used to re-select, re-weight or re-bound the gate. No variants (other aggregators, reverse-direction LDDT, reference weighting, a different k) were run.

## Caveats
- One pool, 87 ligands, one reference set; the CI is what n=87 allows. The prior in the prereg ("modest") was right about direction and about the gap between the pool geometry and the oracle (rank-8 problem, FINDING 037): MBR sits 0.066 below the oracle.
- LDDT-PLI is asymmetric (inclusion set comes from the reference); only the prereg's direction (candidate against reference) was computed.
- The reference poses were scored against Boltz candidates using each reference's own predicted protein; protein-side differences are inside the metric, as in the scorer.
- Process note: the first harness check was run on the shipped column before any MBR number existed; the reference-set rebuild (87/87 identical) is the other control. Pairwise values contain no too-clean pattern (0 NaN, no constant columns; utilities vary within every ligand).

## Reproduce
`python scripts/sweep/t4_repro_incumbent.py; python scripts/sweep/t4_pairwise.py --workers 16; python scripts/sweep/t4_analyze.py` (needs the op1 Protenix poses pulled to `D:/cyp_scratch/op1_ref`; about 1 minute on 16 workers).
