# PREREG: post-hoc run of Mol-1 (then OpenDDE) on the 20 released CYP3A4 test ligands
**Registered 2026-12-13, before any prediction exists.** This is a POST-HOC, DESCRIPTIVE analysis. It deviates from PREREG_engine_bakeoff.md (test-set use only after BETTER/COMPLEMENT on validation); neither engine earned that, so nothing here can change a submission (the challenge is closed) and nothing here is a validated engine ranking.
**Question.** Does either engine separate from the three we can already score (Boltz-2, Protenix, Protenix-v2) on the released truth (POSTHOC-CYP.md: all tied within noise, random picks 0.473 to 0.494)?
**Fixed inputs.** Same as the bake-off: CYP3A4 sequence, staged 6,979-sequence MSA, HEM with Cys442 SG-Fe bond, SMILES from data/external/TEST-BLINDED_structures.csv (20 ligands), 10 seeds x 1 sample (seeds 101..110), one A100, `gpu` public partition, one job at a time, as shenoy.am. Truth scoring with the repo scorer (lddt_pli, NCS-identical copies, best copy) and PoseBusters, exactly as scripts/postmortem/posthoc_cyp.py.
**Metrics.** Per engine: mean LDDT-PLI of a random pose (PB-failing poses reported both as 0 and excluded), per-ligand oracle (best of 10), PB pass rate; paired differences against the Boltz-2 PB-pass random pick (0.473) and against Protenix (0.494) with ligand bootstrap CIs (10,000 draws, seed 20261119); union oracle with the existing three engines.
**Frozen reading rule.** An engine "separates" only if its paired difference to BOTH Boltz-2 and Protenix random picks has a 95% CI excluding 0 in the same direction. Anything else is reported as "tied within noise". n=20 detects roughly 0.07 only (SE about 0.03). No tuning, no re-runs after seeing scores, failed ligands reported as failed.
**Order.** Mol-1 first (job cyp-mol1-test20). OpenDDE second, only after Mol-1 finishes (per-user one-job limit). BioEmu-2 repair is NOT part of this registration (needs its own scripts and a separate prereg).
**Cost.** About 6 A100-hours each (estimate: 17 GPU-h for 59 ligands). No money. Cancel on any yield request.

## RESULT: Mol-1 (job 12632488, completed 2026-12-20; 20 ligands x 10 poses, all 200 poses produced, no failures)
Scored with `scripts/postmortem/pm_mol1.py` (same LDDT-PLI readings as `pm_pool.py`; Mol-1 poses are not PoseBusters-gated, so its random pick is ungated and, if anything, favourable to Mol-1 relative to a gated pick).
Paired bootstrap, 10,000 draws, seed 20261119, repo reading (the "mdl" reading is in `data/processed/posthoc/mol1_contrasts.csv`):

| Random pick | mean LDDT-PLI |
|---|---|
| Mol-1 | 0.468 (oracle 0.567) |
| Boltz-2 (PB-pass) | 0.473 |
| Protenix-v2 | 0.483 |
| Protenix | 0.494 |

Paired differences (Mol-1 minus): Boltz-2 -0.005 [-0.071, +0.061]; Protenix -0.027 [-0.083, +0.031]; Protenix-v2 -0.015 [-0.080, +0.058]. Every CI contains 0, so by the frozen rule **Mol-1 is tied within noise** (n=20 detects only about 0.07). Adding Mol-1 raises the union oracle from 0.650 to 0.664 (repo reading), a ceiling effect of more draws, not evidence of a better engine. The one-sided conclusion stands: the engines are interchangeable on these 20 truths, which fits the 86% generation-limited diagnosis.
OpenDDE: queued as job 12761589 (not yet run).
