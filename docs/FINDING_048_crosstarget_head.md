# FINDING 048 - a cross-target physics pose-quality head does NOT add to cross-engine consensus

**Status:** COMPLETE. Pre-registration: `docs/PREREG_crosstarget_head.md` (committed before any fit). Verdict by the frozen rule: **NO ADDITION. The cross-target head is closed; consensus remains the only selector that generalises.**
**Script:** `scripts/crosstarget_head/run.py` | **Table:** `data/processed/crosstarget_head/features.parquet` | **Results:** `data/processed/crosstarget_head/results.json` (+ `null.npy`)

## Setup as run
- Pool = protenix_v2 poses (12,182 in the scored table; all 12,182 present and featurised, 0 missing, 0 failed). References for consensus = deduplicated esmfold2 poses of the same pair (the FINDING 012 / `cmd_validate` setup). Pairs need >= 3 pool poses and >= 2 independent references: **430 pairs, 158 targets, 10,712 poses** (59 pairs had < 2 references and are excluded from every arm alike).
- Gain = selected LDDT-PLI minus the pair's mean over its pool; averaged over pairs within a target, then over targets. CIs: target-clustered bootstrap, 10,000 resamples. Null: 2,000 draws, physics rows permuted within pair, whole pipeline (A1, A2 LOTO, A3 beta selection) re-run.

## A0 reproduction (done first)
Pair-level A0 gain **+0.0281**; the shipped `cmd_validate` on the same files gives **+0.0268** (random 0.7207, selected 0.7475, within-pair rho -0.164). Agreement within 0.0013, so A0 reproduces (+0.03). The target-averaged A0 used for the decision is lower, **+0.0163**, because each target counts once and the large-gain targets are the ones with many pairs. The pool has little spread: pair-level oracle gain over random is only +0.050 (median max-min 0.063), so A0 already captures about 57% of it.

## Numbers (target-averaged gain over the pair mean)
| Arm | Gain | 95% CI (clustered) | vs A0 | null 99th pct |
|---|---|---|---|---|
| A0 consensus | **+0.0163** | [+0.0100, +0.0228] | - | - |
| A1 physics z-sum, fixed signs, no fit | **-0.0644** | [-0.0930, -0.0387] | -0.0807 [-0.1136, -0.0512] | +0.0092 |
| A2 conditional-logit head, LOTO | **+0.0056** | [-0.0043, +0.0148] | -0.0107 [-0.0205, -0.0020] | +0.0095 |
| A3 consensus + beta * head, LOTO | **+0.0134** | [+0.0057, +0.0210] | **-0.0029 [-0.0085, +0.0006]** | +0.00003 (A3-A0) |

Decision rule: ADDS needs A3-A0 >= +0.010 (observed **-0.0029**), a CI excluding 0 (it includes 0 and the point estimate is negative), and exceeding the null 99th percentile (it does not). PHYSICS ALONE HAS SIGNAL needs A1 or A2 above the null 99th percentile: A1 is far below zero, A2 (+0.0056) is below +0.0095 (empirical p = 0.084). **Neither holds.**

## Per-feature within-pair Spearman with LDDT-PLI (raw, pooled over targets, clustered CI; a priori sign in brackets)
| feature | rho | 95% CI | targets |
|---|---|---|---|
| hb_sat (+) | **-0.163** | [-0.318, +0.001] | 74 |
| unsat_buried (-) | **-0.168** | [-0.359, +0.022] | 49 |
| contact_density (+) | +0.022 | [-0.090, +0.135] | 149 |
| buried_frac (+) | -0.050 | [-0.178, +0.081] | 132 |
| apolar_match (+) | +0.054 | [-0.067, +0.174] | 134 |
| min_dist (+) | +0.103 | [-0.012, +0.220] | 133 |

Of the two polar-satisfaction features that were the stated novelty, unsat_buried has its a priori sign (negative) and hb_sat has the wrong one (negative against an expected positive); only min_dist clearly leans the right way, and every CI touches zero. The fixed-sign sum A1 is nevertheless significantly worse than random, because the features it adds up are dominated by burial/contact terms that favour wrong poses (consistent with FINDINGs 027-029). Fitted head weights are stable across folds (sd <= 0.007): hb_sat -0.20, buried_frac -0.11, unsat_buried +0.13, so the fit flips the pre-registered sign for three of six features, which is why A2 is not worse than random but is also not better.

## Not-decisive splits (target-averaged gain)
| subset | pairs | A0 | A1 | A2 | A3 |
|---|---|---|---|---|---|
| coordinating | 218 | +0.0205 | -0.1168 | +0.0157 | +0.0163 |
| non-coordinating | 212 | +0.0149 | -0.0392 | +0.0021 | +0.0137 |
| wide pool spread (> median range) | 215 | +0.0421 | -0.1532 | +0.0135 | +0.0360 |
| narrow pool spread | 215 | +0.0019 | +0.0021 | +0.0004 | +0.0017 |

Everything lives in the wide-spread half (consistent with FINDING 012: consensus is a catastrophe detector); physics never beats A0 in any stratum. Chosen beta in A3 was 0.5 in 120 of 158 folds and 0.3 in 29, so A3 is a real blend that is slightly worse than A0, not a degenerate copy.

## Verdict
**NO ADDITION.** A3 - A0 = -0.0029 (CI [-0.0085, +0.0006]); physics alone has no signal (A1 significantly negative, A2 inside the null). The cross-target head is closed. The follow-up on CYP3A4 val87b was gated on ADDS and is NOT run.

## Caveats
- The permutation null for A3-A0 is nearly degenerate (99th pct +0.00003): under permuted features the head carries no signal, so beta is selected at ~0 and A3 collapses onto A0. That is correct pipeline behaviour, but it means the A3 threshold is effectively "> 0" and the +0.010 effect-size floor is what bites.
- Choices made where the prereg was silent (fixed before any result): pool = protenix_v2 with esmfold2 references; apolar_match counts C atoms with no protein neighbour as non-matching; undefined or constant features get z = 0; A2 uses all within-pair pose pairs whose LDDT-PLI differs by > 1e-6, each ligand pair weighted equally, objective = sum of per-pair mean pairwise logistic loss + 1.0*||w||^2; beta from the grid {0,0.1,0.2,0.3,0.5,0.75,1,1.5,2,3} chosen on the training targets with the head fitted on those same targets (leave-one-target-out, but not doubly nested: head scores on training targets are in-sample).
- Protenix-v2 pools are mostly near-duplicate (FINDING 015), so within-pair variation is small (the narrow-spread half has gains ~0.002 for every arm), which limits what any selector can show. 59 pairs lacking references are excluded.
- The main offload folder holds only protenix_v2 replicates 0-11; replicates 12-23 (5,892 files) were restored from `pool/p450_dup_reps12_23` so that all 12,182 scored poses were available.
- Single bootstrap/null seed; the decision rule is one pre-registered conjunction, so no multiplicity correction.
