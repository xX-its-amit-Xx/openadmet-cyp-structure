# FINDING 044 — the med-chem pose rules cannot be tested on the P450 universe: the positive control has no power

**Date:** 2026-10-08 · **Status:** measured; pre-registered in `PREREG_rules_on_p450_universe.md` (two amendments, both written before the numbers they affect) ·
**Verdict:** **INCONCLUSIVE by the pre-registered rule K0, with one rule closed at K1.** No pose-level claim is made about any rule.

## What was asked
The rules agent showed only that TRUE CYP3A4 crystals satisfy its rules. Do those rules separate better from worse PREDICTED poses of the same ligand?
Tested on the P450 universe with CYP3A4 held out (384 pairs, 173 targets), so the CYP3A4-derived thresholds were not tuned on the test pairs.

## K1, truth gate on held-out crystals (amended null, see A1)
| rule | stratum (predicted from 2D) | n | holds on true poses | chance | verdict |
|---|---|---|---|---|---|
| PC, Fe-N 1.9-2.6 A (positive control) | Type II | 160 | 83.8% | 2.6% | pass |
| C2, centroid on the propionate side (+-45 deg) | Type II | 160 | 72.5% | 25.0% | pass |
| T1, nearest atom 3-6 A from Fe | Type I | 224 | 83.9% | 63.2% | pass, margin +20.7 (bar +20) |
| **T2, labile SOM site 3-6.5 A from Fe** | Type I with a tier<=2 site | 41 | **26.8%** | 17.2% | **FAIL, closed** (bar 60%) |

T2's failure does not agree with the in-sample CYP3A4 hint (4 of 6), which rested on n=6. The 2D Type II rule also generalises worse here than on CYP3A4 validation: 343 of 384 correct (89%) against 85 of 87 (97.7%).

## K0, the positive control, FAILED, for lack of power and not because of a bug
On 49 matched-headroom predicted-Type-II pairs the coordination window gave mean within-pair rho -0.167 (CI -0.59 to +0.37) and gain -0.029, with only 15 of 49 pairs informative.
Diagnosis (post hoc, labelled): in 36 of 51 such pairs EVERY pose already sits inside the window; the median Fe-N distance over poses is 2.13 A. The co-folders place the iron anchor
(FINDING 008 addendum: 84% of poses already inside any reasonable window), so the feature is constant and the control cannot rank poses. In the 9 mixed pairs, in-window
poses score 0.528 against 0.535 outside. The control was chosen because it is worth +0.14 on CYP3A4, where the poses vary; in this population they do not.

By the rule written in advance, a failed K0 means NO conclusion about the other rules. Observed but NOT claimable: C2 gain +0.083 (null 95th percentile 0.0615, p = 0.012, but rho CI -0.057 to +0.184
and 1 of 6 tests, so it would not survive a Bonferroni threshold of 0.008); T1 gain +0.004 (null p95 0.053); both are weaker or null in the all-extracted set (C2 rho -0.018).

## Method notes worth keeping
- **Amendment A1:** the first null rotated the ligand about Fe, which cannot change any Fe-distance, so chance equalled the observation to three digits (83.8 vs 83.7, 83.9 vs 83.9, 26.8 vs 26.8). Caught from the too-clean match, fixed before any pose-level number; the first table is kept as `k1_summary_FIRST_RUN_degenerate_null.json`.
- **Amendment A2:** the scored table is mostly exact duplicates (deterministic samplers): 2,818 retrieved poses collapse to 1,168 (8.6 distinct per pair). A third of the scored poses sit under `pool/p450_dup_reps12_23`
  on OneDrive; all 264 tested missing poses in the first 23 pairs have an exact LDDT twin among those retrieved, so none was fetched. Effective power is about 8.6 poses per pair and 20-28 targets per stratum.
- The matched-headroom pairs are genuinely hard (mean pair gap 0.248 on the extracted deduplicated poses), unlike the universe overall (median 0.072).

## What this leaves open
- The T1 and C2 rules were never validly tested here. A valid test needs a population where the control varies: CYP3A4's own pool (where coordination varies, but only 15 Type I ligands exist) or a deliberately
  diversified pool of non-coordinated poses. The iron-anchor saturation means the informative question for these rules is pose-rank among Type I (non-coordinating) ligands, and the universe has 219 such pairs but no control for that stratum.
- The cross-engine score covers only 10% of universe poses (461 of 2,818 extracted), too thin to serve as a substitute control without a new pre-registration.

## Consequence
The site-of-metabolism rule is closed. The other three rules stay untested rather than refuted. The 2D hindrance rule is the one asset that holds up (89% to 98% for binding mode) and is useful for stratifying the test set,
not for selecting poses.
