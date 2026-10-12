# PREREG - does a physics-feature pose-quality head add to cross-engine consensus on held-out P450 TARGETS?

Written 2026-10-11 before any head is fit. Origin: FINDING 045 addendum, hypothesis 3 (user: "Cross-target, yeah go ahead"). The one new thing versus FINDINGS 012/013 is the feature class: **interaction satisfaction and burial of polar atoms**, i.e. what is ABSENT (a buried ligand N/O with no partner) is treated as information, which the contact-count and clash features tried so far never used.

## Data
`data/processed/p450_universe/p450_poses_scored.csv`: 15,389 poses, 491 ligand-target pairs, 183 targets, engines protenix_v2 / esmfold2 / protenix; label = LDDT-PLI already scored. Pose files: `onedrive:rclone-offload/cyp-structure/offload_2026-10-04/p450_universe_poses/` (3.1 GB; pull to C:\Temp, never D:, never the O: mount). Unit of generalisation = TARGET (`target_key`); every fit leaves the whole target out.

## Features (computed from the prediction alone; signs FIXED a priori; no sign selection per fold - see memory loo-sign-selection-fakes-negatives)
- `hb_sat` (+): fraction of ligand N/O heavy atoms with >= 1 protein N/O (or heme O) partner within 3.5 A.
- `unsat_buried` (-): number of ligand N/O atoms with >= 10 protein heavy atoms within 4.5 A and NO partner within 3.5 A, divided by ligand N/O count.
- `contact_density` (+): protein heavy atoms within 4.5 A of any ligand heavy atom per ligand heavy atom.
- `buried_frac` (+): fraction of ligand heavy atoms with >= 8 protein heavy atoms within 4.5 A.
- `apolar_match` (+): fraction of ligand C atoms whose protein neighbours within 4.5 A are >= 70% C/S.
- `min_dist` (+, saturating): min ligand-protein heavy-atom distance clipped to [1.5, 3.0] A.
- Incumbent comparator: `consensus` = mean Chamfer distance in the heme frame to the same ligand's poses from the OTHER engines (shipped `cypstruct.xengine`; lower is better), reproduced first and required to give about +0.03 over random on this table before anything else runs.

## Arms (selection = one pose per pair; score = selected LDDT-PLI minus the pair's mean over its poses; averaged over pairs, then over targets)
- A0 consensus alone (reproduction). A1 physics z-sum, equal weights, fixed signs, within-pair z-scores (NO fitting). A2 conditional-logit head on the six physics features, fit leave-one-target-out (pairwise within-pair, L2 fixed at 1.0). A3 consensus z + A2 head score, weight of the head the only fitted scalar, leave-one-target-out.
- Null for A1/A3: 2,000 draws replacing the physics features by their within-pair permutation; noise floor = 99th percentile.

## Decision rules (frozen)
- **ADDS:** A3 - A0 >= +0.010 AND target-clustered bootstrap CI (10,000) excludes 0 AND A3 - A0 exceeds the permutation-null 99th percentile. Then, and only then, one follow-up (separately pre-registered): the same head on CYP3A4 val87b, where closed steric/clash results (027-029) make a pass unlikely.
- **PHYSICS ALONE HAS SIGNAL** (reported regardless): A1 or A2 beats random by more than the null 99th percentile.
- Otherwise **NO ADDITION**; the cross-target head is closed and consensus remains the only selector that generalises.
- Reported not decisive: per-feature within-pair Spearman with the label, pooled over targets (clustered), Type I-like vs coordinating pairs, performance as a function of pool disagreement.
