# PREREG — functional-analogue transfer (pilot)

**Registered:** 2026-10-07, committed BEFORE any outcome number exists. Anything done after is labelled post-hoc.

## Question
CYP3A4 shares promiscuous drug-like ligands with non-CYP "functional analogue" proteins (PXR, CAR, human serum
albumin, AGP, P-gp, BCRP). Do their ligand complexes carry information about how the SAME ligand sits in CYP3A4?

## Why this is not FINDING 030 again
030 transferred ligand POSITIONS inside the heme frame (a landmark every P450 shares) and failed because the crystallographic
consensus was ~4.5 A wide against a ~2.5 A error. An analogue protein has no heme and no common frame, so positions cannot
be compared. This pilot transfers a coarser, frame-free quantity: the per-heavy-atom BURIAL PROFILE of a ligand
(`N6_i` = protein heavy atoms within 6.0 A of ligand atom i), matched atom-to-atom by ligand identity (same CCD code, so
atom names map exactly). The prior is weaker than 030's by construction; the expected outcome is a null.

## Pre-registered stages, each with a kill rule
**S0 coverage.** Count validation ligands (87, data/processed/validation_ligands.csv) and test ligands (20) with >=1 PDB
complex of an analogue protein carrying the identical CCD ligand (UniProt O75469, Q14994, P02768, P02763, P08183, P21447, Q9UNQ0).
KILL if < 15 of 87 validation ligands are covered (the n=14 noise floor is ~+0.043, so no effect could be proven).
Test-set coverage is reported separately: if < 3 of 20, the lever cannot move the leaderboard even if it works.

**S1 hand-it-the-answer.** Per covered ligand, rho_i = Spearman(N6 profile of the TRUE crystal pose measured in the model
protein, mean N6 profile over analogue complexes) over >= 6 matched atoms. Then the within-ligand AUC of the feature for the TRUE pose
against that ligand's 20 pool poses. KILL if the mean AUC < 0.60 or its 95% bootstrap CI includes 0.5.

**S2 controls.** Repeat S1 with (a) matched-ligand complexes of UNRELATED proteins (carbonic anhydrase II P00918, HSP90 P07900,
BRD4 O60885, thrombin P00734, trypsin P07477, CDK2 P24941) and (b) a ligand-intrinsic burial proxy with no protein at all
(per-atom neighbour count of the ligand's own 3D conformer). KILL the *functional-analogue* claim unless analogue AUC exceeds
BOTH controls by a paired bootstrap CI excluding 0. (If the controls match, the signal is ligand-intrinsic, not analogue-specific.)

**S3 selection.** Only if S1 and S2 pass: within-ligand z of rho, argmax, ties at random (64 draws), NO fitted parameters,
compared with the random-selection null (>= 200,000 draws; n=14 floors are population-specific, FINDING 007) and paired against
the shipped cross-engine selector. SHIP-WORTHY needs gain > +0.020 over random, null p < 0.01, AND positive paired gain over
shipped on the covered subset. Anything else is logged as a negative.

## Out of scope on purpose
Similar-but-not-identical ligands, pocket-similarity superposition (ProBiS-style) and pose editing: each is a separate
pre-registration, to be opened only if S1 shows the signal exists at all.
