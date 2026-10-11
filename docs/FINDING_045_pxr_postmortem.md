# FINDING 045 - PXR structure-track post-mortem against the released crystals, and what it says for CYP3A4

Status: descriptive post-hoc analysis on released data. Nothing here was pre-registered; the proposals at the end are hypotheses and each needs its own pre-registration before it touches CYP3A4 data.
Code: `scripts/pxr_post/{score_pool,diag,interactions,gt_survey,gt_copies}.py`. Outputs: `data/processed/pxr_post/`.

## Data and validity check
- Truth: the 184 released crystals (`openadmet/pxr-challenge-train-test`, `structure_ground_truth/`). All P2(1)2(1)2(1), **dimer (chains A, B)**, ligand in both copies in 120/184.
- Poses: the public 15-model pool (best pose per model per ligand, `xX-its-amit-Xx/pxr-structure-pose-pool`) and 18 of our actual submission zips from the OneDrive archive.
- **Scorer check:** repo LDDT-PLI (GT chain best-of-A/B, sequence-aligned renumbering) gives **0.5651 for prot_rescue8 vs 0.5640 on the leaderboard**; af3_only 0.5252 (~0.52), ai_4model_base 0.5595 (0.5551). The scorer is faithful to within ~0.01.
- Excluded: pool sets `boltz1` and `decaf` (mean 0.12 / 0.11; format artefact suspected, not resolved), and the `protenix_v2`/`rf3` ligand-naming bug was fixed before scoring.
- Limits: the pool holds ONE pose per model, not the full 20-sample pools, so the "oracle" below is an oracle over 13 models' single best-confidence poses.

## What was missed (numbers)
| quantity | value |
|---|---|
| final entry (prot_rescue8) | 0.565 |
| pool oracle (best of ~13 poses) | **0.685** |
| ligands where NO pool pose reaches 0.5 | 45/184 (24%); below 0.6: 62 |
| selection failures (oracle >= 0.7, final < 0.5) | 11 ligands, **23% of the oracle gap** |
| remainder of the gap | 77%: moderate-quality poses, no single failure |
| source of final poses | AF3-server 41 ligands at **0.752**; Chai 48 at 0.567; Boltz-2 34 at 0.450; OF3 11 at 0.472 |

Taxonomy of every pool pose (pocket-CA superposition; ad hoc thresholds): **46% flipped/rotated (axis angle > 60 deg or core misoriented), 10% wrong place (> 4 A), 10% shifted/conformer (2-3 A), 11% partial shift, 22.5% good (>= 0.7)**. Orientation, not location, dominates: the same mechanism as CYP3A4 (thesis A).

## Structural findings
1. **Orientation error dominates (46%).** Centroid displacement median 1.0 A while pocket RMSD median 2.1 A for the best pose per ligand.
2. **Anchors are found, periphery is lost.** Reproduced crystal contact rate for the submitted poses: Gln285 H-bond 91%, Ser247 74%, His407 69%; Trp299 99%, Phe288 96%, Tyr306 82%. Lost: Met323 30%, Phe281 32%, Ser247 hydrophobic 30%, Leu411 40%, and H-bond partners in the flexible 205-210 loop and Met243 (12-25%). Each ligand also receives ~3 hydrophobic contacts the crystal does not have. **The anchor is saturated (as with the CYP3A4 iron); the information is in the periphery.**
3. **Ligands with no crystal H-bond are the hardest**: 0 H-bonds final 0.448 / oracle 0.544 (n=17) vs 0.58 / 0.70 with >= 1 (n=156). No polar anchor means rotational ambiguity. Relevant to CYP3A4 because 45% of the blind ligands are non-coordinating.
4. **The model's pocket is the wrong shape for the ligand.** 44% of pool poses place ligand atoms < 2.2 A from the crystal's own protein atoms after pocket superposition; those poses score 0.415 vs 0.576. Across the best poses, pocket side-chain RMSD correlates -0.64 with LDDT-PLI (within-ligand -0.18, i.e. weak as a ranker, strong as a cause). Same signature as the CYP3A4 finding that the crystal ligand clashes in the co-folded protein 71% of the time.
5. **Ligand internal conformation is the strongest single correlate of whether the pool has the answer**: oracle LDDT vs best-pose conformer RMSD rho = -0.62.
6. **Second sites**: 17 ligands (12 of them fragments) sit > 6 A from the main pocket; final 0.38 / oracle 0.47 vs 0.58 / 0.71 for the main site. About 0.02 of the final score.
7. **The truth is itself ambiguous**: 21 of 132 ligands have chain-A/chain-B copies differing by > 2 A (median 0.75 A), so a single predicted pose scored against two copies is partly a coin flip; the metric takes the better copy (lenient).
8. **Cross-target replication of consensus selection**: choosing, per ligand, the pose closest to the cross-model medoid beats random by **+0.034** (null 99th percentile +0.022, 4,000 draws, p ~ 0.0003; within-ligand rho +0.23). CYP3A4's claim K was +0.038. The cross-engine agreement selector is not a CYP3A4 artefact.

## Caveats on interpretation
- "Flipped" is a geometric label, not proof that the model confused two chemically similar orientations.
- The pocket-clash result is measured in the crystal frame; it says the crystal pocket is more open or different, not that the model clashes in its own frame (it generally does not).
- Single pose per model; no per-sample confidence available here. Selection results above use cross-model agreement only.

## Hypotheses for CYP3A4 (to test, not claims)
Rank by evidence from this autopsy and by what is NOT already closed on CYP3A4 (steric/clash features, torsion typicality, fragment transfer, anchor constraints, fine-tuning on 87 ligands, tie-breaking are all closed there; do not re-propose them as written).

1. **Hypothesis-set training (winner-takes-all / multiple-choice loss) on the diffusion head**, plus orientation-repulsive sampling. Why: 46% flipped, samples do not diversify the ligand (FINDING 009), 21/132 crystal copies differ. Test: cheapest first, a repulsive guidance term on ligand principal-axis direction at inference over an existing engine, scored by oracle depth and pose diversity on the 87 validation ligands; fine-tune only if inference-time diversity moves the oracle. Kill: oracle gain < +0.02 at matched sample count.
2. **Ligand-conditioned pocket opening** (flexible-pocket refinement: sample side-chain/loop ensembles from the CYP3A4 crystals and MD, redock ligand rigidly into each, pick by consensus). Why: finding 4 and the CYP3A4 "excludes the truth" result. Test: hand-the-feature-the-answer gate first: does ANY pocket in the ensemble admit the crystal pose without clash? Kill: fewer than 30% of validation ligands admit their crystal pose in any ensemble member.
3. **Pose-quality head trained across targets** on labelled pools (PXR 2,310 poses + CYP 87x20), evaluated leave-target-out, features limited to what is computable from the prediction. Why: finding 8 shows consensus signal generalises; a learned ranker could add the periphery information. Kill: fails to beat the consensus selector on held-out TARGET by the noise floor.
4. **Peripheral-contact restraints, not anchor restraints.** The anchors are already recovered (iron on CYP3A4, Gln285/Trp299 on PXR). Target the lost residues (CYP3A4 F/G-loop contacts). Test: contact restraints at lost-residue positions derived from prior crystals, scored by matched headroom. Kill: no gain at matched headroom, as with the iron-distance steering.
5. **Reference-conformer input and a bound-conformer generator conditioned on pocket shape** (finding 5). Caveat: CYP3A4 binds strained conformers and torsion-typicality features pointed the wrong way, so use pocket-conditioned generation, not a typicality prior.
6. **Non-anchored ligand strategy**: since H-bond-free ligands lose ~0.13 and 9 of 20 blind ligands are non-coordinating, allocate sampling depth by predicted anchor strength and use cross-engine agreement as the arbiter there.
7. **Site-agnostic sampling** for peripheral binders (finding 6): low value for CYP3A4 unless cryo-EM shows secondary sites.

## What this does not change
It does not move the CYP3A4 engine bake-off (docs/PREREG_engine_bakeoff.md): AF3's strong PXR showing (0.752 where chosen) is a prior, not evidence on CYP3A4; the bake-off rules stand.

## Addendum 1 (2026-10-10): cross-check of the seven hypotheses against closed CYP3A4 findings
Written after checking each hypothesis against the existing record; the list above was drafted before that check and over-states novelty.

| # | hypothesis | prior record on CYP3A4 | status |
|---|---|---|---|
| 1 | orientation-diverse / hypothesis-set sampling | FINDING 027 (orientation grid raised the oracle, selection could not reach it), 009 (samples do not diversify the ligand), 013, 016 | **mostly closed as a pool-expansion idea**; a training-time WTA loss is untested but expensive and its payoff is capped by selection |
| 2 | ligand-conditioned pocket opening from crystal ensembles | FINDING 028 Addenda 1-2 (holo and apo template ceilings over 210-216 refuted), 029 (induced-fit demand does not select; 0 of 31 terms clear the floor) | **closed**; the blockage is CB/backbone inside the F/G loop (Phe215, Arg212, Phe304), not rotamers. Only an MD-derived loop ensemble is untested |
| 3 | cross-target pose-quality head | consensus selection is the only signal that selects (011, 012); PXR replicates it (+0.034) | **open but low prior**: the only feature common to PXR and CYP pools is cross-model agreement, so a head would reduce to the existing selector |
| 4 | restraints on lost peripheral contacts | FINDING 010, 014 (crystal contact and donor priors cannot select), 019 (the heme bond is a null) | **closed in its selector form**; restraint-as-generation untested |
| 5 | reference-conformer / pocket-conditioned conformer | FINDING 032 (conformer transfer), 'CYP3A4 binds strained conformers' | **mostly closed** |
| 6 | anchor-aware sampling depth | 'Type I is the real exposure', 034, 035, 040 | **already known**; PXR's no-H-bond result is an independent replication |
| 7 | site-agnostic sampling | n/a | low value on CYP3A4 |

What the PXR autopsy adds that CYP3A4 did not already have: a second target on which consensus selection replicates, the anchor-saturated / periphery-lost pattern, and a contrast. On PXR only 23% of the oracle gap is selection; on CYP3A4 the validation record says the gap is selection-limited. That contrast, not any single hypothesis above, is the transferable lesson, and it argues for engines that improve the pool's mean quality (the engine bake-off) over further selection or pool-expansion work.
