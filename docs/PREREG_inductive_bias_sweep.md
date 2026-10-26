# PREREG - inductive-bias sweep: 36 candidate ideas mapped onto this project, four run

Written 2026-10-27, committed before any of the four experiments below is scored. Origin: the user pasted a 12-category list of 36 inductive-bias ideas (structure / activity / "worth investigating" shortlist) and asked to "try each of these methods analogously to this project". The list is a set of research hypotheses, not verified firsts; here each is mapped to what this project has already measured, so that effort goes only to what is new and testable on the data in hand.

## Scope rules
- Activity-track ideas (the third bullet in each category, 12 of 36) belong to the sibling activity repo. This repo does not change it. The one structure-side bridge to activity data is T9 below (read-only use of the public training CSVs).
- Ideas that need a trained or fine-tuned model are out of scope here: fine-tuning on 87 ligands was measured at -0.03 LDDT-PLI against a strong 0.81 baseline, monotonic in dose (FINDING on fine-tuning, memory `cyp-finetuning-is-negative`); there is no larger labelled CYP3A4 pose set to pretrain on.
- Nothing near the 20 test ligands. Every test below uses the 87 validation ligands (or public PDB entries) only.

## Triage (status as of 2026-10-27)
| # | Idea | Status in this project |
|---|---|---|
| 1.1 | adaptive interaction radius | model internals; out of scope (no training). Fixed radii are tested as scorer terms: 025, 026 |
| 1.2 | environment-specific resolution | CLOSED as a scorer: pocket/heme-frame local features 003, 010, 025, 026 |
| 2.1 | learnable locality | model internals; out of scope |
| 2.2 | interaction-type shared rules | CLOSED as terms: 014, 025 (34 terms, none clears the floor), 044 (med-chem rules), 048 |
| 3.1 | state-conditioned symmetry (trimer vs monomer) | RUNNING: P1 in `PREREG_designed_context.md` (dimer, b5, POR-FMN; trimer needs a self-hosted engine) |
| 3.2 | uncertainty over stereo/conformational alternatives | PARTLY CLOSED: 037 (minority report), 032 (conformer transfer); microstate input audit is T3 |
| 4.1 | learnable distance cutoffs | model internals; out of scope |
| 4.2 | uncertainty-weighted physical interactions | CLOSED in its confidence form: engine confidence ranks at chance in two engines (001, 009 H); 029 repack cost |
| 5.1 | evolutionary evidence weighted by structural context | CLOSED/GATED: MSA depth/tailoring 035, 016; MSA-in-the-loop only helps via matched conditioning |
| 5.2 | cross-state consistency | RUNNING in part: P1/P2 (partner and binder states); crystal templates over 210-216 refuted 028 |
| 6.1 | pretrain on structural disagreement | needs training; out of scope |
| 6.2 | pretrain on counterfactual perturbations | needs training; the physics analogue (repack demand) is 029, closed |
| 7.1 | relative conformational ranking | CLOSED as a learned head: 048 (no addition to consensus); its metric-aligned unfitted form is T4 |
| 7.2 | local-change consistency after mutation | CLOSED: cross-target P450 universe 012, 048, 030 |
| 8.1 | learned physical residual on MM energy | CLOSED family: 014, 025, 044, 049, 051 |
| 8.2 | state-dependent energy / metastable states | CLOSED for MD: 046 (admits 33% vs 60% line); BioEmu 2 arms A4/A5 running |
| 9.1 | condition on experimental state | T2 (cryo-EM vs X-ray census) |
| 9.2 | condition on measurement process | T2 |
| 10.1 | mechanistically linked heads (PB validity with coordinates) | RUNNING: A5 arm R (BioEmu 2 repair of PoseBusters failures) |
| 10.2 | cross-resolution consistency | out of scope |
| 11.1 | uncertainty separated by source | PARTLY DONE: 012 (catastrophe detector scales with pool uncertainty), 016, 034 |
| 11.2 | uncertainty over whole ensembles | DONE as pool geometry: 037 (the pool's own geometry is spent) |
| 11.3 | decision-aware uncertainty | T4 (select by expected metric, not by centroid distance) |
| 12.1 | protonation/tautomer jointly with pose | T3 (audit only; tautomer REFERENCES were tried, IDEAS.md B3: +0.049 vs sweep +0.041, delta inside noise) |
| 12.2 | validity across the trajectory | needs engine internals; post-hoc analogue is A5 arm R |
| 10.3, 6.3, 1.3, 2.3, 3.3, 4.3, 5.3, 7.3, 8.3, 9.3, 11.3(a), 12.3 | activity-track items | sibling repo; only T9 touches activity data (read-only) |

## The four experiments (gates frozen now)
Noise floor from FINDING 007/011: a random feature reaches +0.0138 at the 95th percentile; the shipped consensus selector is +0.0381 over random (null 99th percentile +0.0179). Anything a new selector adds must clear +0.010 over the incumbent with a ligand-bootstrap CI excluding 0 (20,000 draws, seed 1).

**T4 - metric-aligned minimum-Bayes-risk selection (ideas 7.1, 11.3).** The shipped selector picks the Boltz pose with the smallest mean Chamfer distance, in the heme frame, to same-ligand poses of independent engines. Chamfer is not the scored metric. T4 uses the scored metric as the utility: each Boltz pose is scored by its mean LDDT-PLI computed AGAINST each independent reference pose (reference pose as pseudo-truth), and the pose with the highest mean is selected. No fitted parameters; same reference set, same >= 4 genuinely independent references with duplicates removed, same val87b unsteered pool.
PASS: selected score exceeds the incumbent medoid by >= +0.010 with CI excluding 0 on the 87, AND the gain is not confined to the Type II stratum alone (reported by class; Type I n=15 descriptive). Also reported PoseBusters-gated (best by the criterion among PB-passing poses). FAIL = within +/-0.010 of the incumbent or worse.

**T3 - microstate input audit (ideas 12.1, 3.2).** For each of the 87 validation ligands compare the SMILES we feed the engines with the crystal ligand's own molecule (CCD ideal/model coordinates): formal charge, hydrogen count on ring nitrogens (tautomer), and which stereocentres are defined in our input but absent or opposite in the crystal. Gate G0: if fewer than 10% of ligands (9 of 87) mismatch on any of these, the idea is NOT MATERIAL and stops. If >= 10%, compare per-ligand pool mean and oracle LDDT-PLI of mismatched vs matched ligands at matched headroom (FINDING 036 convention: match on oracle before comparing means); a difference >= 0.05 with CI excluding 0 is MATERIAL and licenses one follow-up pre-registration (re-folding the mismatched ligands with the crystal's microstate). Test-ligand SMILES are NOT audited unless T3 is MATERIAL.

**T2 - measurement-process census (ideas 9.1, 9.2).** Among the 116 CYP3A4 PDB entries, label each by experimental method from the deposited file (`_exptl.method`: X-ray, electron microscopy, other). Gate G0: at least 5 cryo-EM entries with a bound ligand, otherwise NOT TESTABLE and stops (stated as data absence, not a negative). If testable: compare the F/G-loop (residues 205-220) CA positions and a pocket-opening proxy (number of CA within 12 A of the iron-to-F/G-loop axis, or ligand-site volume from a probe-sphere grid) between cryo-EM and X-ray entries with the same ligand class where possible; report effect size against the X-ray entry-to-entry spread. This is descriptive: it can say whether a crystal-to-cryo-EM pocket shift exists in public data (a candidate for the unexplained 0.13 between our 0.527 validation estimate and the 0.395 plain-Boltz leaderboard baseline), not fix it.

**T9 - activity-structure bridge on validation ligands only (idea 10.3 and the 'lack of data is information' direction).** Match the 87 validation ligands to the public activity training CSVs in the sibling repo's data folder (`cyp-challenge-TRAIN_inhibition.csv`, `..._TDI.csv`, `..._single-concentration-TRAIN.csv`, `..._Emax.csv`) by InChIKey (read only; no writes there). Gate G0: at least 30 matched ligands. If met: Spearman of potency (and TDI/Emax flags) against per-ligand selected LDDT-PLI, pool oracle and Type II status, then partial correlation controlling for Type II/I class and heavy-atom count. PASS: |partial rho| >= 0.30 with p < 0.01. A pass licenses only a REGIME FLAG (budget allocation), not a selector, because mode-level features have already been shown unable to rank poses within a ligand (memory `cyp-mode-level-features-cannot-select`). The test set's 15 ligands that appear in the activity training set are NOT looked at.

## Expectation stated in advance
T4 is the only one with a plausible mechanism for a real gain (it optimises the actual metric; the incumbent optimises a proxy), but the incumbent's rank-8 problem (FINDING 037) says the pool's geometry may already be spent, so the prior is modest. T3 and T2 are most likely NOT MATERIAL / NOT TESTABLE and are cheap enough to settle. T9 has a low prior. All outcomes, including these, become findings.
