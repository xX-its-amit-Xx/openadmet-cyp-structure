# FINDING 057 - cross-challenge failure atlas (CYP3A4 vs PXR) and an elimination filter: a real residue-level pattern, carried by the truth B-factor; no ligand-level pattern; no transferable safe filter

**Date:** 2026-11-08 | **Status:** descriptive, POST-HOC on released truth. Frame: `docs/PREREG_postmortem_cyp3a4.md` Amendment 1 (W9) and **Amendment 3 (commit ec35f14, written before any number below existed)**. Sections 4b and the "what drives it" lines are labelled post-hoc additions.
**Code:** `scripts/atlas/` (`s1_fetch_priors, s2_residues, s3_descriptors, s4_loco, s4b_ablation, s5a_filter_metrics, s5b_posebusters, s5c_filter_eval`, `common`). **Tables:** `data/processed/atlas/` (1.7 MB). Heavy intermediates (150 MB of public prior mmCIFs, caches) stay on D:/cyp_scratch/atlas.

## 0. Headline
1. **Residue level: a shared pattern passes the pre-set bar, but one truth-derived descriptor carries all of it.** Hard residue (side-chain RMSD >= 2.0 A, residues within 12 A of the ligand): train PXR -> test CYP3A4 AUC **0.718** [0.69, 0.75]; train CYP3A4 -> test PXR **0.716** [0.70, 0.73] (both >= 0.65, permutation p = 0.002). Without the truth B-factor z the same model falls to **0.534 / 0.567**; the B-factor alone gives **0.713 / 0.724**. So: "residues with high local B in the truth are the ones whose side chains we get wrong" replicates across a cryo-EM trimer and X-ray dimers. That is a label-quality / flexibility statement, computable only from the truth, so it is an atlas finding, not a predictor.
2. **Ligand level: no shared pattern.** Hard ligand (shipped LDDT-PLI < 0.5): PXR -> CYP3A4 AUC **0.571** [0.30, 0.83]; CYP3A4 -> PXR **0.613** [0.53, 0.69]. Fails the bar in both directions. Oracle-label variant 0.493 / 0.576; mdl-reading variant 0.226 / 0.408 (below chance). Within-challenge grouped CV reaches 0.72-0.83, so each challenge has structure that does not transfer.
3. **Template availability barely varies** (mean coverage 0.98 CYP3A4, 0.99 PXR), so it cannot explain failures except in one place: CYP3A4 F/G loop 205-220 has coverage 0.83 (vs 1.00) and **27% hard residues vs 12%** elsewhere.
4. **Elimination filter: no transferable "safe" rule that does real work.** Cross-challenge min/max bounds fail the <= 1% false-reject bar for every rule that rejects anything (table in section 3). The only rule that is safe on CYP3A4 truths and rejects poses is C1 (clash < 2.2 A): 0/20 truths rejected, rejects 18/400 pool poses, **all wrong** (precision 1.00), but that is 7.7% of wrong poses and the pool oracle/selection do not move (0.4522 -> 0.4522; random-deletion null 0.4532 [0.447, 0.463]). On PXR the same rule rejects **13/184 truths (7.1%)**, so it is not safe there and the Amendment-1 assumption "no truth clashes below 2.2 A" is **falsified for the PXR set** as measured here (heavy-atom environment of the scored chain only).
5. **PoseBusters is not safe on truths either** (25% of CYP3A4 cryo-EM truths and 9.8% of PXR truths fail >= 1 check) yet as the portal's own gate it still pays: filtering CYP3A4 poses by PB lifts selection from 0.4522 to **0.5156** (+0.063), well above the random-deletion null (95th percentile 0.466).

## 1. Data actually used (valid / excluded)
- Truth: CYP3A4 20 cryo-EM trimers (primary copy chain), PXR 184 X-ray dimers. Predicted protein: CYP3A4 shipped pose; PXR final entry `prot_rescue8`. **x03063-1 excluded** (no chain A protein in the submitted pose; `geom_failed.csv`), so PXR n = 183 structures for the atlas, 184 truths for the filter.
- Residue unit: 12 A shell of the truth ligand, Gly/Ala excluded: **1,810 CYP3A4 residues (13.9% hard), 17,624 PXR residues (12.5% hard)**. Ligand unit: 20 CYP3A4 (7 hard = 35%), 183 PXR (81 hard = 44%).
- Public priors (RCSB, queried by UniProt, released before cutoff): CYP3A4 P08684, 122 structures used (cutoff 2026-09-08); PXR O75469, 80 used (all released <= 2025-11-05; cutoff taken as the HF dataset creation date 2026-03-16, the earliest public marker found; no entry falls between, so the choice is immaterial). Max Tanimoto of a test ligand to prior ligands: CYP3A4 median 0.20, PXR 0.195 (max 0.34 / 0.32): no close analogue in either.
- **R7 conservation:** CYP3A4 only (6,979-sequence MSA). No PXR MSA exists on disk, so per the amendment R7 is dropped from the cross-challenge model. Within CYP3A4, mean conservation of hard vs not-hard residues is 0.39 vs 0.42 (no signal).
- **PoseBusters on the PXR pool was NOT run** (about 3 s per pose, 1,942 poses; stopped after the 204 truths to respect CPU headroom). PXR-pool statements about PB are therefore absent, not negative. CYP3A4 pool PB comes from the earlier post-mortem run.

## 2. Atlas results
| analysis | train -> test | AUC [95% bootstrap CI over structures] | perm p | within-structure AUC | n test (pos) |
|---|---|---|---|---|---|
| residue, hard = sc-RMSD >= 2 A (pre-set) | PXR -> CYP3A4 | **0.718** [0.691, 0.746] | 0.002 | 0.720 | 1,810 (252) |
| | CYP3A4 -> PXR | **0.716** [0.704, 0.726] | 0.002 | 0.713 | 17,624 (2,210) |
| sensitivity: sc-RMSD >= 3 A | PXR -> CYP3A4 / CYP3A4 -> PXR | 0.811 / 0.723 | 0.002 | 0.778 / 0.698 | |
| sensitivity: residues <= 6 A from ligand | same | 0.689 / 0.768 | 0.002 | 0.655 / 0.787 | |
| ligand, hard = shipped < 0.5 | PXR -> CYP3A4 | 0.571 [0.30, 0.83] | 0.33 | | 20 (7) |
| | CYP3A4 -> PXR | 0.613 [0.53, 0.69] | 0.003 | | 183 (81) |
| ligand, hard = pool oracle < 0.5 | both | 0.493 / 0.576 | 0.49 / 0.064 | | |
| ligand, mdl reading | both | 0.226 / 0.408 | 0.97 / 0.98 | | |

Claim rule (both directions >= 0.65): **residue level PASS, ligand level FAIL.** Within-challenge grouped 5-fold CV ceilings: residue 0.755 (PXR) / 0.802 (CYP3A4); ligand 0.717 / 0.758.

**4b. What drives the residue result (post-hoc ablation, `loco_residue_ablation.csv`).**

| features | PXR -> CYP3A4 | CYP3A4 -> PXR |
|---|---|---|
| all 11 | 0.718 | 0.716 |
| without Bz | 0.534 [0.505, 0.565] | 0.567 [0.552, 0.581] |
| Bz only | 0.713 | 0.724 |
| without Bz and distance | 0.537 | 0.575 |

Single-descriptor AUCs (sign from the training challenge) are near 0.5 for region type, gating-loop flag (hard rate 18% CYP3A4 / 20% PXR vs 14% / 12% otherwise), occupancy flag (constant), residue-type classes and ligand distance. Template coverage is 0.61 / 0.53. The pre-set loop/gating-loop hypothesis is therefore **only weakly supported** (higher hard rates, no discriminating power). Largest recurrent CYP3A4 hard residues (>= 8 ligands): Asp217 (15/15), Arg446, Lys173, Thr207, Ser299, Arg212 (76%), Ile184, Ile369 (55%): the F/G-loop and surface residues, consistent with FINDING 056 F9.

Ligand-level single descriptors (descriptive, sign from training challenge, n = 20 on the CYP3A4 side so not claims): heavy-atom count 0.76 (PXR -> CYP3A4) but 0.59 the other way; rotatable bonds 0.69 / 0.65; Fsp3 0.74 / 0.55; pocket B-z 0.51 / 0.69. Nothing is stable across both directions; hard ligands are larger and more flexible in both challenges (heavy atoms 24.7 vs 22.3, 21.0 vs 19.3; rotatable bonds 5.0 vs 4.1, 3.8 vs 2.6), the direction agrees but the discrimination does not transfer.

## 3. Elimination filter
Truth constraint ranges (`truth_constraint_ranges.csv`, Fe excluded from the CYP3A4 environment): min ligand-protein distance CYP3A4 2.52-3.33 A, PXR 1.30-3.27 A (13 PXR truths below 2.2 A); buried fraction 0.72-1.0 vs 0.80-1.0; unique protein contacts 34-68 vs 26-87; contact density per ligand heavy atom 1.42-2.79 vs 1.57-4.11. CYP3A4 pool poses have lower contact density (mean 1.58 vs truth 2.21), but the ranges overlap heavily.

False-reject rate (FRR) of each rule on truths, and share of WRONG pool poses (LDDT-PLI < 0.5; CYP3A4 on the portal convention that a PB failure scores 0) it rejects. `filter_rules.csv`.

| bounds derived on -> tested on | rule | FRR truths | pass <= 1% | poses rejected | wrong poses rejected | right poses rejected | precision |
|---|---|---|---|---|---|---|---|
| PXR -> CYP3A4 | C1 clash < 2.2 A | 0/20 | yes | 18/400 | 7.7% | 0% | 1.00 |
| | C2 buried fraction | 2/20 (10%) | no | 15 | 4.3% | 3.0% | 0.67 |
| | C3 contact density | 1/20 (5%) | no | 1 | 0.4% | 0% | 1.00 |
| | C4 contact count | 0/20 | yes | 0 | 0% | 0% | n/a |
| | C5 PoseBusters | 5/20 (25%) | no | 55 | 23.6% | 0% | 1.00 |
| | C6a iron, X-ray window 1.8-2.6 A | 6/20 (30%) | no | 4 | 1.7% | 0% | 1.00 |
| | C6b iron, 1.8-3.1 A | 1/20 (5%) | no | 4 | 1.7% | 0% | 1.00 |
| CYP3A4 -> PXR | C1 | 13/184 (7.1%) | **no** | 137/1942 | 9.4% | 4.5% | 0.69 |
| | C2 | 0/184 | yes | 0 | 0% | 0% | n/a |
| | C3 | 46/184 (25%) | no | 405 | 12.5% | 30.0% | 0.31 |
| | C4 | 18/184 (9.8%) | no | 183 | 11.8% | 6.9% | 0.65 |
| | C5 PoseBusters (truths only) | 18/184 (9.8%) | no | not run | | | |

Leave-one-out bounds inside each challenge (`filter_loo_frr.csv`): PXR combined C2-C4 FRR 2.7% (still > 1%), CYP3A4 20% (n = 20 too small to bound anything). **Verdict: no rule transfers with <= 1% false rejects while rejecting anything useful.** The cryo-EM vs X-ray, size and pocket differences are the likely reason, not a physical law (a caveat stated in the amendment). The iron window needs the cryo-EM-aware 3.1 A (1/20 FRR) to be nearly safe, in line with FINDING 056 (truth N-Fe 2.5-3.0 A); even then it removes only 4 poses, all wrong.

**Pre-filter effect** (`filter_prefilter.csv`; selection = shipped cross-engine score on CYP3A4, `rmsd_to_medoid` approximation on PXR; zero ligands lost all survivors):

| pool | filter | rejected | oracle (all -> filtered) | selection (all -> filtered) | random-deletion null mean [5th, 95th pct] |
|---|---|---|---|---|---|
| CYP3A4 | safe cross rules (C1 + C4) | 18 | 0.5822 -> 0.5822 | 0.4522 -> 0.4522 | 0.4532 [0.447, 0.463] |
| CYP3A4 | PB gate | 55 | 0.5822 -> 0.5822 | 0.4522 -> **0.5156** | 0.4402 [0.408, 0.466] |
| CYP3A4 | all rules incl. C6a | 74 | 0.5822 -> 0.5822 | 0.4522 -> 0.5140 | 0.4411 [0.397, 0.489] |
| PXR | safe cross rule (C2 only) | 0 | 0.6845 | 0.5410 | |
| PXR | C1 (unsafe on PXR truths) | 137 | 0.6845 -> 0.6748 | 0.5410 -> 0.5419 | 0.5412 [0.540, 0.542] |

Rejection never helps the oracle (it can only lose poses). The only selection gain is the PB gate on CYP3A4, which is already in the shipped entry and which wrongly rejects a quarter of the cryo-EM truths. The "catastrophe detector" framing of FINDING 012 is thus supported only for PB and only because it zeroes poses on the portal; the geometric constraints add nothing.

## 4. Adjacent challenges and antibody-antigen data
- **Zika and "Sepiq":** no public truth found, and I did not touch the sibling session's `zk-prot` / `mol1-setup (zika project)` jobs or files. A web search for "Sepiq antibody challenge" returned nothing identifiable; the name is not confirmed with the user and nothing was assumed. A search for a public Zika antibody structure-prediction challenge on HF/OpenADMET/Adaptyv found none (only unrelated published Zika-antibody structures and the small-molecule ExpansionRx-OpenADMET challenge). **Recorded and stopped for both.**
- **Public antibody-antigen structure benchmarks (verification level stated):**
  1. *ABAG-docking benchmark*, Briefings in Bioinformatics 2024, 25(2):bbae048 (PMC10883643). Read: 112 non-redundant unbound-unbound antibody-antigen cases (plus 865 bound-unbound and 99 unbound-bound), complexes released after 2019-06-01, redundancy removed at >60% sequence identity with RMSD < 5 A; data at https://github.com/Zhaonan99/Antibody-antigen-complex-structure-benchmark-dataset. Verified from the paper text. No train/test split defined.
  2. *SAbDab* (Structural Antibody Database, Oxford OPIG), https://sabdab.opig.stats.ox.ac.uk/ (page titled "SAbDab2"). Existence confirmed; counts, licence and update terms NOT verified here. The source of time-split antibody sets.
  3. *RAbD* (60 antibody-antigen complexes for CDR-H3 redesign) as described in arXiv 2603.13431 and used with DockQ in arXiv 2503.01910 (dyAb). Seen in search snippets only; original release not read.
  4. *AlphaFold3 antibody/nanobody docking analysis* (PMC11838198; bioRxiv 2024.09.21.614257): reports ~20% success for AlphaFold2.3-Multimer antibody-antigen docking and links a correct CDR-H3 to high docking quality; snippets only.
  5. *AIntibody* community challenge (Bradbury et al., Oxford ORA record): an ongoing CASP-like in-silico antibody design challenge; the PDF text could not be read, so what it releases is NOT verified.
- **Could a loop/interface-class descriptor be tested?** Yes in principle on (1) and a SAbDab time split: the atlas descriptors map directly (CDR-H3 length / loop class in place of F/G loop, template availability = best sequence identity of a pre-cutoff framework or CDR-H3 cluster, interface B-factor in place of ligand-shell B). The CYP3A4/PXR lesson is that the truth B-factor, not the loop label, carried the signal, so a follow-up should pre-register the B-factor ablation up front and use a date split. **Nothing was downloaded or run on antibody data;** a follow-up prereg is required.

## 5. Caveats
- Hardness is defined by one threshold (2 A, with 3 A and 6 A shell sensitivity). Residues are strongly correlated within structures; the bootstrap is over structures, but CYP3A4 has only 20 of them.
- B-factors differ in meaning between cryo-EM (map-sharpening dependent) and X-ray; z-scoring within structure handles scale, not meaning. That the same z-score works in both is the finding, not proof of a shared mechanism.
- The PXR predicted protein is one submission's pose per ligand; CYP3A4's is the shipped pose. The pool "right/wrong" is the repo LDDT-PLI reading (the mdl reading was applied only to the ligand-label analysis).
- Template availability is coarse (nearly every residue is resolved in nearly every prior); a finer descriptor would be pocket-conformation similarity to the nearest prior, not tested.
- C1 on truths uses the scored chain only (no symmetry mates or second chain); the 13 PXR truths with contacts < 2.2 A were not inspected individually (possible alternative conformers, partially occupied ligands or covalent/chelated contacts).
- PoseBusters on truths used the repo's own `_pb_one` gate with the current SMILES; one CYP3A4 truth (2312966) fails sanitisation (the known SMILES/stereo issue of FINDING 056 F10).
