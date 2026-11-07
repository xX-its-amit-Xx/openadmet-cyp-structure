# PROPOSAL - experimental dynamics data that structure predictors lack, for flexible and promiscuous pockets (CYP3A4, PXR)

Written 2026-11-07. Workstream W8 of `PREREG_postmortem_cyp3a4.md`, plus the literature half of W2. Audience: experimental collaborators. This is a proposal, not a result: nothing here was pre-registered and no new compute was run. The CYP3A4 post-mortem table (FINDING 056) does not exist yet, so ligand choices below use the 87-ligand validation hard cases (`data/processed/binding_mode_per_ligand_cyp3a4.csv`, FINDINGS 024/027/028/033) and the PXR autopsy (FINDING 045, `data/processed/pxr_post/final_vs_oracle.csv`). They should be re-ranked when FINDING 056 lands.

Conventions. **[S#]** is a source I opened and read this session (list at the end, with what I could and could not see). **(inference)** marks my reasoning, not a literature claim. **(repo)** marks our own data. Claims I could not verify from an opened source were dropped; the dropped list is at the end.

## 1. What the models lack, in one paragraph

Our failure data say the same thing on two targets. On CYP3A4 the co-folded pocket is right at the backbone (pocket-lining CA 0.73 A) but excludes the crystal ligand in 71% of poses, the blockage sits at Phe215, Arg212 and Phe304 in the F/G loop, the model's side chains move 0.077 A between ligands where crystals move 0.723 A, and 3 x 100 ns apo MD admits only 33% of crystal ligands (repo: FINDINGS 024, 027, 028, 046). On PXR, 46% of pool poses are flipped or rotated, anchors are recovered and periphery is lost, 44% of poses sit within 2.2 A of the crystal protein's atoms, and 21 of 132 ligands have chain A and B copies differing by more than 2 A (repo: FINDING 045). In both, the missing information is the **distribution of pocket states a ligand selects, and the ligand's position within each**, not one more static structure. Static X-ray gives one lattice-selected state per ligand; the recent CYP3A4 cryo-EM preprint reports ligand density consistent with several mutually exclusive conformations and F/G-loop remodelling that is poorly resolved or unmodelled in many X-ray structures [S1]. The proposals below ask which experiments turn that into labelled, per-ligand, per-state data.

## 2. What already exists (so we do not propose it)

CYP3A4:
- Crystals: unliganded, metyrapone and progesterone at about 2.7 A, with a peripheral site above a Phe cluster and little protein change on binding [S2: Williams et al. 2004; resolution 2.73 A from the RCSB page for 1W0G]. Ketoconazole and erythromycin complexes show two different open conformations, active-site volume up more than 80%, two ketoconazoles bound, and several erythromycin binding modes [S3: Ekroos and Sjogren 2006].
- Cryo-EM: the truncated crystallography construct forms a symmetric trimer; unliganded and ligand-bound structures exist, with multi-conformation ligand density and F/G-loop remodelling [S1: Orta et al., bioRxiv 2026; resolutions, ligand identities and number of structures were not on the page I could read].
- HDX-MS: nanodisc CYP3A4 with midazolam at 0, 6 and 60 uM (0.92 uM protein, 83% D2O, 25 C, 88% coverage): most peptides unchanged at 6 uM, larger changes at 60 uM, increased exchange at the F and G helices and F' helix, decreased at beta3/4 and the K-to-beta1 loop; ketoconazole gave the opposite change at F' [S4: Redhair et al. 2020]. Ketoconazole in nanodiscs, 0 s to 24 h, 91% coverage: F/G highly accessible (up to about 60% exchange at 10 min), decreased accessibility at A, G and the G-F' loop, increased at C and J [S5: Treuheit et al. 2016]. Lipid-free, with reductase and substrates (BFC, testosterone, progesterone at 100 uM): global rigidification; helix F moderately rigidified, which the authors note contrasts with the nanodisc report; helix G'/G coverage was incomplete and its changes not significant [S6: Ducharme et al. 2021]. **The F/G result depends on membrane mimetic, ligand and coverage; that disagreement is itself the gap.**
- DEER: cysteine-depleted truncated CYP3A4, detergent (0.7% CHAPS), spin-label pairs on helices A to G and G/G'; ketoconazole and ritonavir shift distances by about 1 A; midazolam gives multiple weak peaks (about 31, 43, 52 A) read as increased G-helix heterogeneity, with the 52 A peak not stable in MD [S7: Chuo et al. 2019]. No F-to-F' loop pair, no nanodisc.
- Solution NMR on a different P450 (CYP106A2): peak multiplicity is not reduced by substrate, F-G loop among the most broadened regions, backbone assignment about 70%, about 400 uM sample, 800 MHz [S8: Wong et al. 2023]. I found no solution-NMR dynamics study of CYP3A4, no native-MS study of CYP3A4 ligand stoichiometry, and no room-temperature or multitemperature CYP3A4 crystallography in my searches (absence in my search, not proof of absence).

PXR:
- Crystals: first LBD structures at 2.76 A with SR12813 [S9: RCSB 1ILH; Watkins et al. 2001]; the 1ILH entry models 270 of 316 deposited residues. A review states several regions are unmodelled in crystals, the complete LBD has never been modelled, and the most mobile regions by B factor are the H1-to-beta1 loop with H2 (172-211), beta1'-H3 (227-238) and beta4-H7 (307-323) [S10: Buchman et al. 2018].
- HDX-MS: SJB7 (agonist) and SPA70 (antagonist) give similar protection patterns, no protection at AF-2 with SJB7, NCoR reduces AF-2 flexibility with the SPA70 complex; the authors note HDX cannot place AF-2 in space [S10]. Docking plus HDX placed SPA70 at the F288-W299-Y306 hot spot; W299A converts SPA70 from antagonist to agonist, attributed by MD to AF-2 position [S11: Huber et al. 2020].
- MD: apo LBD samples expanded and contracted states, pocket volume about 900 to 2000 A3 over 100 ns; the loop around 178-197 and the PXR-specific insert between alpha1 and alpha3 drive the motion; ligand binding damps it [S12: Chandran and Vishveshwara 2016].
- Not found: NMR, DEER or room-temperature crystallography of the PXR LBD in my searches.

## 3. Methods matrix

Time scales and resolutions marked [S] come from the cited paper's own conditions; the rest is **(inference)** and should be confirmed with the lab that runs it.

| method | what it would resolve for CYP3A4 F/G | for PXR | resolution / time scale | sample need | exists already |
|---|---|---|---|---|---|
| Multi-conformer cryo-EM, ligand series | which F/G state each ligand selects, ligand pose classes, trimer-copy differences | LBD is small; cryo-EM needs a scaffold (inference); low priority | near-atomic; static populations. qFit-type cryo-EM modelling is "more exploratory", needs maps better than about 2 A to be reliable [S13] | grids per ligand, 2+ concentrations | CYP3A4 trimer [S1] |
| Time-resolved cryo-EM | kinetics of F/G opening on ligand binding | not suited | demonstrated lower limit about 120 ms vitrification delay, 2.5 to 3.9 A for test proteins, ligand-scale binding not shown [S14] | mg/ml sample, ATP-type mixing shown, not small-molecule binding | none for P450 found |
| Room-temperature / multitemperature crystallography | alternative conformers at pocket, F/G if ordered | alt conformers incl. the dimer copies | eight datasets 100-310 K at 1.34-1.58 A on cyclophilin A; XFEL RT 1.75 A from 71 crystals [S15]. qFit detects alternatives best at 1.8-2.0 A or better [S13]. Published CYP3A4 and PXR crystals I opened are 2.7-2.8 A [S2, S3, S9] | well-diffracting crystals (the hard part, inference) | not found |
| HDX-MS | peptide-level protection by ligand, F/G, F', B-C | peptide-level protection incl. 172-211 insert, AF-2 | peptides, seconds to hours; needs at least 3 independent labelling reactions per time point, times spanning about 4 orders of magnitude, and "no difference" means none detected in that window [S16]; cannot give pose or atomic coordinates | low uM protein, nanodisc or soluble | CYP3A4 [S4-S6], PXR [S10] |
| NMR (methyl, relaxation dispersion) | exchange between F/G states per residue | LBD is NMR-sized (inference) | exchange rates: CYP106A2 exchange slower than about 100 per s from two-state fit [S8]; method detail beyond that unsourced | about 400 uM labelled protein [S8]; assignment is the cost | CYP3A4: none found |
| DEER | distance distributions across F/G | not proposed | distance populations; for CYP3A4 labels on A/G/G' in detergent [S7] | spin-labelled cysteine-depleted mutants | CYP3A4 [S7] |
| smFRET | single-molecule F/G dynamics | AF-2 dynamics | no P450 or NR smFRET source opened | labelled, immobilised | not verified |
| Native MS, ligand titration | stoichiometry of 1 vs 2 ligands per enzyme, cooperativity | stoichiometry | no source opened | uM, buffer-exchanged | not found for CYP3A4 |
| MicroED | ligand complexes from microcrystals, cocktail soaking | same | an abstract reports papain-E64 and variants from microcrystals soaked with ligand mixtures; resolution not stated [S17] | nanocrystals | not for CYP3A4 or PXR |

## 4. In vitro vs cellular, organoid and in vivo: what each can and cannot say

None of the following gives an atomic structure. They give functional or occupancy readouts that can **rank or filter** ligands before expensive structural work.

- **Purified protein in nanodisc or detergent (HDX, DEER, NMR, cryo-EM, crystallography):** structural or per-region dynamic readouts; membrane mimetic changes the answer (see F/G HDX discrepancies [S4-S6], DEER in CHAPS only [S7]).
- **Cell reporter, PXR to CYP3A4 promoter:** activation (agonist vs antagonist) per ligand; no pose. The antagonist/agonist switch seen with W299A [S11] shows function can flip with small structural changes, so reporter data are useful as labels for *which AF-2 state* a ligand favours, not for where it sits.
- **Human intestinal organoids:** hiPSC-derived organoids showed CYP3A4 induction by rifampicin and phenobarbital where Caco-2 did not (the effect in primary IEC model was not statistically significant) [S18: Janssen et al. 2021]. Readout is expression and midazolam hydroxylation, i.e. a functional PXR-axis response.
- **In vivo:** PXR/CYP3A4-humanized mice dosed with rifampicin (10 mg/kg for 3 days) gave a four-fold rise in intestinal P-gp protein while CYP3A4 was unchanged; readout is permeability and protein levels, with n of 3 for most groups [S19: Holmstock et al. 2013]. It reports the pharmacology of PXR activation in a whole animal, nothing about pose.

Honest bottom line: organoid and in vivo data can prioritise which PXR ligands matter and give activity labels for models; they cannot tell us what the pocket does.

## 5. Ranked shortlist ("biggest bang for the buck")

Ranking is by information per unit of collaborator effort given what already exists, and by whether the readout can be converted into a model-training label. Cost tiers (inference): T1 = weeks and standard core-facility work, T2 = months and specialist method development, T3 = a full structural campaign.

### P1. Ligand-titration cryo-EM of CYP3A4 with state classification (T3, but extends an existing pipeline [S1])
- **Protein:** the truncated CYP3A4 trimer construct from [S1].
- **Ligands from our failure data** (repo: lowest pool-oracle LDDT-PLI, 87-ligand validation set): 5AW (4K9U), 1RD (4K9T), J9K (4D78), NJ0 (7UFB), T0K (7UFD), all oracle 0.22 to 0.34 and all Type II iron coordinators; ritonavir-like in SMILES (inference). Add A1BNX (9MS1, oracle 0.32), and Type I contrasts MWY (6OOA), TCI (9PLJ), A1CIW (9PLK), because the blind set is 45% non-coordinating (repo). Control: ketoconazole (2V0M, in [S3]) where an X-ray reference exists.
- **Conditions:** each ligand at two concentrations (around Kd and 10x), because the midazolam HDX shows a second site appearing only at 60 uM, not 6 uM [S4]. Deposit raw particle stacks, not only maps.
- **Readout:** per ligand, the population of F/G-loop states and ligand pose classes from 3D classification and multi-conformer modelling [S13], including copies in the trimer.
- **Use:** (a) a ground truth that is **multi-label** (state populations), so a model is scored on covering the states instead of one pose; (b) a held-out set of F/G conformations for BioEmu 2 and MD coverage checks (W5); (c) test of whether our "wrong rotation in a right pocket" diagnosis (FINDING 024) is really a missing F/G state.
- **Falsified if:** for the hard ligands the maps show one F/G state indistinguishable from the X-ray entries and one pose class, which would put the failure back on the models, not on missing conformational data.

### P2. Differential HDX-MS across the ligand panel, two membrane mimetics (T1)
- **Protein:** truncated CYP3A4 as in the crystals and cryo-EM, in POPC nanodiscs and in a soluble (lipid-free) form, without reductase [S4-S6].
- **Ligands:** the P1 panel plus midazolam and ketoconazole as anchors to the published data.
- **Conditions:** follow the community recommendations: at least three independent reactions per time point, labelling from about 10 s to hours, report coverage and back-exchange [S16]; ligand concentrations at 1x and 10x Kd; explicitly cover helix G'/G, where [S6] had gaps.
- **Readout:** peptide-level uptake per ligand, with F/G, F', B-C and I-helix as the pre-declared regions.
- **Use:** a per-ligand scalar "F/G mobility change" and a ligand-by-region matrix, to (a) test whether ligands our models orient wrongly are exactly those that perturb F/G (a concrete test of the induced-fit-demand idea that FINDING 029 could not test without data), (b) check that MD/BioEmu 2 ensembles move in the same regions, (c) supply a weak label for training pocket-gating features.
- **Falsified if:** F/G uptake changes do not separate hard from easy ligands (no association with the per-ligand pool oracle) or do not reproduce between the two mimetics.
- **Limit:** peptide resolution, no pose, and "no change" only means none within the window [S16].

### P3. PXR LBD: HDX plus multi-conformer, multi-copy crystallography for the worst drug-like ligands (T2)
- **Protein:** hPXR LBD as used in the challenge crystals (P2(1)2(1)2(1), dimer; repo).
- **Ligands (repo, hardest by pool oracle):** x02746-1 (DL65, 328 Da, oracle 0.24), x03406-1 (DL26, 304 Da, 0.26), x03117-1 (DL43, 386 Da, 0.34); fragments x01334-1, x01287-1 (oracle 0.14 and 0.20); plus the 17 second-site ligands (more than 6 A from the main pocket) and the 17 with no crystal H-bond (final 0.448 vs 0.58 with one or more; repo FINDING 045).
- **Conditions:** HDX on the LBD with and without each ligand and with/without a coactivator or corepressor peptide, as in [S10]; crystallography at several temperatures on the same crystal form, modelled with a multi-conformer tool, per chain, following [S15] and [S13]. Resolution is the open risk: the PXR entries I opened are about 2.7 A [S9], below the 1.8-2.0 A where alternative-conformer detection is reliable [S13].
- **Readout:** (a) per-chain ligand poses and alternates, quantifying the chain-A/B disagreement (21 of 132 ligands, repo) as signal or crystal-packing noise; (b) HDX protection across the 172-211 insert and AF-2 for ligands the models flip.
- **Use:** converts the "truth is ambiguous" bound in FINDING 045 into a measured one; labelled data for rotation-ambiguous (no H-bond) ligands.
- **Falsified if:** the A/B differences collapse to one pose at higher resolution or temperature, or HDX shows no ligand-specific differences in the insert.

### P4. DEER (and optionally methyl-NMR) across the F/G roof of CYP3A4 in nanodiscs (T2)
- **Protein:** cysteine-depleted truncated CYP3A4 [S7], with *new* spin-label pairs spanning the F-F' loop and F/G to a rigid reference, in nanodiscs, not CHAPS.
- **Ligands:** midazolam, ketoconazole, ritonavir (to reproduce [S7]) plus two or three of the P1 hard ligands.
- **Readout:** distance distributions (populations, not single distances). [S7] saw midazolam widen the G region without one dominant state; the new pairs would test whether the F/G roof, where our models fail, is the heterogeneous part.
- **Use:** population weights to calibrate ensemble generators; distances can be passed as contact-type restraints to models that accept them (see section 6).
- **Falsified if:** distributions with and without the hard ligands are indistinguishable in nanodiscs, or are unstable in simulation as one DEER peak was in [S7].
- NMR note: the CYP106A2 study shows the approach resolves multiple states in a P450, but assignment covered about 70% of residues and was the bottleneck [S8]; for CYP3A4 I would treat NMR as optional.

### P5. Functional triage layer for PXR (T1): reporter and organoid readouts
- **Protein/system:** PXR/CYP3A4-promoter reporter cells, and hiPSC-derived intestinal organoids with rifampicin as the control inducer [S18].
- **Ligands:** the P3 set, plus W299A and wild-type paired comparisons for any antagonist-like hit [S11].
- **Readout:** agonist vs antagonist activity and potency, expression and midazolam hydroxylation.
- **Use:** low-cost labels that flag ligands where AF-2 state, not pocket pose, is the question; decide which of P3's ligands justify crystallography.
- **Falsified if:** reporter activity shows no relation to the HDX AF-2 protection or the pose classes found in P3. Say plainly: this gives function, not structure.

## 6. What newer models do differently beyond training data (W2 reading notes)

**Mol-1** (code Apache-2.0 at github.com/molence/Mol-1; technical report `assets/report.pdf`, read as extracted text) [S20, S21]:
- 577M parameters; diffusion structure generation plus a confidence head conditioned on trunk single and pair representations.
- A hybrid trunk: 8 Pairmixer-inspired blocks (triangle attention removed, triangle multiplicative updates kept, 448 pair channels) then 40 Pairformer blocks (320 pair channels); the report states about 60% of the FLOPs of the full baseline for comparable fitting.
- A training-time **recycling schedule** shifted toward deeper recycling (Beta-distribution over cycles) jointly scheduled with crop size; 10 recycling cycles at inference for the numbers it reports. This is an optimisation of *iterations*, not a new dynamics objective.
- PDB data only released before 2021-09-30; the report says it also uses curated and synthetic data, whose composition I could not find in the sections I read.
- A fine-tuned **constraint-conditioned** variant accepts SITE, EXCLUSION and CONTACT inputs (contacts 4.5 A heavy-atom threshold), trained with auxiliary losses on top of a native loss of 4.0 (MSE + smooth LDDT) + 0.03 distogram; the confidence head is frozen there. That is the one route by which new experimental data (HDX or DEER-derived contacts, cryo-EM-derived site residues) could enter at inference. Per the report both versions are on a web server; the GitHub release is the base model [S20, S21].
- Unknown or unstated: the weights licence (LICENSE file covers code and does not mention checkpoints [S22]), pre-training objective beyond the native losses above, the full data mixture, whether any ensemble or dynamics data are used. Our own result: Mol-1 on 28 pilot ligands was valid but not better, and the unseen subset (n=6) did not confirm (repo FINAL_REPORT, A8).

**BioEmu 2** (MIT; Hugging Face model card and GitHub README) [S23, S24]:
- About 500M-parameter diffusion-based all-atom score model; inputs are sequence, optional MSA, contact conditioning and method conditioning; trained on 189,745 PDB systems, about 8.0M AFDB and 50,651 Teddymer predicted structures, and about 19,400 Microsoft-generated MD trajectories across several sets (the card lists sets such as MSR_cath2, MSR_cath3 and MSR_pdbbind2020 [S24]).
- Three modes in the README: equilibrium sampling, structure prediction, and time-lagged propagation via implicit transfer operator models, plus contact conditioning and inference-time steering.
- Stated limits: outputs are hypotheses, frequencies are not calibrated Boltzmann probabilities, quality falls with shallow MSAs [S23, S24].
- Unknown: training objective, differences from BioEmu 1, ligand handling beyond "supplied ligands are supported", and any paper (none linked). Our own result: equilibrium mode was worse than baseline on CYP3A4 (M1 -0.084), while the propagation repair raised Protenix PoseBusters pass rate from 48% to 97% (repo FINAL_REPORT).

What this means for the proposals: both models are *structurally able* to take a few restraints (Mol-1 constraints, BioEmu 2 contact conditioning), so P2 to P4 should return **residue contacts, region flags and state populations** in a form those interfaces accept. Whether such restraints help is untested here; the closest repo result is that peripheral-contact restraints are closed only in selector form (FINDING 045 addendum).

## 7. Sequencing

1. P2 (HDX) and P5 (reporter) can start now with standard facilities and decide whether F/G or AF-2 mobility separates hard from easy ligands.
2. P1 uses the existing cryo-EM pipeline and gives the labels that matter most; its ligand list can be shortened to the five ritonavir-like hard ligands plus controls.
3. P3 and P4 are only worth running if P1 or P2 show a ligand-specific F/G or insert signal.

## 8. Sources (verified = opened and read this session)

- **S1** Orta AK, Schafer J-H, Correy GJ, ... Walters WP, Fraser JS. Structural Plasticity and Ligand Promiscuity of CYP3A4 Revealed by Cryo-EM. bioRxiv 2026. DOI 10.64898/2026.09.01.748687 (via https://sciety.org/articles/activity/10.64898/2026.09.01.748687; abstract only).
- **S2** Williams PA, Cosme J, Vinkovic DM, ... Jhoti H. Crystal structures of human cytochrome P450 3A4 bound to metyrapone and progesterone. Science 305:683, 2004. DOI 10.1126/science.1099736 (RCSB 1W0G page https://rcsb.org/structure/1W0G read for citation, resolution and missing residues; the finding about the peripheral site and little protein change comes from a search-result summary of the abstract, not from the paper text).
- **S3** Ekroos M, Sjogren T. Structural basis for ligand promiscuity in cytochrome P450 3A4. PNAS 103:13682, 2006. DOI 10.1073/pnas.0603236103 (RCSB 2J0D page, abstract summary only).
- **S4** Redhair M, Hackett JC, Pelletier RD, Atkins WM. Dynamics and Location of the Allosteric Midazolam Site in Cytochrome P450 3A4 in Lipid Nanodiscs. Biochemistry 59:766, 2020. DOI 10.1021/acs.biochem.9b01001 (https://pmc.ncbi.nlm.nih.gov/articles/PMC7245426).
- **S5** Treuheit NA, Redhair M, Kwon H, McClary WD, Guttman M, Sumida JP, Atkins WM. Membrane interactions, ligand-dependent dynamics, and stability of cytochrome P4503A4 in lipid nanodiscs. Biochemistry 55:1058, 2016. DOI 10.1021/acs.biochem.5b01313 (PMC4936277; title as given in a search result, not on the page I read).
- **S6** Ducharme J, Sevrioukova IF, Thibodeaux CJ, Auclair K. Structural Dynamics of Cytochrome P450 3A4 in the Presence of Substrates and Cytochrome P450 Reductase. Biochemistry 60:2259, 2021. DOI 10.1021/acs.biochem.1c00178 (PMC8711236).
- **S7** Chuo S-W, Liou S-H, Wang L-P, Britt RD, Poulos TL, Sevrioukova IF, Goodin DB. Conformational Response of N-Terminally Truncated Cytochrome P450 3A4 to Ligand Binding in Solution. Biochemistry 58:3903, 2019. DOI 10.1021/acs.biochem.9b00620 (PMC7048403).
- **S8** Wong NR, Sundar R, Kazanis S, Biswas J, Pochapsky TC. Conformational heterogeneity suggests multiple substrate binding modes in CYP106A2. J Inorg Biochem 241:112129, 2023. DOI 10.1016/j.jinorgbio.2023.112129 (PMC9992128).
- **S9** Watkins RE, Wisely GB, Moore LB, ... Redinbo MR. The human nuclear xenobiotic receptor PXR: structural determinants of directed promiscuity. Science 292:2329, 2001. DOI 10.1126/science.1060762 (RCSB 1ILH page: https://www.rcsb.org/structure/1ILH; the promiscuity statement is from a search summary of the abstract, not opened).
- **S10** Buchman CD, Chai SC, Chen T. A current structural perspective on PXR and CAR in drug metabolism. Expert Opin Drug Metab Toxicol 14:635, 2018. DOI 10.1080/17425255.2018.1476488 (PMC6002932).
- **S11** Huber AD, Wright WC, Lin W, ... Chen T. Mutation of a single amino acid of pregnane X receptor switches an antagonist to agonist by altering AF-2 helix positioning. Cell Mol Life Sci 78:317, 2020. DOI 10.1007/s00018-020-03505-y (PMC7529690).
- **S12** Chandran A, Vishveshwara S. Exploration of the conformational landscape in pregnane X receptor reveals a new binding pocket. Protein Sci 25:1989, 2016. DOI 10.1002/pro.3012 (PMC5079256).
- **S13** Wankowicz SA, Ravikumar A, Sharma S, ... Keedy DA, Fraser JS. Automated multiconformer model building for X-ray crystallography and cryo-EM. eLife 12:RP90606, 2024. DOI 10.7554/eLife.90606.3 (https://elifesciences.org/articles/90606).
- **S14** Alexandrescu L, Lessin W, Lander GC. 'Mix-it-up': accessible time-resolved cryo-EM on the millisecond timescale. IUCrJ 12:710, 2025. DOI 10.1107/S2052252525008838 (PMC12573921).
- **S15** Keedy DA, Kenner LR, Warkentin M, ... Fraser JS. Mapping the conformational landscape of a dynamic enzyme by multitemperature and XFEL crystallography. eLife 4:e07574, 2015. DOI 10.7554/eLife.07574 (https://elifesciences.org/articles/07574).
- **S16** Masson GR, Burke JE, Schriemer DC, Rand KD, et al. Recommendations for performing, interpreting and reporting HDX-MS experiments. Nat Methods 16:595, 2019. DOI 10.1038/s41592-019-0459-y (PMC6614034).
- **S17** Rodriguez JA. Leveraging MicroED to determine structures of protein-bound synthetic small molecules and natural products. Struct Dyn 12(5):A257, 2025 (ACA meeting abstract). DOI 10.1063/4.0001046 (PMC12585529).
- **S18** Janssen AWF, Duivenvoorde LPM, Rijkers D, ... Louisse J. Cytochrome P450 expression, induction and activity in human induced pluripotent stem cell-derived intestinal organoids and comparison with primary human intestinal epithelial cells and Caco2 cells. Arch Toxicol 95:907, 2021. DOI 10.1007/s00204-020-02953-6 (PDF read).
- **S19** Holmstock N, Gonzalez FJ, Baes M, Annaert P, Augustijns P. PXR/CYP3A4-humanized mice for studying drug-drug interactions involving intestinal P-glycoprotein. Mol Pharm 10:1056, 2013. DOI 10.1021/mp300512r (PMC3594649).
- **S20** Molence Bio. Mol-1 repository and README. https://github.com/molence/Mol-1 (Apache-2.0 for code).
- **S21** Molence Bio. Mol-1: Open Frontier Biomolecular Intelligence (technical report, 39 pages). https://github.com/molence/Mol-1/blob/main/assets/report.pdf (text extracted locally; Appendix A.1 and B read).
- **S22** Mol-1 LICENSE file, https://github.com/molence/Mol-1/blob/main/LICENSE.
- **S23** Microsoft. BioEmu-2 model card. https://huggingface.co/microsoft/bioemu2 (MIT).
- **S24** Microsoft. BioEmu-2 README and MODEL_CARD.md. https://github.com/microsoft/bioemu2.

**Dropped (could not open or verify, so not used as claims):** a native-MS review of protein-small-molecule interactions (Bennett et al., Chem Rev 2022; PubMed blocked); the methyl-TROSY review (Schutz and Sprangers 2020; pages unreachable) and therefore any size/timescale statement about methyl-TROSY or relaxation dispersion beyond S8; the P450cam DEER paper (PMC blocked); the SPA70/SJB7 primary paper (Lin et al. 2017, Nat Commun; paywalled redirect, so its HDX details are taken only from S10 and S11); the cellular thermal shift assay paper (Martinez Molina 2013; not opened); the cocktail-soaking MicroED preprint (Lin et al. 2025; search snippet only); the stand-alone Stresser et al. 2020 organoid paper (403); the smFRET literature; any claim about HDX/DEER/NMR on PXR beyond S10-S12. Third-party mirrors of BioEmu 2 (including a claimed 2026-10-19 release date) were not used.
