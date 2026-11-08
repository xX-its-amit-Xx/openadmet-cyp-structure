# PROPOSAL - experimental dynamics data that structure predictors lack, for flexible and promiscuous pockets (CYP3A4, PXR)

Written 2026-11-07. Workstream W8 of `PREREG_postmortem_cyp3a4.md`, plus the literature half of W2. Audience: experimental collaborators. This is a proposal, not a result: nothing here was pre-registered and no new compute was run. Revised 2026-11-08 after FINDING 056 (`docs/FINDING_056_cyp3a4_postmortem.md`, `data/processed/postmortem/per_ligand.csv`): the CYP3A4 ligand panels are now the actual failure ligands among the 20 released test truths (section 5), identified by OCNT id because the files carry no names. PXR ligands come from the PXR autopsy (FINDING 045, `data/processed/pxr_post/final_vs_oracle.csv`).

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

## 5. Failure ligands from the 20 released cryo-EM truths (FINDING 056)

The test ligands are blinded OCNT ids; the released files give no names, and I did not look them up, so they are identified by id only. All numbers are from `data/processed/postmortem/per_ligand.csv` and FINDING 056 (repo reading unless stated; the portal metric is not exactly reproduced, so FINDING 056's READING-SENSITIVE caveats carry over). Resolution of the truths is 2.5 to 3.6 A (repo). Loss budget: about 86% of the lost score is generation (no good pose in the pool), 14% selection; shipped poses are wrong by orientation (median 70 deg rotation, 1.23 A centroid) (repo).

| failure mode (FINDING 056) | ligands (OCNT-) | what the experiment must resolve |
|---|---|---|
| **Generation miss; the truth ligand is not admitted by the model's own pocket** (fraction of pool poses admitting it at 2.2 A or more: 0.0 to 0.2) | 2312554 (Type II, 0.0), 2313038 (II, 0.0), 2313429 (I, 0.0), 2315379 (I, 0.0), 2395645 (I, 0.0), 2395789 (II, 0.0), 2312966 (I, 0.1), 2395328 (I, 0.15), 2395503 (II, 0.15), 2395342 (I, 0.2) | The pocket geometry the ligand actually selects: side-chain states at Arg212 (largest pocket side-chain error, 2.7 A), Ile369 (2.0), Phe213 (1.8), Phe304 (1.6), Phe215 (1.1), plus Phe108 and Phe241. F/G-loop side chains are 1.79 A off against 0.93 A for the CA (repo). Needs per-ligand density at side-chain level, and whether those residues sit in one state or several. |
| **Generation miss even with all three engines** (union oracle below 0.5) | 2313429, 2395342, 2395460, 2535519 | The same, plus whether a second ligand site or a different binding mode is present (2313429 has two LIG residues, 8.3 and 4.8 A from Fe, and an altloc; repo). |
| **Fe-N: truth 2.5 to 3.0 A vs predicted 2.1 to 2.2 A** (Type II by the post-hoc 3.1 A rule; 6 of 10 would be Type I by the strict 2.6 A rule) | 2312554 (2.78), 2313038 (2.82), 2313300 (3.01), 2395415 (2.85), 2395457 (2.99), 2395789 (2.75); borderline 2395464, 2395503, 2535519 (2.3 to 2.5) | Whether the long Fe-N is real (a partly bound, water-bridged or mixed-spin population) or a refinement and resolution effect. At 2.5 to 3.6 A resolution a 0.5 A distance is not independently determined (inference). A map-independent control is the heme spin-state response to ligand, which published CYP3A4 work already uses as a binding readout (Ks 14 uM, Hill 1.9 for midazolam) [S4]. |
| **Type I / non-coordinating** (10 of 20 by truth; shipped 0.465 vs 0.566 for Type II; oracle 0.512 vs 0.653) | 2312966, 2313397, 2313429, 2315379, 2395328, 2395342, 2395460, 2395645, 2395712, 2535422 | Where the ligand sits without an iron anchor, and in how many places: the deficit is in generation, not selection. Needs orientation populations per ligand, i.e. ensemble data, not one pose. |
| **Selection miss with a good pose in the pool** | 2313300 (0.245 shipped vs 0.627 available, rank 17), 2395464, 2395503 | Not a data problem for the experiment. Two of the three also have a long or borderline Fe-N or a multi-site truth, so label ambiguity may contribute. |
| **More than one LIG in the file** | 2313300 (sites 9.5 A apart), 2313429, 2395457 (3.0 vs 6.3 A from Fe; scores 0.606 vs about 0.2 by copy) | Which site is occupied at which ligand concentration. The midazolam HDX shows a second-site signature only at 60 uM, not 6 uM [S4]; two ketoconazoles bind in the crystal [S3]. |
| **Stereo-input issues** (SMILES changed after submission, 2026-10-24) | 2312966 (25% of pool matches final chirality), 2395415 (85%), 2312554 (95%); plus 2313038, where the shipped pose does not match its stereo (60% of pool) | Not a dynamics question. A 2.5 to 3.6 A map does not establish chirality either, and the truth chirality of 2312966 is unverified in FINDING 056. The fix is in ligand input, outside these experiments. |

## 6. Ranked shortlist ("biggest bang for the buck")

Ranking is by information per unit of collaborator effort, given what exists, and by whether the readout turns into a training or validation label. Cost tiers (inference): T0 = reanalysis of data already collected, T1 = weeks and standard core work, T2 = months and specialist development, T3 = a full structural campaign.

**What changed from the first version, and why.** (a) The test truths are themselves cryo-EM maps of the ligands that beat us, so the cheapest first step is no longer a new campaign but reanalysis of those maps (new P1 step A). (b) The error sits at side-chain level (F/G side chains 1.79 A vs CA 0.93 A, repo), the part HDX and DEER do not resolve, so DEER drops to last. (c) The Fe-N 2.5 to 3.0 vs 2.1 to 2.2 A discrepancy is a label-quality question that only a map-independent measurement can address, so a spectral-titration arm is added (P3). (d) Half the test set is Type I and its deficit is in generation; per-ligand state populations remain the label that matters, which keeps cryo-EM state classification first. (e) PXR proposals are unchanged: nothing in FINDING 056 touches PXR.

### P1. Reanalyse the 20 released cryo-EM data sets for ligand and loop heterogeneity, then extend with a titration series (T0, then T3; builds on [S1])
- **Step A (T0):** if the raw particle stacks behind the 20 released maps are available (unknown: neither the dataset card nor FINDING 056 says), classify them for alternative F/G-loop and Arg212/Phe213/Phe215/Phe304/Ile369 states and alternative ligand poses, starting with the ten non-admitting ligands (table, row 1) and the four that stay below 0.5 with all engines. Multi-conformer modelling of the qFit type is a poor fit at 2.5 to 3.6 A (reliable detection needs about 1.8 to 2.0 A or better; cryo-EM use is "exploratory") [S13], so use 3D classification and map differences first (inference).
- **Step B (T3):** a ligand series on the truncated trimer construct [S1], each ligand at about Kd and 10x Kd [S4], raw stacks deposited.
- **Ligands:** the rows above, with 2395436 (Type II, Fe-N 2.03 A, shipped 0.905) as a control where the pipeline already works.
- **Readout:** per ligand, populations of loop and side-chain states and pose classes; second-site occupancy for 2313300, 2313429, 2395457.
- **Use:** multi-label ground truth for model scoring; held-out F/G conformations for BioEmu 2 and MD coverage checks (F13/W5, which FINDING 056 left untested); a test of FINDING 024's "right pocket, wrong turn" against FINDING 056's "the pocket does not admit the ligand".
- **Falsified if:** reclassification finds one loop and side-chain state and one pose class per ligand, putting the failure on the model side, not the data side.

### P2. Differential HDX-MS over the failure ligands, two membrane mimetics, with a concentration series (T1)
- **Protein:** truncated CYP3A4 in POPC nanodiscs and lipid-free, no reductase [S4-S6].
- **Ligands:** non-admitting Type I and Type II failures (for example 2313429, 2395342, 2395460, 2395645, 2312554) against 2395436 as a working-pipeline control (2313038 is a non-admitting Type II, so it counts as a failure, not a control), plus midazolam and ketoconazole as anchors to the published data.
- **Conditions:** at least three independent reactions per time point, labelling from roughly 10 s to hours, report coverage and back-exchange [S16]; 1x and 10x Kd, because second-site effects appeared only at 60 uM [S4]; cover helix G'/G, where [S6] had gaps.
- **Readout and use:** a ligand-by-region uptake matrix and a per-ligand F/G mobility scalar; test whether ligands the pool cannot orient perturb F/G more than those it can; check that MD and BioEmu 2 ensembles move in the same regions.
- **Falsified if:** F/G uptake does not separate the failure ligands from 2395436, or does not reproduce across mimetics.
- **Limit:** peptide level, no pose or rotamer; "no difference" means none within the window [S16].

### P3. Map-independent coordination and occupancy check for the Type II ligands (T1; new)
- **System:** purified CYP3A4 (soluble or nanodisc) titrated with the six long-Fe-N Type II ligands (2312554, 2313038, 2313300, 2395415, 2395457, 2395789) and two short-Fe-N controls (2395436, 2395464).
- **Readout:** heme spin-state spectral titration (Ks, Hill coefficient), the method [S4] used for midazolam, fitting one versus two sites. It gives no distance; it says whether the ligand-iron interaction is the full Type II interaction that 2.1 to 2.2 A models assume (inference).
- **Use:** decides whether the cryo-EM Fe-N offset is a label property (then an iron term should be calibrated per modality, FINDING 056 hypothesis 3) or real chemistry (then 2.1 to 2.2 A models are over-coordinated).
- **Falsified if:** the six long-Fe-N ligands titrate indistinguishably from the controls, which points to the offset being map resolution.
- **Limit:** says nothing about the rest of the pose.

### P4. PXR LBD: HDX plus multi-copy, multi-temperature crystallography for the worst drug-like ligands (T2; unchanged)
- **Protein:** hPXR LBD, P2(1)2(1)2(1) dimer as in the challenge crystals (repo).
- **Ligands (repo, FINDING 045):** x02746-1 (DL65, oracle 0.24), x03406-1 (DL26, 0.26), x03117-1 (DL43, 0.34); fragments x01334-1, x01287-1; the 17 second-site ligands and 17 with no crystal H-bond (final 0.448 vs 0.58).
- **Conditions:** HDX with and without ligand and coactivator or corepressor peptide as in [S10]; crystallography at several temperatures on one crystal form, modelled per chain with a multi-conformer tool [S15, S13]. Resolution is the open risk: the PXR entries I opened are about 2.7 A [S9].
- **Readout and use:** per-chain alternates (21 of 132 ligands have chain A and B copies more than 2 A apart, repo) as signal or packing noise; HDX protection across the 172-211 insert and AF-2.
- **Falsified if:** A/B differences collapse at higher resolution or temperature, or HDX shows no ligand-specific change in the insert.
- Reporter-cell and organoid readouts (PXR/CYP3A4-promoter reporters; hiPSC intestinal organoids with rifampicin as control [S18]) are used only as a cheap activity triage to choose which of these ligands justify crystallography. They give function, not structure (section 4).

### P5. DEER across the CYP3A4 F/G roof in nanodiscs (T2; demoted)
- **Protein:** cysteine-depleted truncated CYP3A4 [S7] with new pairs spanning F-F' and F/G to a rigid reference, in nanodiscs.
- **Ligands:** midazolam, ketoconazole, ritonavir (to reproduce [S7]) plus two or three failure ligands.
- **Why demoted:** distance distributions report backbone-scale heterogeneity, while FINDING 056 locates the error in side chains. It can still weight states found in P1, and [S7] found midazolam widened the G region without a dominant state.
- **Falsified if:** distributions with and without the failure ligands are indistinguishable in nanodiscs.
- NMR stays optional: the CYP106A2 study resolved multiple states but assigned only about 70% of residues [S8].

## 7. What these experiments cannot fix (tied to FINDING 056 F14)

FINDING 056 leaves a remainder that more data do not touch:
- **Label limits.** The truths are 2.5 to 3.6 A cryo-EM. The Fe-N offset (mean gap 0.49 A, model minus truth), ligand chirality, and which copy or site the portal scores (2395457 scores 0.606 on one copy and about 0.2 on the other) are properties of the label and the scoring, not of the biology. P3 can say whether the offset is real; nothing here can make a 3 A map define a 0.5 A distance or a chiral centre.
- **Stereo and input errors.** Four ligands have chirality mismatches between SMILES and shipped pose (F10). That is a pipeline fix; no dynamics experiment addresses it.
- **Weak within-ligand ranking.** Selection beat the pool mean by +0.043, but rank skill is weak (mean rho +0.176; oracle median rank 10.5 against chance 10; repo). Richer ensembles help only if a model can rank them, and no experiment here supplies that.
- **Other teams reached poses our pool lacked** on 7 ligands (up to +0.22 over our oracle; repo). The proposed labels can measure that generation gap but not close it.
- **Four ligands stay under 0.5 with all three engines** (2313429, 2395342, 2395460, 2535519). If P1 finds a single state and a single pose for them, the missing piece is model-side.
- **Scale.** n = 20 (10 on the live board), SE about 0.04 to 0.05. Even perfect data for these ligands would not make small selector or weight differences resolvable without a larger held-out set.

## 8. What newer models do differently beyond training data (W2 reading notes)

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

What this means for the proposals: both models are *structurally able* to take a few restraints (Mol-1 constraints, BioEmu 2 contact conditioning), so P1, P2 and P5 should return **residue contacts, region flags and state populations** in a form those interfaces accept. Whether such restraints help is untested here; the closest repo result is that peripheral-contact restraints are closed only in selector form (FINDING 045 addendum).

## 9. Sequencing

1. P1 step A (reanalysis, if raw data are public), P2 (HDX) and P3 (spin-state titration) can start now with standard facilities and decide whether loop mobility or the iron offset separates failure ligands from controls.
2. P1 step B extends the pipeline that produced the truths; its list can be cut to the ten non-admitting ligands plus controls.
3. P4 and P5 are only worth running if P1 or P2 show a ligand-specific loop or insert signal.

## 10. Sources (verified = opened and read this session)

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
