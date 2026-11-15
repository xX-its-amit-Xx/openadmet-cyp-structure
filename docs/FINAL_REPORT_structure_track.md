# Final report - OpenADMET CYP3A4 structure-prediction track

One-stop report. Scroll top to bottom: result, what we shipped, where we innovated, every wild idea we tried, every sane idea we tried (gain or loss, and why), the post-mortem against the released structures, what cannot be fixed, and what is still pending. The dev log (47+ findings, 25 pre-registrations) lives in `docs/README.md` and, visually, in the post-mortem dashboard; this document is the story, those are the evidence. Every number carries its finding (F###) or prereg (P:) reference.

Status date: 2026-11-12. Final scoring was 2026-11-03. Only 10 of the 20 test compounds are on the live board so far; the full ground truth is not all released, so the post-hoc analysis below is partial and will be re-run when the rest lands (section 9).

---

## 0. The plain-English version (start here if you are not a specialist)

**The problem.** Drugs work by fitting into a pocket on a protein, a bit like a key in a lock. CYP3A4 is the liver enzyme that breaks down about half of all medicines, so knowing exactly how a drug sits inside it matters. The challenge: given only the drug's chemical structure, predict a 3D picture of the drug inside CYP3A4. The organisers then compared our pictures with real ones from electron-microscope experiments and scored how close we were (0 = wrong, 1 = perfect).

**The tools.** Modern AI "co-folding" programs (Boltz-2, Protenix and others) draw the protein and drug together. They are good at the protein and at *where* the drug goes, but for CYP3A4 they often draw the drug **turned the wrong way round**. The real pocket is flexible and changes shape to hold each drug; the AI builds a stiff pocket that has no room for the real pose.

**What we submitted.** (1) Ask the AI for 20 guesses per drug. (2) Ask a second, independently built AI for its own guesses. (3) Pick the first AI's guess that the second AI's guesses most agree with, on the idea that when two unrelated programs agree, that pose is more likely right. (4) Throw out any guess that breaks basic chemistry rules (atoms overlapping, impossible bonds), because the scoring system gives such a guess zero. (5) Tell the AI the drug-bearing iron atom is bonded to the protein (it is, in real life), which fixes a geometry error.

**How we scored.** About 0.43 out of 1, 23rd of 59 teams. Our pick-the-best-guess step worked. The weakness is that our 20 guesses often did not contain a good pose, and no clever picking can choose something that is not on the table.

**What we tried beyond that.** Roughly 60 other ideas, from sensible (better scoring rules, more guesses, more chemistry physics) to wild (injecting 1.78 million artificial poses, simulating the protein moving, adding a second copy of the drug, new AI models, DNA/RNA-style foundation models). Almost all failed. We recorded every failure with the reason, because knowing what does not work is useful to the next team. Sections 4 and 5 list them all, with how much each helped or hurt.

**What we learned.** The core difficulty is that CYP3A4's pocket moves and the AI models treat it as rigid. Fixing that probably needs new experimental data on how the pocket moves (section 8), not another scoring trick.

**How to read the numbers.** Every table row cites a short code like F027 (a numbered write-up in `docs/`) or P: (a plan we wrote *before* looking at results, so we could not cheat). "Noise floor" means: a random guess often looks slightly good by luck, so a gain smaller than about +0.02 means nothing. A glossary of jargon is at the bottom.

**What is pending.** Only half of the true structures are public so far, so our full "what went wrong, drug by drug" comparison is partly done and will be completed when the rest are released (section 9).

---

## 1. TL;DR

- **Shipped one entry**: `submissions/03_drop_pbfilter.zip` (alias `450nm`). Board score **LDDT-PLI 0.4326 +- 0.0488, rank 23 of 59** (rank 3 of 19 on day one; the score never changed, the field grew; one SE is ~0.045, so neighbouring ranks are mostly ties).
- **Why we lost ground**: ~86% of the loss is *generation*, not selection. The co-folders place the heme and backbone correctly (CA 0.73 A) but build a rigid F/G-loop pocket that **excludes the true ligand pose 71% of the time** (F024, F027, F028). Our selector worked (+0.0381 over random on validation, +0.043 on the released test structures), but cannot choose a pose the pool does not contain.
- **What worked**: (1) cross-engine consensus selection, no fitted parameters (F011/F012); (2) the PoseBusters gate, because a single failed check zeroes the portal score (+0.065 recovered); (3) the heme-to-Cys442 covalent bond + a staged 6,979-sequence MSA, which fixes iron coordination geometry (median Fe-N 2.23 A, 84% in window).
- **What did not**: all ~30 scoring features, the whole physics scorer, every prior (crystal, PDB-wide, superfamily, analogue, water), pool expansion, depth, MD ensembles, partner contexts, second-ligand co-folding, fine-tuning, four new engines. Most are clean, pre-registered nulls, and they are the most reusable output of the project.
- **Biggest honest caveat**: our validation expectation (~0.54-0.58) was 0.12-0.15 above the board. We could not fully explain it; section 7 lists what the post-mortem did and did not establish, including that the repo scorer does not exactly reproduce the portal number.

---

## 2. What was submitted and how it was built

Recipe (one entry, 20 flat `<id>.pdb`, ligand residue `LIG`, heme kept; accepted 2026-10-05):

1. **Pool**: Boltz-2, 20 compounds x 20 samples on Explorer, Cys442 SG bonded to heme Fe, staged 6,979-sequence MSA (GPU nodes have no internet, so MSAs are precomputed on a login node; ~6.6 min/ligand on a V100).
2. **Reference**: independent Protenix-v2 poses from sampler sweeps (`num_recycles`/`num_steps` x 2 checkpoints, depth 8 median; F016, F038, F041).
3. **Selector** (`cypstruct.xengine.select()`, F011): score each Boltz pose by mean Chamfer distance, in the heme frame, to the independent reference poses of the same ligand; take the medoid.
4. **Gate**: restrict to PoseBusters-passing poses.

Two validation facts frame everything: pool oracle 0.6975 vs shipped selection 0.6164 (random 0.5769) on 87 CYP3A4 validation ligands; and the validation set is 83% Type II (coordinating) while the test set is ~45% Type I / peripheral (F033, F034).

---

## 3. Where we innovated

| # | Innovation | Why it is new / useful | Ref |
|---|---|---|---|
| 1 | **Cross-engine agreement as a selector** with zero fitted parameters, in a heme-anchored frame | Beats Boltz confidence (which ranks *below* random), generalises to 13 of 16 held-out P450 proteins and to PXR (+0.034), and is a *catastrophe detector* whose payoff is predictable from pool quality | F011, F012, F045 |
| 2 | **Showing that confidence fails in two independent architectures** (Boltz-2, Protenix-v2) | Within-ligand rho ~0 in both; the cross-model z-hybrid that won PXR has no foundation here | F001, F009 |
| 3 | **Count distinct poses, not jobs** | 39% of "replicates" were duplicates, protenix_v2 was deterministic (a 5,892-pose doubling was one file repeated), OpenProtein `diffusion_samples` varies only the protein; native Boltz gives 20/20 distinct | F009, F015, F034, F035 |
| 4 | **The PoseBusters gate as a scoring lever** | A failed check forces LDDT-PLI to 0; best *passing* pose is the right target | F-gate, F056 |
| 5 | **Noise-floor-first methodology** | A random feature scores +0.0138 at the 95th pct, so anything under ~+0.020 is noise; floors recomputed per population at 2x10^6 draws | F007, F039 |
| 6 | **Answer-recognition gate** ("hand the feature the true pose first") | Kills whole families of priors before building selectors; and the correction that it applies to priors, not within-ligand comparators | F030, F032, F036 |
| 7 | **BioEmu 2 propagation as a PoseBusters repair** | Lifts Protenix PB pass 48% -> 97% on 87 ligands | A5/A6 in `PREREG_engine_bakeoff.md` |
| 8 | **Mechanism of failure, quantified residue by residue** | 3 residues (Phe215, Arg212, Phe304) do 83% of the exclusion; pocket is rigid (0.077 A side-chain motion vs 0.723 A in crystals) | F027, F028 |
| 9 | **Cross-challenge failure atlas** (CYP3A4 vs PXR) | The only shared hard-residue signal is the truth B-factor | F057 |
| 10 | **Pre-registration discipline** with failures logged as findings | 47+ findings, mostly negative; retractions kept next to their reasoning | `docs/README.md` |

---

## 4. The crazy ideas we tried (and what each taught us)

Not all of these were run to a result; each row says which. We list them plainly because the unrun ones are also information.

| Idea | What we did | Outcome | Why | Ref |
|---|---|---|---|---|
| **Inject 1.78 million rigid ligand rotations** into the model's own pocket | Exhaustive orientation expansion to find poses the pool lacked | Oracle +0.011, selection **-0.015**; the selector rejected 99.83% of injected poses | Only 2% of orientations fit; 31 of 41 failures unreachable by any rigid rotation; the rigid pocket is the problem | F027 |
| **Co-fold a second copy of the ligand** (CYP3A4 is functionally multi-occupancy) | Two-ligand co-folding, plus an unrelated-ligand control | Second copy lands in the active site 12/15 (reproduces 2V0M's 9.3-9.8 A unprompted) but first copy gets worse: **-0.066** | The copy competes for the cavity; unrelated ligand worse still (-0.093) | F031, F-W001 |
| **Designed protein context**: dimer, cytochrome b5, POR-FMN partners | Co-fold with physiological partners to open the pocket | Does not open the pocket (P1 FAIL) | Partners do not move F/G 210-216 enough (0.40 A vs 0.50 A bar) | `PREREG_designed_context.md` |
| **Apo MD ensembles** (3 x 100 ns) to admit the crystal pose | Count crystal ligands admitted by >= 1% of frames | **33%** vs the 60% rule (co-fold 28.8%, static apo 6.9%) | Opening is not specific: random rotations admitted half as often as truth | F046 |
| **A new foundation model, Mol-1** | 28-ligand pilot, Cys442-Fe covalent bond, precomputed MSA | Valid (Fe-SG 280/280) and a COMPLEMENT (+0.043) that survives the extra-Boltz control, but unseen subset (n=6) does not confirm and weights licence is unstated; extension not run | Needs A100/H200 (V100 FP32 impractical) | A8 |
| **AlphaFold3, OpenBind-0, OpenDDE, Protenix-v2** | Pre-registered engine bake-off | AF3 blocked on weights provenance; others not BETTER; raw COMPLEMENT disappears after PB gating vs extra Boltz samples | A second engine adds oracle, not selectable score | F013, bake-off |
| **ATOMICA** (universal intermolecular-interaction embedding) as a pose scorer | Frozen embeddings, pre-registered ablation | Best feature +0.0148, below floor; separates rotated vs unrotated at AUC 0.95-0.97 but ranks real errors at chance | It is a **rigid-perturbation detector**, not a pose-quality scorer | `worldmodel/EXPERIMENT_atomica_selector.md` |
| **Fine-tune the co-folder** on the 87 ligands | Boltz-2 low-N fine-tune | **-0.03** vs a 0.81 baseline, monotonic in dose | Tiny labelled set; a P450-universe fine-tune is drafted but not run | F018, `PREREG_finetune_p450_admission.md` |
| **BioEmu 2 equilibrium mode** | Use its ensembles as a generator | Worse (M1 -0.084) | Ensembles of the protein alone do not place the ligand | bake-off A4 |
| **Fusion-ancestry hypothesis**: P450 evolved from a fused protein pair whose halves persist | Foldseek vs PDB100/AlphaFold, uncapped, on Explorer | No non-P450 relative; no two-chain complex reproduces the fold | Does **not** refute the hypothesis, only finds no structural support | F043 |
| **Functional analogues** (PXR/CAR/HSA/AGP/P-gp/BCRP) as pose priors | Look for the same ligand in other promiscuous binders | Killed at S0: 2 of 87 validation ligands, **0 of 20** test ligands have a complex | Similar-ligand versions untested | F042 |
| **PDB-wide interaction prior** (BioLiP2, 286k sites) | Does the prior recognise the crystal pose? | Failed gate, programme stopped (percentile 0.571/0.577 vs null p99 0.640) | Index is cofactor/polar heavy | F051 |
| **Crystal-water map** | 322 cleaned conserved waters | G1 FAIL (median percentile 0.60, need 0.70) | Per-ligand result bimodal | F049 |
| **Activity-structure bridge** (use the sibling activity data) | Match the 87 ligands to public CYP activity CSVs | Not testable: only 3 of 87 match | PDB drugs barely overlap the screening library | F055 |
| **Cryo-EM vs X-ray pocket shift** | Census of public CYP3A4 entries | Not testable: 116 of 116 are X-ray, 0 cryo-EM | Untested, **not refuted**; probably a real contributor to the validation-board gap | F054 |
| **A shared-embedding "world model" (JEPA-style) across protein, ligand, DNA and RNA**, with the user-requested DNA and RNA foundation models | Reconnaissance dossiers: Evo 2 / Borzoi / Enformer (DNA), RiNALMo / AIDO.RNA / RNA-FM (RNA), ATOMICA and Boltz-2 trunk (protein-ligand), a ChEMBL-scale affinity inventory, a CYP3A4 causal-evolution decomposition, a DEL-trained-model survey | **Surveyed, not run on this task.** The only world-model component actually evaluated on CYP3A4 poses is ATOMICA (above). No DNA/RNA/DEL embedding was used in any submitted pose. README status shows the acquisition and embedding waves pending | Constraint set: one contended GPU, a 4-day interim, no local disk; the plan itself had pre-registered kill criteria that were never reached. DEL: no public DEL-vs-CYP data located | `docs/worldmodel/*` |
| **Dynamics-data proposal** (time-resolved experiments with before/after snapshots) | Literature-grounded proposal with 24 verified sources, ranked shortlist | Proposal only | See section 8 | `PROPOSAL_dynamics_data_for_flexible_pockets.md` |

---

## 5. The sane ideas, with gain and loss

### 5.1 Selection (what the pool already contains)

| Idea | Result vs random / incumbent | Verdict | Ref |
|---|---|---|---|
| Boltz own confidence (`complex_ipde`) | **-0.0417** (worse than random) | Dead | F001, F011 |
| Pocket contacts + consensus medoid (first working selector) | +0.0220 held-out | Superseded | F003 |
| **Cross-engine Chamfer in the heme frame** (shipped) | **+0.0381**; correct on 75.9% of ligands; captures 32% of oracle gap | **Ships** | F011 |
| Splitting it into orientation / translation terms | orientation +0.0424 alone, ties incumbent (p=0.61) | No gain | F026 |
| Metric-aligned MBR (mean LDDT-PLI to references) | +0.0154 over incumbent, CI [-0.0023, +0.0337] | Real selector, not shown better | F052 |
| Tie-breaking top-2 | A perfect tie-break is worth +0.0129, below floor | No prize | F036 |
| Minority-cluster rescue | Perfect rescue +0.0427, but choosing the *majority* mode is worth +0.0546 | No prize; explains why the ranking inverts where the stake is | F037 |
| 30+ scoring features: anchor-local, steric, induced-fit repack, torsion typicality, donor priors | All null or anti-selective | Dead | F002, F006, F014, F025, F029, F032 |
| Whole CYP3A4 physics scorer (34 terms) | Fitted ensemble +0.0252 = its own null's maximum | Dead | F025 |
| Cross-target physics head | A3 minus A0 = -0.0029; hb_sat points the wrong way | Dead | F048 |
| Med-chem pose rules | Positive control has no power (iron anchor already saturated) | Inconclusive | F044 |

### 5.2 Generation (pool quality)

| Idea | Result | Verdict | Ref |
|---|---|---|---|
| Heme-Cys442 bond + 6,979-seq MSA | Median Fe-N 2.23 A, 84% in window | **Ships** (this fixed a falsified "co-folders never coordinate" claim) | F-C |
| Steer the donor atom to Fe | oracle -0.0023, selected -0.0278 | Null; dropped | F019 |
| More samples (depth) | Oracle keeps rising; selection converts ~29% of depth | Law measured; purchase not worth it | F004, F034, F035, F040 |
| More depth at *matched* conditioning | delta selected +0.0027 (p=0.87) | Null | F040 |
| Union pool with a second engine | +0.0375 oracle, ~0 score | Use as *reference* only | F013 |
| Sampler sweep as pool expansion | -0.0038 | Dead as pool; works as renewable reference | F016 |
| PoseBusters-passing restriction | +0.065 recovered | **Ships** | F056 |
| BioEmu 2 repair of failing poses | PB 48% -> 97%; repaired Protenix vs Boltz unstable across seeds; selector gains FAIL | Does not ship | A5-A7 |

### 5.3 Reference-set and cost engineering (reusable)

| Finding | Gain | Ref |
|---|---|---|
| Reference depth 8 vs 4 | +0.0076 (CI includes 0), but sd falls 33%: depth buys the downside | F041 |
| Depth is engines x settings; 100 ligands in <= 2h25m, $0 | Cheap enough to be a non-issue | F038 |
| Explorer is a working Boltz-2 venue offline | `docs/RUNBOOK_explorer_boltz.md` | F035 |

### 5.4 Input hygiene

| Check | Result | Ref |
|---|---|---|
| Microstate audit (charge/tautomer/stereo of 87 validation inputs vs crystal) | 0 of 87 mismatched | F053 |
| Crystal disorder as an oracle cap | Not material (rho -0.04) | F047 |
| Numbering bug (co-folders number 1..N) | Silently scored exactly 0.0; fixed | F021 |

---

## 6. Why CYP3A4 is the outlier (the mechanism, in one place)

- The family is solved (0.86 LDDT-PLI, 89% sub-2 A); **CYP3A4 alone is 0.555 / 33%** (F022). Family benchmarks are noise for this target.
- The error is **orientation**: whole-protein CA ~0.73 A, ligand centroid 1.07 A, but a **30.1 degree rotation** (F024). Protein accuracy does not predict ligand accuracy here (rho +0.03 vs +0.51 elsewhere), which kills templates, b5, and orthologues.
- The pocket the model builds is **rigid and excludes the truth**: 71% of poses clash below 2.2 A with the crystal ligand; 0 of 87 crystals do (F027). Phe215, Arg212, Phe304 do 83% of it (F028).
- Binds **strained conformers** with a sharp torsion prior that points the wrong way (F032); the crystallographic consensus is 4.5 A wide where the error to fix is 2.5 A (F030).
- Co-folders put Fe-N at 2.1-2.2 A; released truths show **2.5-3.0 A** (F056).

---

## 7. Post-mortem against the released cryo-EM structures (F056, F057)

Post-hoc, with the rules fixed in `PREREG_postmortem_cyp3a4.md` (3 amendments) before scoring. Truth-fit analyses are explicitly hypothesis-generating; any method change would need validation on non-test data.

- **Reproduction**: the board 0.4326 is **not exactly reproduced** by the repo scorer (0.4954 on the 10 live ligands); an "add model-only contacts" reading gives 0.419-0.441 (unconfirmed). We report both. Treat portal-side differences as unresolved.
- **Where the loss is**: pool oracle on the released structures 0.582 vs submitted 0.43; **86% generation, 14% selection**. Selection still beat random by +0.043; the PB gate was worth +0.064.
- **No scoring term or weight helps** when evaluated against the truth (F4/F5 tables); public-structure transfer fails (Tanimoto ~0.19 to anything public, F11).
- **Input issues**: 3 ligand SMILES gained stereo after we submitted.
- **Other teams reached poses our pool lacked** (per-ligand tables in the dashboard); the oracle-pose-in-our-pool question is answered per ligand in `data/processed/postmortem/per_ligand.csv`.
- **Cross-challenge atlas (PXR vs CYP3A4)**: shared hard-residue pattern passes the bar (AUC 0.72 both ways) but is carried by the **truth B-factor alone** (0.71/0.72; 0.53/0.57 without); no shared ligand-level pattern; **no safe transferable elimination filter**: PoseBusters rejects 25%/9.8% of truths yet still gives +0.063; clash rules reject 7.1% of PXR truths (F057).
- **Dashboard**: `scripts/viz/build_postmortem.py` builds a static page with side-by-side 3D truth / submitted / oracle poses, residue error map and before/after regions (54.5 MB; generated, not yet deployed; 3D viewer awaiting a browser check).

---

## 8. What cannot be recovered, and the highest-leverage next data

**Irrecoverable with the current approach** (from F056 + the proposal): orientation errors driven by a rigid, F/G-loop-excluding pocket; ligands whose truth has multiple mutually exclusive conformations (the submission format admits one pose, F-W002); residues whose hardness is just high B-factor in the truth; the cryo-EM vs X-ray shift (untestable from public data).

**Highest-bang data strategy** (`docs/PROPOSAL_dynamics_data_for_flexible_pockets.md`, 24 verified sources, ranked): time-resolved / multi-state structural data on the F/G loop and apo/holo pairs, plus a P450-universe fine-tuning learning curve (BioEmu 2 and Boltz-2 on promiscuous-pocket proteins such as PXR and CYP3A4; est. $40-110 on Modal or free on public Explorer partitions). It is **proposed, not run**.

---

## 9. What is prepared for the full post-hoc, and what is not

- **Prepared and re-runnable**: truth-provenance and sha256 records, per-ligand and residue-error tables, F1-F14 failure-mode framework, the postmortem scripts (`scripts/postmortem/`), the atlas scripts (`scripts/atlas/`), and the dashboard generator. When the remaining ground truth is released: drop the new structures in, re-run `pm_core.py`/`pm_board.py`, and the tables regenerate.
- **Not yet done**: the other 10 board compounds; a confirmed portal-scorer reconciliation; DNA/RNA/protein co-folding of CYP3A4 (hypothesis-generating, no ground truth); conformational-ensemble coverage vs observed states; ESM-C embedding noise calibration; Mol-1 87-ligand extension; fine-tune learning curve; antibody/Zika/Sepiq extension of the atlas (only with public or sibling-released outputs).

## 10. Reproducibility and licensing

- All code is open in this repo; no secrets are committed (history was rewritten once after an early credential leak; a validated scanner runs before every push).
- Engines: Boltz-2 (MIT), Protenix, OpenDDE, BioEmu 2 and Mol-1 (code Apache-2.0; **weights licence unstated in the repo**; Amit judged the licence situation acceptable on 2026-11-12, so no further licence chase, but the Mol-1 extension is still not run). AF3 was not used (weights provenance).
- Cheapest way to reproduce the shipped entry: `docs/DROP_DAY_PLAYBOOK.md` (sequence and commands), `docs/RUNBOOK_explorer_boltz.md` (venue), `cypstruct.xengine.select()` (selector).

## 11. Open items

1. Complete the post-hoc when the remaining truth lands (section 9).
2. Boltz binder-design arm (P2) not started; low prior after P1.
3. P450-universe fine-tune (`PREREG_finetune_p450_admission.md`) needs Modal/Explorer budget and an explicit go.
4. Confirm on the portal whether alias `450nm` is counted on the final board.

---

## Glossary (plain English)

| Term | Meaning |
|---|---|
| CYP3A4 | A liver enzyme that processes roughly half of all drugs. The protein we model |
| Heme / iron (Fe) | The iron-containing group at the enzyme's active centre; many drugs bind to the iron |
| Co-folding | AI that predicts protein and drug structure together (Boltz-2, Protenix, ...) |
| Pose | One predicted position and orientation of the drug in the pocket |
| Pool | The set of 20 candidate poses generated per drug |
| Oracle | The best pose in the pool, found by cheating with the answer. It is the ceiling for any picking method |
| Selector / selection | The method that picks one pose from the pool without knowing the answer |
| LDDT-PLI | The score (0 to 1): how well the drug's contacts with the protein match the real structure |
| PoseBusters (PB) | A checklist of basic chemistry sanity checks; failing any gives a score of 0 on the portal |
| Cross-engine consensus | Pick the pose that independent AI programs mostly agree on (our selector) |
| Chamfer distance | A way to measure how closely two sets of atom positions match |
| F/G loop | A flexible stretch of the protein over the pocket; the AI draws it stiff, which blocks the true pose |
| Type I / Type II | Drugs that sit near the iron without binding it (I) or bind to it directly (II) |
| Validation set | 87 drugs with known structures we used to test ideas before the real test |
| Prereg | A written plan committed before running an experiment, so results cannot be cherry-picked |
| Noise floor | The gain a random method gets by luck (~+0.014 to +0.02); gains below it mean nothing |
| BioEmu 2 | An AI that simulates how a protein moves |
| Fine-tuning | Further training an AI on our own small dataset (it made things worse) |
| Cryo-EM vs X-ray | Two ways to determine structures. The truth set is cryo-EM, our reference data is X-ray |
