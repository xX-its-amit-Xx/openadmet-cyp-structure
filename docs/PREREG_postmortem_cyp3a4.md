# PREREG - CYP3A4 structure-track post-mortem and what-to-do-next programme

Written 2026-11-07, committed BEFORE the 20 released structures are downloaded or scored. Origin: the user's request to (1) put our poses, the top entry's and the ground truth side by side, (2) enumerate every way we could have been wrong, (3) turn that into reusable method, open-source tooling and a proposal for the data the field is missing.

## Data inventory (checked 2026-11-07)
- Truth: `structures_unblinded/OCNT-*.pdb`, 20 files, in HF dataset `openadmet/cyp-challenge-train-test` (modified 2026-11-05, Apache-2.0). Blinded ids are mapped to these by `cyp-challenge-TEST-BLINDED_structures.csv`.
- Our entry: `submissions/03_drop_pbfilter.zip` (score 0.4326 +- 0.0488, rank 23/59 at 2026-11-03). Our full pool and selector scores are on disk (Explorer `/scratch` and OneDrive; see `cypstruct.storage`).
- The top entry's poses: NOT assumed available. If the organisers released other teams' poses, use them; otherwise the "top entry" column is replaced by the best-scoring pose in OUR pool and the dashboard says so. No guessing at another team's structure.

## Rules for the whole programme
1. Truth-fit analyses are POST-HOC and labelled so. Anything learned from the 20 truths that would change a future method gets its own pre-registration and is validated on data that did not produce it (the 87 validation ligands, the P450 universe, PXR).
2. Every number is reproducible from a script committed with it; tables are CSV, figures are generated, and structures used in figures are exported as files.
3. Unseen vs seen is stated per ligand (PDB release dates; training cutoffs of engines are noted where unknown).
4. Failed or null results are findings, written up at the same length as successes.
5. No credentials in the repo; only public data and our own outputs are released.

## Part 1 - post-mortem (workstream W1). Failure modes to test, enumerated now
For each of the 20 ligands, compute (a) score of our submitted pose, (b) pool oracle pose and its rank under the selector, (c) score of the truth-closest pose of every engine in the pool, (d) PoseBusters status of every pose, and classify the miss:
- **F1 generation miss:** the whole pool is poor (oracle LDDT-PLI < 0.5): no selector could fix it. Mechanism checks: FINDING 027 admission of the truth ligand in the predicted protein, rotation vs translation error (FINDING 024), which residues exclude it (FINDING 028).
- **F2 selection miss:** a good pose existed (oracle >= 0.6) and the selector ranked it low. Report the oracle pose's rank, the selector score gap, and the Chamfer distance to the reference set.
- **F3 consensus miscalibration:** the reference poses agree with each other and are wrong together (reference-set oracle vs consensus pick); test reference depth and engine mix post hoc.
- **F4 missing scoring factor:** upper-bound analysis, term by term (electrostatics, H-bond, hydrophobic contact, desolvation/water, strain, steric exclusion, iron geometry): does any single term rank the truth pose above the pose we shipped? Leave-one-ligand-out fits are labelled leaky; the question is "which factor was absent", not "build a new scorer".
- **F5 parameter change:** for the terms in F4, how much would the weight have had to change (the user's example: electrostatics) to flip the pick, and does that same change help on the 87 validation ligands and the P450 universe? If not, it is overfitting to 20 and is recorded as such.
- **F6 truth ambiguity:** trimer chains differing, multiple ligand conformations/occupancies, B-factors, how the portal's metric chooses a chain. Which scored loss is irreducible noise in the label.
- **F7 PoseBusters gate:** poses zeroed on the portal, by which check, and whether the same pose passed locally; the gate's effect on the board score.
- **F8 binding mode:** coordinating vs non-coordinating vs peripheral (the test set is 45% non-coordinating); score by class.
- **F9 protein-side error:** backbone and side chain RMSD/LDDT-LP of the predicted protein vs truth per region (F/G loop 205-220, B-C, I-helix, heme pocket residues); a residue-level error map shared across all 20 ligands.
- **F10 ligand input:** charge, tautomer, stereochemistry of our SMILES vs the truth ligand (extension of FINDING 053 from validation to the 20), identity or ambiguity of the modelled ligand.
- **F11 priors we could have used:** for each test ligand, the most similar ligand and the most similar binding site among structures public BEFORE the challenge (CYP3A4 116 entries, wider P450 universe, PDB at the 2026-09-08 announcement), and whether templating a co-folder (AlphaFold/OpenFold-style template input) on that neighbour would have changed the pool. Measured as: does that neighbour's pose, transferred, beat our shipped pose?
- **F12 biological data not used:** literature or records that, in hindsight, pointed to the right site or mode (peripheral/allosteric sites, cooperativity, known substrate regiochemistry, mutagenesis, HDX). Tabulated with citations that were actually found and read.
- **F13 conformational heterogeneity:** is the truth one of several states (cryo-EM maps, alternative conformers), and do ensemble methods (BioEmu 2 equilibrium samples, MD) cover them; this is the "superposition of states" explanation and is only credited if coverage is shown.
- **F14 irreducible remainder:** the part of the error no tested change recovers; characterised by region and by ligand class, and compared with the PXR post-mortem (FINDING 045) to separate protein-specific from general causes.

## Part 2 - deliverables, in this order
1. **Side-by-side dashboard** (static, deployable to the existing Cloudflare site only after review): per ligand, ground truth vs our submitted pose vs the oracle pose (and the top entry's pose if available), aligned in the heme frame, with LDDT-PLI, BiSyRMSD, PB status, failure-mode label, and downloadable structure files (PDB/CIF) for each panel plus before/after images of the regions we miss. Opens at `site/` of the challenge repo only for the pages the user has authorised.
2. **FINDING 056 (post-mortem)** with the F1-F14 table filled in, plus a residue-level error map.
3. **Method corrections** for a next challenge, each as a separate proposal that names the validation set it must pass.
4. **Data-gap and experiment proposal** (workstream W8): what we cannot recover and which experiment would give the missing data; every literature claim carries a verifiable source.

## Further workstreams (each needs its own pre-registration before compute)
- **W2** What makes newer models different beyond training data (Mol-1 report and code, BioEmu 2 architecture): reading and ablation-plan only at first.
- **W3** Fine-tuning study on promiscuous-pocket proteins (PXR and CYP3A4) with BioEmu 2 (MIT) and with Boltz-2: learning-curve design to estimate how much fine-tuning suffices, held-out by ligand cluster and by release date. Compute only on public Explorer partitions; Modal only after budget check and the user's go.
- **W4** DNA/RNA/protein partners docked to CYP3A4 with nucleic-acid-capable co-folders: there is no CYP3A4 nucleic-acid ground truth, so this is hypothesis-generating and labelled that way; plausible-positive controls (known protein-DNA/RNA complexes) are run first to see whether the models can distinguish binders from decoys at all.
- **W5** Conformational ensembles (BioEmu 2 equilibrium mode, MD) scored for coverage of every observed CYP3A4 state, including the new cryo-EM states.
- **W6** ESM-C embeddings of the target and target-complex, feature attribution, and noise-injection calibration; the pass condition is a gain on held-out ligands, not on the 20.
- **W7** The irreducibility map (what stays unrecoverable) feeds W8.

## Expectation stated in advance
Most of the loss will be F1 (generation) and F8/F9 (non-coordinating ligands and the F/G loop), per FINDINGS 024-028 and 033; F2 (selection) is expected to be a smaller share because the validation oracle-to-selected gap was 0.08. The 20-ligand sample cannot support fine-grained weight changes (SE ~0.045), so F4/F5 will mostly produce hypotheses. If F6 (label ambiguity) turns out large, part of the board gap is not recoverable by any method.

---
## Amendment 1 (2026-11-07, same day, still before any truth is scored): cross-challenge atlas and an elimination filter (workstream W9)
Origin: the user pointed out that we hold adjacent data from analogous challenges - this CYP3A4 track, the PXR structure track (184 released crystals, FINDING 045), the Zika challenge (running in a sibling session), a "Sepic" challenge (name not yet identified; to be confirmed with the user, not guessed) and antibody-antigen data - and that where we fail may repeat across them. Even without being able to predict a region, a better statistical picture of what it does NOT look like lets us reject nonsensical contenders (small molecules or antibodies) early.
**W9 design (frozen now):**
1. *Failure atlas.* For every challenge with released truth (CYP3A4 20, PXR 184 now; Zika and others only when their truth exists and the owning session agrees to share outputs), tabulate per-residue and per-ligand error classes with the same F1-F14 labels where they apply. Question: do the hard regions share a descriptor (loop with no template, high B-factor in X-ray analogues, flexible gating loop adjacent to the pocket, ligand class, pocket-opening state)? Test with a pre-stated descriptor list and leave-one-challenge-out prediction of "hard", pass = AUC >= 0.65 on a challenge held out entirely (otherwise the claim is not made).
2. *Elimination filter, not ranker.* Build a conservative "impossible" classifier from observed failures: poses or complexes that violate constraints that every released truth satisfies (e.g. truth ligand never clashes below 2.2 A in its own protein, 0 of 87 and the PXR set; iron geometry; PoseBusters checks; contact-count and burial ranges). Metric: false-reject rate on truth structures (must be <= 1%) and fraction of wrong predicted poses rejected (the catastrophe-detector framing of FINDING 012). A filter that is safe and rejects a meaningful share of wrong poses is useful even where ranking fails.
3. *Antibody-antigen and Zika data:* used only through the sibling sessions' own released outputs; I do not touch their jobs, files or credentials. Their data's role is the same: which interface or loop classes are repeatedly mispredicted, and which constraints are never violated by true structures.
4. Nothing from the 20 test truths is used to tune the filter without a held-out check on PXR (and the reverse), because 20 ligands cannot validate a rule.

---
## Amendment 2 (2026-11-07, after the validity check, before any further scoring): the board score was NOT reproduced
- Truth files fetched (HF dataset revision 5ab9dd9d, sha256 in `data/processed/postmortem/truth_sha256.txt`). Frame validated: truth numbering is native and equals our model numbering residue-for-residue (20/20 files, 100% name agreement); chains A/B/C and every (chain, LIG residue) copy are enumerated per ligand.
- The Space's per-compound plot shows the live board covers only **10 of the 20 ligands** (OCNT-2312554, 2313038, 2313300, 2313397, 2313429, 2395328, 2395415, 2395457, 2395503, 2395712). Our board 0.4326 +- 0.0488 is therefore a 10-ligand figure.
- On those 10 ligands the repo scorer (the one that matched PXR to 0.001) gives **0.4954** (SE 0.051) against the board's 0.4326: it overshoots by 0.063. A reading that also counts model-only contacts (my interpretation of OpenStructure `lddt_pli_add_mdl_contacts`) gives **0.4191-0.4405** (SE 0.048), bracketing the board with matching SE. It is an UNCONFIRMED candidate; no choice of environment radius hit 0.4326 exactly.
- Rejected explanations: zeroed poses (no subset reproduces mean and SE), heme atoms in the environment, truth hydrogens in the environment, other-trimer-chain neighbours, copy-choice conventions.
- **Reporting rule from here:** every table and verdict reports BOTH readings. Repo scorer = primary (continuity with FINDING 045); add-model-contacts = portal-replica candidate, labelled unconfirmed. Any conclusion that differs between them is flagged. F1-F14 are run on all 20 ligands and separately on the 10 live ligands. Multi-copy / uneven-trimer truths are handled explicitly per ligand. The three post-submission SMILES stereo changes (OCNT-2395415, 2312554, 2312966; HF commit d7eb3c97, 2026-10-24) are reported under F10.
- Our alias 450nm is not among the 38 final-board entrants; nothing is concluded about our board status beyond what the files show.
