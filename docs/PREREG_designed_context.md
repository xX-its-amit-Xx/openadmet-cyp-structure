# PREREG - designed and natural protein partners as pocket-state probes for CYP3A4 (the "drastic" programme, staged and gated)

Written 2026-10-25, committed before any design or partner co-fold is run. Origin: the user's request in chat to try something drastic in the spirit of de novo binder design: (a) design proteins that bind CYP3A4, then infer secondary bindings to those proteins or pockets; (b) design synthetic CYP-like proteins with cryptic pockets exposed.

## What the record already says (so this is not re-run blindly)
- The co-folded CYP3A4 pocket excludes the crystal ligand 71% of the time while the crystal's own protein admits 100% (FINDING 027). The blockage is CB/backbone inside the F/G loop (Phe215, Arg212, Phe304), not rotamers.
- Crystal-derived holo and apo templates over residues 210-216 do not fix it (FINDING 028 Addenda 1-2, 029). An apo MD ensemble admits only 33% of crystal ligands against a 60% pass line (FINDING 046).
- So any designed context is only worth building if it creates pocket states the PDB and MD do not already span. A design that merely reproduces an open crystal state is redundant by FINDING 028.

## Data census done first (2026-10-25, `data/processed/cyp3a4_site_census.csv`)
Across the 116 CYP3A4 PDB entries, ligand centroids by distance to the iron: 104 observations within 10 A (active site), 27 between 10 and 14 A, and only 10 observations beyond 14 A (7 entries; 2V0M, 8DYC, 8SO1/8SO2 caffeine, 5A1P/5A1R/1W0F progesterone). The 87 validation ligands contain NO peripheral ligand (72 iron-coordinating, 15 Type I active-site). So the secondary-binding half of the idea has about 5 distinct ligands of evidence and no validation labels; it can be described, not tested, and it cannot be allowed to decide anything. Lack of data here is information: peripheral-site claims are unfalsifiable on this record.

## Stages and gates (each gate must pass before the next is built; frozen now)
**P1 - natural partners and the real construct (free-to-cheap, uses existing engines).** The blind structures are a symmetric CYP3A4 TRIMER solved by cryo-EM, whereas every pool so far was a monomer. Co-fold, on the 28 pilot ligands with the same Boltz-style recipe and scorer: (i) CYP3A4 homotrimer with heme x3 and the ligand in all three copies; (ii) CYP3A4 + cytochrome b5; (iii) CYP3A4 + the POR FMN domain. Honest limit: the crystals used as truth are monomers or crystal-packed oligomers, so a trimer gain on validation cannot be fully checked, and a null or loss does not prove the trimer is harmless for the cryo-EM truth.
- Metric: the frozen bake-off metrics (M1, M2, M3) against the existing monomer pool at matched sample count, plus the F/G-loop admission test of the crystal ligand in the predicted protein (FINDING 027 definition, cutoff 2.2 A).
- PASS: admission of the crystal ligand improves by >= 15 points over the monomer baseline (28.8%) AND M1 is not worse than the monomer by more than 0.02 AND PoseBusters pass rate is not worse by more than 10 points.
- FAIL otherwise; P2 and P3 are then not built.

**P2 - designed CYP3A4 binders as conformational selectors (only after P1 passes, or if P1 is judged inconclusive and the user asks).** Design binders against the open F/G-loop face and the proximal face (BindCraft or RFdiffusion-class tools, hosted via Modal or Boltz design credits), co-fold CYP3A4 + binder + ligand. Gate (hand the answer first): in the binder-bound predicted protein, the crystal ligand must be admitted for at least 60% of validation ligands (baseline 28.8%), and the median per-ligand enrichment against rotated decoys must be >= 3. Fail = the programme stops.

**P3 - synthetic CYP-like scaffolds with exposed cryptic pockets (only after P2).** Redesign F/G and B/C-loop sequences (ProteinMPNN or equivalent) to hold the open state, then use as templates. Same admission gate as P2, and the state must lie outside the span of the 116 crystal conformations (RMSD over residues 210-216 greater than 2 A from every crystal) or it is redundant by FINDING 028.

## Secondary binding inference
Descriptive only: after any stage that passes, report where the designed protein or the partner shifts predicted sub-pockets, compared with the 10 peripheral observations in the census. No score or claim about peripheral ligands is allowed from this programme, because there are no labels to test it.

## Rules carried over
No work on the 20 test ligands until a stage earns it on the 87; fair use on Explorer (public partitions, <= 1-2 GPUs); Modal and Boltz credits are used only for the stage whose gate is open; failures are logged as findings.

## Expectation stated in advance
Prior for P1 is modest (the trimer is the only context that matches the real construct); for P2 and P3 it is low, because the F/G-loop result and the MD-admission failure say the PDB's conformations are not the limiting factor. They are listed because the user asked for the boldest route, and the gates exist so that the boldest route is paid for only if the cheap test says it can work.

---
## Amendment P2-early - 2026-10-27, written before any design is submitted. Origin: the user asked in chat to design binders to CYP3A4 now ("it's all about inductive bias"), in parallel with P1.
**What changes:** the design step (generation and ranking of binders) starts before P1 reports. **What does not change:** every downstream use stays gated. A designed binder is used for nothing until the co-fold admission gate below passes, and nothing touches the 20 test ligands.
**Targets (frozen now, files committed):** CYP3A4 chain A of 1TQN, protein only (`data/processed/designed_context/cyp3a4_1TQN_chainA.cif`, 468 residues, numbering 28-499). Two epitopes computed from geometry (low-neighbour-count surface residues, `data/processed/designed_context/epitopes_1TQN.json`): (E1) the F/G-loop face, 36 residues around residues 210-216; (E2) the proximal / redox-partner face on the Cys442 side, 52 residues. The heme is not part of the design target, a stated limitation.
**Tool:** Boltz protein design (`boltz-api protein:design`), `custom_protein` miniprotein binders, ranked by `binding_confidence`, ties by `iptm` then `min_interaction_pae` (the tool's own recommended ranking). Credits are spent only after `estimate-cost` is shown and the user says go; a small test run first.
**Downstream gate (pre-registered in P2 above, unchanged):** take the top 5 binders per epitope; co-fold CYP3A4 + binder + heme + ligand for the 28 pilot ligands; measure FINDING 027 admission of the crystal ligand in the CYP3A4 chain against the same-engine monomer pool. PASS: admission >= 60% of pilot ligands AND median enrichment >= 3, AND the F/G region (210-216) of the predicted state lies > 2 A from the 116 crystal conformations for at least some samples (otherwise the state is redundant by FINDING 028). FAIL stops P2 and P3.
**Secondary-binding inference** remains descriptive only (5 distinct peripheral ligands of evidence).
**Expectation:** low prior, for the reasons already stated; one more reason is that the binder can only change CYP3A4's predicted conformation if the co-folder lets partner chains move the F/G loop, which P1 is testing with natural partners first.

---
## P1 RESULT - 2026-10-26 (Protenix-v2 on OpenProtein, 28 pilot ligands x 10 replicates x 3 contexts = 840 samples; script `scripts/partners/p1_analyze.py`, tables `data/processed/engines/p1_*`)
**Validity:** Fe-SG < 3 A in 100% of all 840 samples; the chain-A extraction (heme bound to Cys442, ligand copy nearest that heme) worked for every sample. Dimer: 1 of 280 jobs failed server-side and was retried in place; partners b5 and POR-FMN complete.
**Results (chain A, vs the same-engine Protenix monomer pool = the A2b samples; admission = FINDING 027 definition, cutoff 2.2 A; ligand-bootstrap 95% CIs):**
| context | admission | M1 mean LDDT-PLI | oracle | PB pass |
|---|---|---|---|---|
| monomer (A2b) | 0.471 | 0.5639 | 0.6323 | 0.514 |
| + cytochrome b5 | 0.468 (-0.004, CI [-0.061, +0.057]) | 0.5557 (-0.008, CI [-0.037, +0.013]) | 0.5821 (-0.050, CI [-0.079, -0.029]) | 0.550 (+0.036) |
| + POR FMN domain | 0.468 (-0.004, CI [-0.079, +0.057]) | 0.5725 (+0.009, CI [-0.009, +0.027]) | 0.6137 (-0.019, CI [-0.043, +0.011]) | 0.568 (+0.054) |
| dimer (2 x CYP3A4) | 0.400 (-0.071, CI [-0.125, -0.025]) | 0.5360 (-0.028, CI [-0.067, +0.004]) | 0.5826 (-0.050, CI [-0.094, -0.007]) | 0.500 (-0.014) |
**Frozen P1 gate (admission +15 points AND M1 not worse by > 0.02 AND PB not worse by > 10 points):**
- Against the SAME-ENGINE monomer (the fair baseline): **FAIL for all three contexts.** Admission moves by -0.4, -0.4 and -7.1 points against the +15 required; the dimer also loses 0.028 on M1 (> 0.02).
- Against the prereg's literal 28.8% figure (that is the BOLTZ monomer): admission of b5 and POR-FMN is +18.0 points and would clear +15, but that gap is the engine difference, not the partner: the Protenix monomer already admits 47.1%. They still **FAIL** the PoseBusters condition against Boltz (55.0% and 56.8% against 81-86%, about 25-30 points worse). The dimer fails admission (+11.2) and M1.
**Verdict: P1 FAILS. Partner proteins and an oligomer do not open the CYP3A4 pocket in this engine.** The pocket is nearly identical across the monomer, b5 and POR-FMN contexts (admission differs by under 1 point), consistent with the rigidity in FINDING 028; the dimer is worse, not better. P2 and P3 do not become more likely: a designed binder is another partner chain, and three partner contexts moved the pocket by under one point.
**Limits:** pilot of 28 ligands (6 unseen); one engine; chain-A extraction assumes the ligand copy nearest the heme is the pocket ligand; the trimer (the real construct) is not tested because the hosted engine caps total protein length at 1400 residues. A null here does not prove the trimer is harmless for the cryo-EM truth.
**Post-hoc observation (not part of the gate):** same-engine admission is 47.1% for Protenix against 28.8% for Boltz, i.e. Protenix builds a more open pocket. That fits its higher raw LDDT-PLI and its poor PoseBusters pass rate (A2c): it places ligands where Boltz's pocket would exclude them, but those poses clash. This is a possible explanation of the raw edge, not tested.
**Status:** P2 (designed binders) stays gated; the early-start design run was only authorised pending the Boltz login and cost estimate, and P1 lowers its prior further. Nothing touches the test ligands.
