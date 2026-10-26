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
