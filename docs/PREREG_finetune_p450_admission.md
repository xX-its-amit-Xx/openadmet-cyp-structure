# PREREG - can any fine-tune reopen the CYP3A4 pocket? (P450-universe fine-tune, CYP3A4 held out)

Written 2026-10-29, committed before any training. Origin: user asked whether OpenFold / ESMFold fine-tuning had been tried. Record: Boltz-2 fine-tune on 302 novelty-matched pairs was negative and monotonic in dose (FINDING 018, -0.03 vs base 0.811); OpenFold/ESMFold never fine-tuned; ESMFold2 is a hosted engine and cannot be fine-tuned from here.

## Question
FINDING 027/028: the co-folded pocket admits the crystal ligand 28.8% (Boltz) of the time; the rigid F/G-loop (Phe215, Arg212, Phe304) is the cause. Prior fine-tune was judged on LDDT-PLI against a strong baseline on P450 targets where the baseline was already good. This test asks the narrower question: does fine-tuning on OTHER P450 holo structures change CYP3A4 pocket admission at all.

## Design (frozen now)
- Data: P450 universe (PF00067; 493 foldable pairs, 185 targets). EXCLUDE every CYP3A4 entry (all 116) and anything >=90% sequence identity to CYP3A4 (CYP3A5/3A7/3A43 and orthologues). No validation or test ligand enters training.
- Model: Boltz-2 (the engine we can run and already have a fine-tune harness for); OpenFold3 only if a runnable checkpoint and training recipe are confirmed first (state the check in the RESULT, do not assume).
- Doses: 87, 174 steps as before, plus one low-LR arm; same evaluation harness.
- Evaluation on the 87 validation ligands, same samples/ MSA / heme bond as the baseline pool: (a) FINDING 027 admission of the crystal ligand, (b) M1/oracle LDDT-PLI, (c) PB pass rate.
- PASS: admission >= +15 points over the base Boltz pool (28.8%) with ligand-bootstrap CI excluding 0 AND M1 not worse than base by more than 0.02 AND PB pass not worse by more than 10 points. FAIL otherwise; failure closes the fine-tuning family for CYP3A4 and is logged as a FINDING.
- Spend: only after `budget.modal_actual_spend()` is read and the projected dollars are shown to the user; explicit user go before launch. Nothing near the 20 test ligands.

## Expectation stated in advance
Low prior: FINDING 018 plus the rigid-pocket result say a fine-tune on other P450s mostly teaches the family, which is already solved. Listed because the user asked.
