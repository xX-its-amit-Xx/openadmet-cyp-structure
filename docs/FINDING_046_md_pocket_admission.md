# FINDING 046 - an apo MD pocket ensemble does not admit the crystal ligands: the MD loop-ensemble route is closed at this sampling

**Date:** 2026-10-11. **Pre-registered:** `docs/PREREG_md_pocket_admission.md` (committed 2191be1 before any frame was scored). **Verdict by the frozen rule: FAIL** (A_MD < 0.40). Code: `scripts/md_admission/`; data: `data/processed/md_admission/`.

## Result
3 x 100 ns apo MD from 1TQN, 588 frames (every 500 ps after 2 ns), 87 validation crystal ligands, admit = closest ligand-protein-heavy-atom contact >= 2.2 A after core-CA superposition onto each ligand's crystal.

| quantity | value |
|---|---|
| **method control:** crystal ligand in its OWN crystal protein | **100% admitted**, min 2.22 A (reproduces FINDING 027) |
| static apo (1TQN start structure) | 6.9% of ligands admitted (median closest contact 0.74 A) |
| co-folded pocket (FINDING 027, not recomputed) | 28.8% |
| **A_MD** (ligands admitted by >= 1% of frames), pooled | **0.333** (rep1 0.345, rep2 0.299, rep3 0.310) |
| ligands admitted by >= 10% / >= 50% of frames | 24.1% / 5.7% |
| P(admit given crystal pose) vs P(admit given random rotation), mean | 0.085 vs 0.044 |
| median per-ligand enrichment over random rotations | 0.0 (most ligands have P = 0) |

Frozen rule: PASS needs A_MD >= 0.60, A_MD - A_apo >= 0.20 and median E >= 3 in at least 2 of 3 replicas; FAIL is A_MD < 0.40 or A_MD - A_apo < 0.10. A_MD = 0.333 -> **FAIL**. A_MD - A_apo = +0.26 and A_MD is on par with the co-fold figure (28.8%), so MD adds roughly what the co-folder already had, not the missing 70%.

## What it says
- MD opens the pocket relative to the apo start (6.9% -> 33%) but not to the crystals' own geometry, and the opening is **not specific**: a random rotation of the ligand is admitted about half as often as the true pose, so even where frames admit the truth they admit many wrong poses.
- By class: Type I (n=15) A_MD 0.73 (apo 0.33); Type II coordinated (n=72) A_MD **0.25** (apo 0.01). The coordinated ligands that make up the validation set and 55% of the blind set are exactly the ones the apo ensemble does not open for. This agrees with the FINDING 028 localisation (CB/backbone inside the F/G loop and Phe215/Arg212/Phe304 not reached in 100 ns).
- This closes the last untested corner of the pocket route on CYP3A4 (028 Addenda 1-2 closed crystal holo and apo templates; 029 closed induced-fit demand; this closes unbiased MD). No ensemble-redocking follow-up is licensed.

## Caveats (stated in the pre-registration, unchanged)
Short sampling: a FAIL means 'not within 3 x 100 ns of unbiased MD from an apo start', not that enhanced sampling or a ligand-bound start could not do it. The Giammona/Case/Bayly heme has no validated Fe-S term (Fe-SG 2.44 A in MD). Admission is a necessary condition only; it was never a ranking test.
