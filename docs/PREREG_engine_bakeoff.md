# PREREG — do AlphaFold3, OpenBind-0 (OpenFold3 architecture) or OpenDDE beat or complement what we already run?

**Registered:** 2026-10-08, before any new-engine prediction exists. Candidates named by the user: AlphaFold3 (weights from Kaggle), OpenBind-0 / "OB0"
(OpenFold3 v0.5.0 weights; interpreted from "Open-Bind-R0", unconfirmed), OpenDDE (Apache-2.0 preview, July 2026). Protenix-v2 and the OpenProtein-hosted engines are ALREADY in our pools.

## Prior evidence, stated so it cannot be forgotten
On the live structure leaderboard the Boltz-2 baseline scores 0.395, Protenix 0.400 and the vanilla OpenFold3 baseline 0.279; the top entries are 0.42-0.465 with a per-entry SE of about 0.049.
Nothing public shows any of the three candidates beating Boltz-2 on CYP3A4. FINDING 009/011: a second architecture did not decorrelate errors (rho +0.45 to +0.47, hard ligands are hard for everyone).

## Fixed inputs (same for every engine)
CYP3A4 sequence = `data/external/cyp_sequences.fasta` (the Boltz pool's construct); the staged 6,979-sequence MSA (precomputed, supplied to each engine in its own format; no engine may search databases);
heme as CCD `HEM` with the explicit Cys442 SG to Fe bond; ligand from the validation SMILES; **10 samples per ligand per engine** (engine-native seeds x diffusion samples, recorded).
**Pilot = 28 validation ligands** in `data/processed/engine_bakeoff_pilot_set.json`: the 13 Type I ligands that are drug-like (PG0 and PG4, PEG crystallisation additives, were excluded a priori) plus 15 Type II chosen 5 per
heavy-atom tercile (seed 20261008). One out-of-pilot ligand (G0J) is the SMOKE-TEST ligand for installation checks; nothing may be tuned on pilot ligands.
**Comparator:** the existing Boltz-2 pool `val87b_unsteered` (20 samples/ligand), analysed both with all 20 and with a fixed random 10 (seed 7) to match depth. Truth, LDDT-PLI and PoseBusters via the repo scorer (`cypstruct.pose`, `scripts/submit/submission_audit.py` PB logic).

## Metrics (per engine, pilot ligands)
M1 mean LDDT-PLI over samples, then over ligands. M2 oracle (best of 10), mean over ligands. M3 PoseBusters pass rate (22 checks). M4 fraction of ligands with >= 1 sample LDDT-PLI >= 0.7.
M5 per-ligand correlation of the engine's mean LDDT with Boltz's (Spearman). M6 UNION oracle (Boltz 10 + engine 10) minus Boltz-only oracle. M7 selector value: the shipped cross-engine selector with the engine's poses ADDED to the reference set versus without,
paired by ligand. Ties/null: >= 200,000 random-selection draws on the pilot population; CIs by ligand bootstrap (20,000 draws), series-clustered (Butina 0.6 distance).

## Decision rules (frozen)
- **BETTER:** M1 higher than Boltz by >= +0.03, paired CI excluding 0, AND M3 not worse by more than 10 points.
- **USEFUL COMPLEMENT:** M6 >= +0.03, OR M7 >= +0.01 above the noise floor, with paired CI excluding 0.
- **Power statement:** ligand-level SD is about 0.2, so n=28 detects a paired difference of roughly 0.08 only. A pilot that is neither BETTER nor COMPLEMENT is called INCONCLUSIVE, not negative.
- **Expansion:** an engine proceeds from the 28-ligand pilot to all 87 validation ligands only if M1 >= Boltz - 0.02 or M6 >= +0.03; otherwise it stops there.
- **Test-set use:** an engine produces predictions for the 20 test ligands only after BETTER or COMPLEMENT on the 87, and joins as a tail rescuer, not a pool member, by default (PXR lesson 3).

## Licences and hygiene
AF3 weights are used under their non-commercial terms via the user's Kaggle account; AF3 outputs may not be used to train other models (we do not). No credentials printed. All caches, environments and weights live under `/scratch/shenoy.am/engines/`; HOME on Explorer is over quota (FINDING-adjacent note, memory `explorer-home-quota-full`).

---
## AMENDMENT A1 — 2026-10-08, written after the OpenBind-0 and OpenDDE bring-up reports and BEFORE any pilot prediction exists (the pilot job is still queued)
**Problem found:** the validation ligands are PDB crystal complexes (released 2004 to 2025-12), and the candidate engines were trained on the PDB with different cutoffs:
OpenDDE 2021-09-30, Boltz-2 about 2023-06-01, OpenBind-0 2025-06-30. Counts of validation structures released AFTER each cutoff (file `data/processed/validation_release_dates.csv`):
OpenDDE 31 of 87 (9 of the 28 pilot), Boltz-2 24 of 87 (6 of 28), OpenBind-0 3 of 87 (2 of 28). A comparison on all ligands would favour later-cutoff engines if memorisation matters.
**Measured memorisation check on Boltz-2 itself** (existing pool, no new engine): ligands released before its cutoff score 0.562, after 0.572 (n=63 vs 24, Mann-Whitney p=0.97; within Type II 0.578 vs 0.612, within Type I 0.478 vs 0.421, n=5 unseen).
So there is no detectable memorisation effect for Boltz-2 on this set, which weakens the worry but does not remove it for other engines.
**Amendment (applies to every decision rule above):**
1. Every metric is reported on ALL pilot ligands and, separately, on ligands UNSEEN by both the engine and Boltz-2 (release date after max(engine cutoff, 2023-06-01)).
2. The BETTER and COMPLEMENT rules are decided on the UNSEEN subset. For OpenDDE that is 24 of 87 (6 of the 28 in the pilot); the pilot is therefore descriptive for OpenDDE, and the decision needs the full 87.
3. **OpenBind-0 cannot be judged on validation at all** (3 of 87 unseen). Its results are reported descriptively and it is not ranked against Boltz-2 on validation. It could only be judged on the blind test set or on a post-2025-06-30 holdout, neither of which exists yet.
4. The AlphaFold3 cutoff (September 2021 for the public weights) would put it with OpenDDE; if it runs it gets the same treatment.
5. Absolute validation scores do not transfer to the blind test: Boltz-2 scores 0.565 on validation, 0.527 after re-weighting to the test set's size and class mix, and 0.395 as the leaderboard baseline (a plain run without our heme bond or staged alignment). About 0.13 stays unexplained, plausibly a crystal-to-cryoEM shift. Read validation results as relative, never as predicted leaderboard scores.
**Engine capability notes that change comparability (not a rule change):** OpenBind-0 cannot express the Cys442-Fe bond (OpenFold3 v0.5.0 has no covalent-bond field), so it runs with an unbonded heme; its chemical steering is an unreleased pull request (PR 395) and was run from a pinned commit; OpenDDE supports the bond.

## Results log (appended after the fact; the rules above are unchanged)
**OpenDDE, full 28-ligand pilot (scored 2026-10-10, `scripts/engines/pilot_metrics.py`):** M1 0.5074 vs Boltz(10) 0.5415 (diff -0.034, CI [-0.080, +0.004]); M2 oracle 0.5804 vs 0.6372; M3 PoseBusters pass 19.3%; M4 28.6% vs 57.1%; M5 rho 0.82; M6 union-oracle gain +0.0262 (CI [+0.008, +0.048]).
Not BETTER. Not COMPLEMENT on M6 (+0.026 < +0.03; M7 not run). Expansion rule (M1 >= Boltz-0.02 or M6 >= +0.03) is NOT met -> **OpenDDE stops at the pilot.** Its M6 is borderline, so it is recorded, not discarded.
**AlphaFold3 half A (14 ligands, interim, descriptive only):** M1 0.5047 vs 0.5559 (-0.051), M2 0.6002 vs 0.6419, PB pass 55%, M6 +0.0241. Decision waits for half B (job 10962822).
Caveat: engine M3 is reported; Boltz M3 on the same 10 samples is not yet computed (the gate is judged on engine-vs-Boltz, so it must be before any BETTER call).
**AlphaFold3, full 28-ligand pilot (scored 2026-10-11, 10 seeds x 1 sample):** M1 0.5036 vs Boltz(10) 0.5415 (diff -0.038, CI [-0.085, +0.007]); M2 oracle 0.5513 vs 0.6372; M3 PoseBusters pass 54.5%; M4 32.1% vs 57.1%; M5 rho 0.71; M6 +0.0133 (CI [+0.003, +0.031]).
Not BETTER; not COMPLEMENT on M6 (+0.013 < +0.03; M7 not run). Expansion rule NOT met -> **AF3 stops at the pilot under the frozen rule.** The half-A interim (M2 0.600, M6 +0.024) did not hold up in half B: interim numbers on 14 ligands were optimistic.
**Unseen subset (release after 2023-06-01; n=6 for both engines, DESCRIPTIVE ONLY per Amendment A1 item 2):** OpenDDE M1 0.528 vs Boltz 0.523, oracle 0.637 vs 0.600, M6 +0.077. AF3 M1 0.473 vs 0.536, oracle 0.476 vs 0.673, M6 +0.004.
Note on an ambiguity I am not resolving silently: A1 says decisions are made on the unseen subset and need the full 87, while the expansion rule is written on all pilot ligands. Applied as frozen (all pilot ligands) both engines stop. OpenDDE's n=6 unseen M6 of +0.077 is the only positive signal in the bake-off; extending OpenDDE to the 59 remaining validation ligands (~8 GPU-hours) would need an explicit amendment by the user, not a post-hoc reading of the rule.

---
## AMENDMENT A2 and A3 — 2026-10-11, written BEFORE either run exists. Both authorised by the user in chat on 2026-10-11 (OpenDDE extension: "8 GPU hours is okay"; Protenix: "run it on Open Protein just to see what we get").
**A3 — OpenDDE extended to the other 59 validation ligands** (same 10 seeds x 1 sample, same inputs as the pilot; the pilot's 28 are reused, giving all 87). Reason: the only positive signal in the bake-off (unseen n=6, M6 +0.077) was underpowered. Decision is made ONLY on the UNSEEN subset (release after 2023-06-01; expected 24 of 87) per A1:
- BETTER: M1 higher than Boltz(10, seed 7) by >= +0.03, paired CI excluding 0, AND M3 not worse by > 10 points (Boltz M3 computed on the same 10 samples, which was an open item).
- COMPLEMENT: M6 >= +0.03 with ligand-bootstrap CI excluding 0 (M7 selector value additionally reported; M7 >= +0.01 above the noise floor also counts).
- Everything on all 87 is reported as descriptive, plus the seen-vs-unseen difference as a memorisation check. A good seen-only result is NOT a pass.
- If COMPLEMENT/BETTER: it still only enters the test set as a tail rescuer (unchanged rule), and only after the user is told.
**A2 — Protenix-v2 (OpenProtein-hosted) as a bake-off arm on the same 28 pilot ligands**, same scorer, same metrics, same rules. Deviations stated now: (i) single-sequence mode, because an uploaded MSA fails server-side on this engine (memory: openprotein-engine-facts), so it does NOT get the staged 6,979-sequence MSA; (ii) ligand diversity needs separate replicate jobs (FINDING 009), 10 replicates x 1 sample; (iii) the Protenix-v2 training cutoff is not documented to us, so the unseen subset is defined conservatively as release after 2023-06-01 and may overstate unseen; (iv) the older stored Protenix-v2 val87 scores (mean 0.19) predate the numbering fix and are NOT used. Expansion/BETTER/COMPLEMENT rules as written above (decided on all 28 for the expansion test, unseen subset descriptive at n=6).

---
## A2 result and AMENDMENT A2b - 2026-10-13, written BEFORE the A2b run is submitted
**A2 (Protenix-v2, single-sequence, 10 replicates, 28 pilot ligands) is an INVALID RUN, not a negative engine result.** Manipulation check: the heme is bonded to Cys442 (Fe-SG < 3 A) in only 3.6% of 280 samples (median Fe-SG 17.7 A), so the heme floats away from the protein and every pose is scored in a wrong pocket. Scores: M1 0.037 vs Boltz 0.542, M2 0.107, M5 -0.05, M6 0.000. The deviation (i) in A2 ("an uploaded MSA fails server-side") was my assumption carried from engines that do fail; protenix-v2 is the engine on which our earlier OpenProtein pools used the uploaded MSA successfully, and I did not verify the single-sequence configuration with a smoke ligand first. That omission is mine.
**A2b:** identical to A2 (same 28 ligands, 10 replicates x 1 sample, same scorer and rules) except the staged 6,979-sequence MSA is uploaded exactly as in the earlier protenix_v2 pools (default, no --single-sequence). A manipulation check is added and pre-committed: if Fe-SG < 3 A in fewer than 50% of samples, A2b is also declared invalid and Protenix is dropped from the bake-off without a performance claim. A2's scores are not used for anything.

## A3 RESULT - OpenDDE on all 87 validation ligands (scored 2026-10-15, `scripts/engines/a3_metrics.py`; Boltz(10) re-drawn with seed 7 by sample id over all 87, so pilot-ligand draws differ slightly from the earlier pilot table)
| subset | n | M1 engine / Boltz (diff, CI) | M2 oracle | M3 PoseBusters pass engine / Boltz | M6 union-oracle gain (CI) |
|---|---|---|---|---|---|
| UNSEEN (decisive, A1) | 24 | 0.5927 / 0.5720 (+0.0207, [-0.022, +0.065]) | 0.679 / 0.682 | 21.7% / 91.3% | **+0.0575 [+0.028, +0.090]** |
| SEEN | 63 | 0.5587 / 0.5765 (-0.0178, [-0.047, +0.009]) | 0.621 / 0.662 | 15.2% / 84.3% | +0.0307 [+0.016, +0.049] |
| ALL | 87 | 0.5681 / 0.5752 (-0.0072) | 0.637 / 0.668 | 17.0% / 86.2% | +0.0381 [+0.024, +0.054] |
**Frozen rule, applied literally on UNSEEN:** not BETTER (M1 +0.021 < +0.03, CI includes 0; M3 worse by 70 points). **COMPLEMENT on M6 is met** (M6 +0.0575 >= +0.03, CI excludes 0). M7 not run.
**Controls added after the fact (stated as such; they do not change the rule's letter):** (1) a union with 10 EXTRA Boltz samples instead of OpenDDE's 10 gains +0.0085 on UNSEEN and +0.0246 on ALL, so part of M6 is simply more samples; OpenDDE beats that control by +0.037 [+0.007, +0.071] on UNSEEN raw but by only +0.008 [-0.011, +0.027] on ALL. (2) Restricted to PoseBusters-passing poses (the portal zeroes any failing pose), OpenDDE's union gain is +0.0125 vs +0.0126 for extra Boltz on UNSEEN (difference -0.0001, CI [-0.024, +0.021]) and is WORSE than extra Boltz on ALL (-0.018, CI [-0.034, -0.005]); only 41 of 87 ligands (14 of 24 unseen) have even one PB-passing OpenDDE pose.
**Verdict:** formally a COMPLEMENT on the raw union oracle; not a usable one. Under the leaderboard's PB gate the added value is indistinguishable from drawing more Boltz samples. OpenDDE is NOT added to the test-set pipeline, and the pre-registered M7 is not pursued. If the PB failures are a systematic, fixable artefact of OpenDDE's output (e.g. ligand geometry/bond-order export) a PB-repair step plus rescoring would be a new, separately pre-registered question.

---
## A2b RESULT - 2026-10-17 (Protenix-v2, OpenProtein, uploaded 6,979-sequence MSA, 28 pilot ligands, 276 of 280 samples)
**Deviation disclosed:** one batch (rep 0 of MWV, PK9, MWY, 8AW) never returned (status check hit an authentication error, so it may be a client fault, not a running job). Those four ligands are scored on 9 samples; all others on 10. Not re-run before scoring.
**Manipulation check (pre-committed): PASSED.** Fe-SG < 3 A in 276 of 276 samples (median 2.31 A), so the heme is bound and A2b is valid, unlike A2.
**Frozen pilot metrics (`pilot_metrics.py`):** M1 0.5632 vs Boltz(10) 0.5415 (diff +0.0217, CI [-0.022, +0.068]); M2 oracle 0.6323 vs 0.6372; M3 PoseBusters pass 51.4% vs Boltz about 86%; M4 57.1% vs 57.1%; M5 rho 0.67; M6 +0.0375 (CI [+0.012, +0.075]).
Not BETTER (M1 below +0.03, CI includes 0, and M3 is about 35 points worse). COMPLEMENT on raw M6 (>= +0.03, CI excludes 0). Expansion rule met (M1 >= Boltz - 0.02) -> **Protenix is eligible for the 87-ligand extension.**
Cross-check with the A3 Boltz draw (seed 7, a3_metrics.py): ALL M6 +0.0283 (CI [+0.012, +0.048]) i.e. just under the +0.03 line; unseen n=6 M6 +0.019 (descriptive). The M6 verdict is therefore sensitive to which 10 Boltz samples are drawn; recorded, not resolved.
**Expectation, stated before the extension:** OpenDDE showed the same pattern (raw COMPLEMENT, no value after the PoseBusters gate against extra Boltz samples), and Protenix has a 51% PB pass rate. The extension, if run, is judged by the A3 rules (unseen subset, plus the PB-gated and extra-Boltz controls decided in advance this time).
**Status:** extension not submitted. It spends OpenProtein credits and the SDK token currently fails authentication; needs a token refresh.

---
## AMENDMENT A4 - 2026-10-20, written BEFORE any BioEmu 2 prediction exists. Origin: user request in chat ("Bio emu 2 just dropped. See if you can use it as well.")
**Engine:** `bioemu2` 0.1.0rc0 (Microsoft Research, MIT code, checkpoint `bioemu2-preview` from Hugging Face `microsoft/bioemu2`). Read from the wheel, not yet run: it takes proteins plus CCD or other ligands as a `System` (YAML, Boltz-input converter included), has `predict-structure` and `sample-equilibrium` modes, optional contact conditioning and a physicality filter. It is a pre-release; its training cutoff and whether the checkpoint was trained on ligand-bound cryo-EM or crystal data are NOT known to me yet.
**Arm:** same 28 pilot ligands, same CYP3A4 sequence, heme (HEM) as a ligand entity, 10 samples per ligand in `sample-equilibrium` mode (the mode that is meant to diversify), default physicality filter, NO contact conditioning and NO steering toward the iron (FINDING 019: the heme-contact restraint is a null; a conditioned arm would be a separate amendment). If the engine cannot express the Cys442-Fe bond, it runs unbonded, as OpenBind-0 did, and that is reported as a capability limit.
**Manipulation check (committed now):** Fe-SG < 3 A in at least 50% of samples (heme in its site) and at least 90% of samples keep the ligand within 12 A of the iron; otherwise the run is declared invalid, fixed once (at most one setup change, documented before rerun), and otherwise dropped without a performance claim.
**Scorer and rules:** `score_engine.py`, then `pilot_metrics.py` and `a3_metrics.py`, unchanged. Decisions as in A1/A3: BETTER and COMPLEMENT are judged on the UNSEEN subset (release after max(engine cutoff, 2023-06-01)); if the cutoff cannot be found it is treated as unknown, the pilot is descriptive, and nothing is expanded on the basis of seen ligands.
**Controls decided in advance (this time before the result):** (a) the PoseBusters-gated union oracle against the same number of extra Boltz samples, (b) the same against the Boltz draw of seed 7 and one more fixed seed (11), reported together so draw sensitivity is visible. COMPLEMENT only counts if it survives (a).
**Budget and fair use:** public `gpu` partition only, at most 1 GPU at a time, wall time requested per job (<= 8 h), resumable, no lab partitions. No work on the 20 test ligands.
**Expansion:** to the other 59 validation ligands only if the pilot meets the frozen expansion rule (M1 >= Boltz - 0.02 or M6 >= +0.03) AND the manipulation check passes.
