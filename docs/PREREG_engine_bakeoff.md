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
