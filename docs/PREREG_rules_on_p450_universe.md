# PREREG — do the med-chem pose rules rank predicted poses WITHIN a ligand? (P450 universe)

**Registered:** 2026-10-08, committed BEFORE any pose-level outcome number exists. Everything after is labelled post-hoc.
Sources of the rules: `data/processed/medchem_rules/` (FORMAL/FOLK status is theirs, not upgraded here) and
`data/processed/cyp3a4_protein_analysis/binding_mode_hypotheses.csv`. Those were derived on CYP3A4 crystals, so CYP3A4 is held OUT of discovery.

## Why this test
The rules agent only showed that TRUE crystal poses satisfy the rules (necessary, not sufficient: Ser119 passed that gate and still
failed as a selector, FINDING 025). The remaining question is whether a rule separates better from worse PREDICTED poses of the same ligand.
The 15 Type I validation ligands cannot answer it (the n=14 noise floor is about +0.043). The P450 universe can.

## Data (frozen)
`data/processed/p450_universe/p450_poses_scored.csv`: 491 pairs, 15,389 poses (protenix_v2, esmfold2, protenix), 366 ligands, 183 targets.
- **Discovery set:** 384 pairs on 173 targets with UniProt != P08684 (165 truth-coordinated, 219 truth-non-coordinated).
- **Confirmation set:** the 107 CYP3A4 (P08684) pairs. TOUCHED ONCE, and only for rules that pass K0-K4 on discovery.
- LDDT-PLI is the outcome (column `lddt_pli`); 125 poses (0.8%) are exactly 0.0 and are kept, with a sensitivity run that drops them.
- **Headroom warning:** the universe is easy (mean LDDT-PLI 0.698; median per-pair gap between the best pose and the mean 0.072, against
  0.127 for CYP3A4). Every result is therefore reported on ALL pairs and on the MATCHED-HEADROOM subset (pair gap >= 0.10).
- Ligand structure: SMILES from `p450_cofold_set.csv`; pose atoms are mapped by RDKit in COORDINATE order with `AssignBondOrdersFromTemplate`
  (`scripts/structure/fragment_transfer._mol_from_3d`), never by atom index, because predicted and crystal ligands list atoms differently.

## Strata (blind: from 2D only, as at test time)
Predicted Type II (`eff_typeII` from `scripts/analysis/medchem_rules/mcr_common.classify`) versus predicted Type I. The truth-coordinated flag is a
DIAGNOSTIC split only, never a selector input.

## Rules (frozen; no fitted parameters; all in the pose's own heme frame, Fe at the origin)
| id | stratum | feature (higher = better) |
|---|---|---|
| **PC** (positive control, the shipped idea) | predicted Type II | `-max(0, d - 2.6, 1.9 - d)`, d = min Fe to ligand N distance |
| **T1** | predicted Type I | `-max(0, 3.0 - d, d - 6.0)`, d = min Fe to ligand heavy-atom distance |
| **T2** | predicted Type I, only ligands with a SOM site of tier <= 2 | `-max(0, 3.0 - s, s - 6.5)`, s = min Fe to the site atoms of the best available `som_tiers` tier |
| **C2** | predicted Type II | `cos(phi)`, phi = azimuth of the ligand centroid about the heme normal, measured from +x |
| **NC1** (negative control) | same pairs as T2 | T2's window applied to one RANDOM sp3 carbon per ligand (seed 7) |
| E3 (exploratory, no kill rule) | predicted Type II | ring-plane stagger, reported only |

## Stages and kill rules
**K0, harness validity.** PC must show a positive mean within-pair rho and a positive gain on predicted Type II. The coordination term is worth +0.14 elsewhere.
If PC fails, the harness is broken and NO other conclusion is drawn.
**K1, truth gate** (crystals, discovery set; needs no pose files): the rule holds on >= 60% of true poses in its own stratum AND exceeds the rigid-rotation-about-Fe
null by >= 20 points. A rule that fails K1 is dropped without downloading a single pose.
**K2, pose-level signal.** Mean within-pair Spearman rho(feature, lddt_pli) > 0 with a cluster-bootstrap CI (resampling TARGETS, 20,000 draws) excluding 0,
AND selection gain (argmax-feature pose minus mean pose, ties random over 64 draws) above the 95th percentile of a random-selection null on the same pairs
(>= 200,000 draws). Both on all pairs and on the matched-headroom subset; the matched-headroom subset decides.
**K3, negative control.** NC1 must NOT pass K2. If it does, the pipeline leaks and nothing is claimed.
**K4, incrementality.** A rule that passes K0-K3 is paired against the shipped cross-engine selection on the same pairs; it counts only if the paired gain is positive.
**K5, confirmation.** Only then, run once on the 107 CYP3A4 pairs. Anything else is logged as a negative and the lever closed.

## Expectation (stated in advance)
Anchor-local features have failed throughout this repo (FINDING 010, 014, 025). I expect PC to pass and T1, T2, C2 to land at the noise floor, with T2 the only one
with a conceptual reason to differ, since it is the only rule keyed to the LIGAND's chemistry (the sites) rather than to the iron geometry.

---
## AMENDMENT A1 — 2026-10-08, made after seeing the FIRST K1 output and before any rerun or any pose-level number
**What happened:** the first K1 run (`scripts/structure/rules_p450_k1.py`) used the null written above, a random rigid rotation about Fe. For PC, T1 and T2
the rule is a window on the Fe-ligand DISTANCE, which a rotation about Fe cannot change, so the "chance" level equalled the true-pose rate to three digits
(PC 83.8% vs 83.7%, T1 83.9% vs 83.9%, T2 26.8% vs 26.8%). A null identical to the observation is a degenerate null, not a result, so no K1 verdict is drawn from that run.
**Amendment:** the K1 null becomes a random rigid rotation about the LIGAND'S OWN CENTROID (centroid position relative to Fe unchanged, orientation randomised) for PC, T1
and T2, and stays a rotation about Fe for C2 (whose feature is the centroid azimuth, which a rotation about the centroid cannot change). This is the pairing the rules agent's gate
already used. The thresholds (60% holds and a 20-point margin) are unchanged. This amendment was written because of the degeneracy, not because of which rules passed.
The first run's table is kept for the record in `data/processed/rules_p450/k1_summary_FIRST_RUN_degenerate_null.json`.

---
## AMENDMENT A2 — 2026-10-08, written before any K2 statistic was computed
**Finding that prompted it:** about a third of the scored poses (r12-r23 of protenix_v2) live on the remote under `pool/p450_dup_reps12_23`, not under the main pose folder, so the
extractor did not retrieve them. Testing the first 23 pairs WITHOUT downloading them: all 264 of the missing poses have an exact LDDT-PLI twin among the retrieved poses of the same pair (264 of 264),
and the mean number of distinct LDDT values per pair is 6.3 for both the full scored table and the retrieved set. So the retrieved set holds every distinct pose; nothing is lost.
The same check shows the retrieved set is itself about 65% exact duplicates (18.2 poses per pair, 6.3 distinct), the known deterministic-sampler effect (FINDING 015; `dedupe_matched.txt`).
**Amendment:** before ALL K2 statistics (rho, gain, headroom, the random-selection null and the bootstrap), poses are collapsed within a pair on the exact tuple
(lddt_pli to 6 dp, d_min to 3 dp, d_N to 3 dp, cos_az to 4 dp), so a duplicated pose counts once. The matched-headroom gap is recomputed on the deduplicated poses and the >= 0.10 cut
is applied to THAT gap. Pair selection for extraction used the un-deduplicated gap, so the matched set can only lose or keep pairs relative to the extracted ones; pairs whose
deduplicated gap falls below 0.10 drop out of the matched-headroom set but stay in the all-extracted set.
This was decided from the duplicate evidence above and `dedupe_matched.txt`, not from any rule's performance. Effective power is lower than the 4,438-pose headline suggests: about 6 distinct poses per pair.
