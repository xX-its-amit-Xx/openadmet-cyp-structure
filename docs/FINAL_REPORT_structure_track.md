# Final report - OpenADMET CYP3A4 structure-prediction track

Written 2026-11-03 (final scoring date). Everything below is from files in this repo; numbers carry their finding or prereg reference.

## What was submitted
One entry, `submissions/03_drop_pbfilter.zip` (md5 46e416e1..., 20 flat `<id>.pdb`, ligand residue `LIG`, heme kept), accepted 2026-10-05 as alias `450nm`. Recipe: Boltz-2 pool (20 x 20 samples on Explorer, Cys442-SG to heme-Fe bond, staged 6,979-sequence MSA), cross-engine consensus selector (Chamfer medoid in the heme frame against independent Protenix reference poses, FINDING 011), restricted to PoseBusters-passing poses.

**Board result (captured 2026-11-03 19:15 UTC):** LDDT-PLI **0.4326 +- 0.0488, rank 23 of 59** (it was rank 3 of 19 on 2026-10-06 and 14 of 41 on 2026-10-26; the score has not changed, the field grew). With n=20 ligands and per-ligand SD ~0.2, one standard error is ~0.045, so most neighbouring ranks are within about one SE of each other.

## Why no new entry was submitted today
A replacement must beat the shipped entry under the pre-registered rules. Nothing did:
- Engine bake-off (`PREREG_engine_bakeoff.md`): AF3 blocked on weights provenance; OpenDDE, Protenix-v2, BioEmu 2 and Mol-1 each fail BETTER. OpenDDE and Protenix-v2 are raw COMPLEMENT but equal to extra Boltz samples after PoseBusters gating. BioEmu 2 equilibrium mode is worse (M1 -0.084). The BioEmu 2 propagation repair (A5/A6) lifts Protenix PoseBusters pass from 48% to 97% on 87 ligands, but repaired Protenix vs repaired Boltz is unstable across seeds (+0.033 CI [0.013, 0.054] vs +0.020 CI [-0.002, 0.041]) and the shipped selector does not do better on repaired pools (A7: FAIL, every CI includes 0).
- Mol-1 (A8, 28 pilot ligands): valid (Fe-SG bonded 280/280), M1 +0.043 CI [-0.010, +0.099], survives the extra-Boltz control (+0.043), but unseen subset (n=6) does not confirm, weights licence is unstated, and the 59-ligand extension was not run (the A100 queue had 152 pending GPU jobs on 2026-11-03; the extension needs roughly 17 GPU-hours).
- Selection ideas: metric-aligned MBR selector +0.0154 over incumbent, CI includes 0 (FINDING 052). Physics, prior and fine-tuning routes are closed (FINDINGS 014, 025, 044, 048, 049, 051; Boltz-2 fine-tune -0.03, FINDING 018).
- Designed context (`PREREG_designed_context.md`): partners and dimer do not open the pocket (P1 FAIL); binder design not started.

Per the standing rule, nothing near the 20 test ligands changed without earning it on the 87 validation ligands. Resubmitting the identical zip would change nothing.

## What the work established
1. Co-folding fails on CYP3A4 by orientation, not location; the co-folded pocket excludes the crystal ligand 71% of the time (FINDINGS 024, 027), driven by a rigid F/G loop (Phe215, Arg212, Phe304; FINDING 028). Templates, MD (33% admission, FINDING 046) and partner contexts do not fix it.
2. Boltz confidence ranks poses at chance; cross-engine agreement is the one selector that works (+0.0381 over random, FINDING 011).
3. A PoseBusters failure zeroes LDDT-PLI on the portal, so the best passing pose is the right target (+0.065 recovered).
4. Pool oracle 0.6975 vs shipped selection 0.6164 on validation: ~0.08 LDDT-PLI of selection headroom remains unclaimed.

## Gap to explain, not resolved
Validation expectation was ~0.54-0.58; the board shows 0.4326 (and plain Boltz validation 0.565 vs a 0.395 leaderboard baseline). Candidates, none confirmed: test set is 45% non-coordinating (validation is 83% Type II), cryo-EM vs X-ray pocket shift (untestable: all 116 public CYP3A4 entries are X-ray), n=20 sampling noise.

## Open items after the deadline
- Mol-1 87-ligand extension, and a Molence licence answer before any use in a submission.
- Modal setup and budget before the P450-universe fine-tune prereg (`PREREG_finetune_p450_admission.md`, draft).
- Boltz binder design (P2) not started; low prior after P1.
- Local commits are unpushed; run the validated secret scanner before any push.
