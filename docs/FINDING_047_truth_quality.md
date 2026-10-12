# FINDING 047 - crystal disorder does NOT explain the oracle gap (truth-quality audit, NOT MATERIAL)

Pre-registered in `docs/PREREG_truth_quality.md` (committed before the join). Code `scripts/truth_quality/audit.py`; table `data/processed/truth_quality_audit.csv`.

## Result (87 validation ligands, Boltz-2 val87b unsteered pool, 20 samples)
- relB (ligand B / B of protein atoms within 6 A): median 1.20. Only 1 ligand has alternate locations and 5 have occupancy < 1; median resolution 2.65 A.
- Spearman(relB, oracle) = **-0.044** (p=0.69); vs mean LDDT-PLI +0.068; vs within-Boltz medoid gain +0.090 (all p > 0.4). Partial on heavy-atom count: -0.040 (p=0.72).
- Tertiles of relB: oracle well-ordered 0.738, mid 0.650, poor 0.705; well minus poor +0.033, bootstrap CI [-0.034, +0.100] (rule needed >= 0.10 with CI excluding 0).
- Type I ligands are less ordered than Type II (relB 1.48 vs 1.19) and have a lower oracle (0.64 vs 0.71), but within a class order does not predict the oracle.

## Verdict
**NOT MATERIAL.** Under the frozen rule, disorder in the deposited ligand is not what caps the pool oracle on CYP3A4, so no re-weighting or subsetting of the validation set is warranted, and no previously closed result is affected. The "unreachable" 0.30 is a modelling gap, not crystal noise.

## Caveats
Only the B-factor/occupancy/altloc/resolution proxies were tested; no maps were available, so real-space fit (RSCC) was not measured. The medoid used is the within-Boltz one, not the shipped cross-engine selector. A ligand-level truth can also be wrong in a way B-factors do not show (a mis-built pose at modest resolution), which this audit cannot see.
