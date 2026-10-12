# PREREG - how much of the "unreachable" LDDT-PLI is the crystal's fault? (truth-quality audit of the 87 validation ligands)

Written 2026-10-11 before any B-factor/occupancy number is joined to a score. Origin: user direction to treat noisy data as a possible mask over signal and to clean it in a chemically meaningful way.

## Question
Every result in this repo scores predictions against a deposited ligand pose. A ligand that is poorly ordered in its crystal (high B relative to its surroundings, partial occupancy, alternate locations, weak resolution) has an uncertain "truth"; the pool oracle for it is capped by crystal noise, not by the engine, and any selector comparison that includes it adds noise. Is this material on our 87 validation ligands?

## Measurements (all from the deposited mmCIF used as truth, `data/reference/rcsb/`)
- relB = mean B of ligand heavy atoms / mean B of protein heavy atoms within 6 A of the ligand (the copy used as truth).
- min occupancy, count of ligands with altlocs on the ligand, resolution (_refine.ls_d_res_high, else _reflns).
- `order_score` = -relB (higher = better ordered). Ligands are split into tertiles of relB.

## Outcomes (existing Boltz-2 val87b unsteered pool, 20 samples, no new predictions)
O1 oracle (best of 20), O2 mean LDDT-PLI, O3 within-Boltz medoid-selected minus pool mean (descriptive; the shipped cross-engine selector is not re-run here).

## Decision rules (frozen)
- **MATERIAL:** Spearman(relB, O1) <= -0.30 with p < 0.01 (n=87), or the best-ordered tertile's mean oracle exceeds the worst tertile's by >= 0.10 with ligand-bootstrap 95% CI excluding 0.
- Otherwise **NOT MATERIAL**: crystal disorder is not the explanation for the oracle gap and no re-weighting is warranted.
- If MATERIAL: the follow-up (separately pre-registered) is to re-report the open selector results on the best-ordered two tertiles; no result already closed is reopened by this audit alone.
- Confounds reported, not adjusted away: heavy-atom count, Type I vs II, resolution. A partial Spearman controlling for heavy-atom count is reported next to the raw one.
