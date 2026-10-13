# FINDING 050 - PXR structure track by POTENCY: what was achievable for strong binders, and are weak-binder crystals informative?

Status: **post-hoc and descriptive. Nothing here was pre-registered; every test below is exploratory.** Only the tier cut-offs were fixed before any outcome was looked at: **potent pEC50 >= 6.0 (n=29), moderate 5.5-6.0 (n=31), weak < 5.5 (n=48), "no activity record" (n=76: 73 fragments + 3 drug-like never tested or without a curve; never called weak)**.
Code: `scripts/pxr_post/potency_{common,tiers,truth,site,lattice,q2,transfer,transfer_stats,gap,belief,viewer}.py` (resumable; caches in `D:/cyp_scratch/pxr_post/potency/`). Outputs: `data/processed/pxr_post/potency_*.csv`, `data/processed/pxr_post/viewer/` (tiers.json, structures.json, exemplar_rule.md; 0.5 MB). Builds on FINDING 045 (scorer validated to the leaderboard: 0.5651 vs 0.5640).

## Plain-language summary

1. **The belief "for potent compounds one can statistically reach 0.90-0.95, the rest is luck" is NOT supported by these data.** For the 29 potent ligands our submission scored **0.634** (95% CI 0.564-0.701). The best achievable pose among the 13 pool models (an oracle that peeks at the truth) averages **0.721** (0.663-0.779); only **5 of 29 (17%, CI 3-31%)** potent ligands have any pool pose >= 0.9, and we submitted one for **2 of 29 (7%)**.
2. **0.90-0.95 is also at or above the truth's own reproducibility.** Where the crystal holds the ligand in both dimer copies (26 of 29 potent ligands), scoring copy A against copy B gives a mean LDDT-PLI of **0.888 (0.842-0.920)**; only **58% (38-77%)** of those ligands reproduce at >= 0.9 and **15% (4-31%)** at >= 0.95. A perfect, independent re-determination of the structure would therefore average about 0.89-0.90 on potent ligands, not 0.95. (A prediction that matches one copy exactly would still score 1.0 against the best-of-A/B metric; so this is a statement about expected reproducibility, not a hard cap.)
3. **A 'knows how strong binders bind' analog-transfer model gets closer but not to 0.9.** Leave-one-out transfer from other crystal ligands (maximum-common-substructure placement, protein = the target's own crystal protein, i.e. optimistic) gives, for potent ligands, **0.671** with the largest-MCS template and **0.775** if the best of the top 3 templates is picked using the truth; its union with the pool oracle is **0.862 (0.819-0.899)**, and **45% (28-62%)** of potent ligands reach >= 0.9 in that union. Only about **23% (8-38%)** are within reach under the transfer ceiling AND reproducible at >= 0.9 in the crystal. The gain comes mostly from same-series templates (45% of potent ligands have one), which is the optimistic case.
4. **Where the gap to 0.9 sits (potent, mean shortfall 0.268 per ligand):** selection inside the existing pool 0.082 (31%); the pool simply lacking a >= 0.9 pose 0.186 (69%), of which, by the best pool pose's geometry, pocket clash with the crystal's own side chains 0.092, other conformer/partial shift 0.067, orientation 0.027, second site 0.000.
5. **Weak binders' crystal poses are informative, not random soak noise, by every proxy available without density maps.** 47 of 48 weak ligands sit in the main site (potent 29/29), reproduce the Gln285/Phe288 anchors at 83%/98% (potent 86%/100%), are ordered like the potent ones (ligand/pocket B ratio 1.03 vs 0.96), and agree between dimer copies as well as potent ligands do (cross-copy LDDT 0.891 vs 0.888). Two real differences: weak ligands occupy **both** dimer copies less often (62% vs 90%), and they make fewer peripheral hydrophobic anchor contacts (Met323 50% vs 79%), consistent with smaller, less-anchored ligands. **Fragments with no activity record are a different population**: 13 of 73 (18%) sit off the main site, they are less ordered (B ratio 1.20) and make far fewer anchor contacts, though those that are in the site and in both copies still reproduce (0.885).
6. Pose-prediction accuracy is **not** related to potency itself (Spearman pEC50 vs final score 0.124, CI -0.08 to 0.30, n=107); the potent tier scores higher than weak (+0.112, CI +0.021 to +0.202) but ligand size, rigidity and series are confounded with potency here.

## Tables

### T1. Q1: per-tier ceilings (mean LDDT-PLI; 95% bootstrap CI over ligands)
| tier | n | submitted final | 13-model pool oracle | best single engine (full coverage) | pool has pose >= 0.7 / 0.8 / 0.9 | final >= 0.9 | crystal-copy ceiling (A<->B), n two-copy |
|---|---|---|---|---|---|---|---|
| potent | 29 | 0.634 [0.564,0.701] | 0.721 [0.663,0.779] | of3ft 0.586 | 52% / 41% / **17%** [3,31] | 7% [0,17] | 0.888 [0.842,0.920], 26 |
| moderate | 31 | 0.480 [0.408,0.551] | 0.641 [0.575,0.707] | of3ft 0.499 | 42% / 29% / 6% | 0% | 0.886 [0.851,0.915], 25 |
| weak | 48 | 0.522 [0.466,0.583] | 0.650 [0.601,0.699] | of3ft 0.524 | 44% / 19% / 4% | 2% | 0.891 [0.835,0.927], 30 |
| no record (73 fragments) | 76 | 0.600 [0.534,0.662] | 0.710 [0.649,0.765] | esm2_full 0.571 | 57% / 53% / 36% | 22% | 0.869 [0.811,0.920], 49 |
| all | 184 | 0.565 [0.530,0.599] | 0.685 [0.652,0.715] | esm2_full 0.535 | 50% / 38% / 20% | 11% | 0.881 [0.854,0.905], 130 |

Notes. The pool is ONE pose per model (13 models after excluding the format-artefact sets `boltz1`, `decaf`), so "oracle" is an oracle over 9-12 poses per ligand (potent: median 11), not over 20-sample pools. Partial-coverage engines are listed in `potency_engine_by_tier.csv` (e.g. `af3_massive`, 58 ligands, scores 0.542 on the ones it covers, 0.975 on the 2 weak ones, n too small to read). For potent ligands the per-engine mean is at most 0.586 and the share of an engine's poses >= 0.9 is at most 10% (protenix_v2, 3 of 29). Among all tiers the ">= 0.9" rate is dominated by fragments (small, rigid, easy).

### T2. "Is 0.90-0.95 within reach?" for potent ligands (95% CI over ligands)
| ceiling | mean | share of potent ligands >= 0.9 |
|---|---|---|
| submitted entry | 0.634 [0.564,0.701] | 7% [0,17] |
| 13-model pool oracle (peeks at truth) | 0.721 [0.663,0.779] | 17% [3,31] |
| crystal reproducibility (A<->B, 26 two-copy ligands) | 0.888 [0.842,0.920]; best-of-two 0.898 [0.852,0.929] | 58% [38,77] (>= 0.95: 15% [4,31]) |
| analog transfer, variant A (templates = other POTENT ligands only), largest-MCS template | 0.600 [0.522,0.678] | 14% [3,28] |
| ... best of top-3 templates (truth-oracle) | 0.675 [0.607,0.743] | 17% [3,31] |
| ... union with pool oracle | 0.807 [0.754,0.859] | 34% [17,52] |
| analog transfer, variant B (all ligands with an activity record) / C (all 183 others), largest-MCS | 0.666 / 0.671 | 17% / 17% [7,31] |
| ... best of top-3 (truth-oracle) | 0.771 / 0.775 [0.719,0.830] | 28% / 28% [14,45] |
| ... union with pool oracle | 0.857 / **0.862 [0.819,0.899]** | 45% / **45% [28,62]** |
| reproducible >= 0.9 AND union(pool, transfer C) >= 0.9 (26 two-copy ligands) | - | 23% [8,38] |

Verdict on the belief: even the most generous ceiling here (transfer with a truth-oracle template choice, union with the pool oracle, holo crystal protein) leaves 55% of potent ligands below 0.9 and averages 0.86; a score of 0.95 is above the crystal's own reproducibility for 85% of potent ligands. The data support "a strong binder is somewhat better predicted" (+0.11 over weak, exploratory) but not "0.90-0.95 is statistically reachable". Caution on the other direction too: n=29, and ligands cluster into a few series (DL02 4, DL00 2, DL01 2 ...), so ligand-level bootstrap CIs are probably too narrow.

### T3. Q1b: leave-one-out analog-transfer ceiling (templates = other crystals; variant C = all 183 others; strict = same-compound templates removed, which changed nothing, 0 identical)
Coverage (top template MCS >= 8 heavy atoms): variant A 183/184 (99.5%), B 184/184, C 184/184. Median top-template MCS for potent ligands: A 14, B/C 20 atoms; Tanimoto (Morgan r2) median 0.31 (A) / 0.55 (B,C).

| tier (variant C) | n | largest-MCS template | best of top 3 (truth-oracle) | pool oracle | union(pool, MCS) | union(pool, best-of-3) | final |
|---|---|---|---|---|---|---|---|
| potent | 29 | 0.671 [0.582,0.755] | 0.775 [0.716,0.831] | 0.721 | 0.831 | 0.862 | 0.634 |
| moderate | 31 | 0.570 [0.467,0.665] | 0.665 [0.582,0.739] | 0.641 | 0.715 | 0.760 | 0.480 |
| weak | 48 | 0.601 [0.526,0.678] | 0.689 [0.628,0.753] | 0.650 | 0.716 | 0.752 | 0.522 |
| no record | 76 | 0.531 [0.469,0.595] | 0.615 [0.558,0.668] | 0.710 | 0.741 | 0.748 | 0.600 |
| all | 184 | 0.578 [0.539,0.617] | 0.668 [0.634,0.701] | 0.685 | 0.745 | 0.769 | 0.565 |

Score vs MCS size (variant C, all 184): MCS 8-11 atoms 0.581 (n=40), 12-15 0.491 (59), 16-19 0.566 (39), 20+ 0.697 (46); Spearman(MCS atoms, score) +0.21, Spearman(MCS fraction of the ligand, score) +0.40 (p=2e-8, exploratory). **Optimistic-case flag:** top template from the SAME series (53 of 184; 13 of 29 potent) scores 0.741 vs 0.512 when from a different series (all ligands), and for potent ligands 0.735 vs 0.618; in variant A (potent-only templates) the best-of-3 reaches >= 0.9 for 0 of 21 potent ligands with a different-series template, versus 5 of 8 with a same-series one. All 184 crystals are P2(1)2(1)2(1) of the same construct, and the target's OWN crystal protein is used, so side-chain clashes the co-folders suffer are absent. The conformer step (min clash with the target's crystal protein, then MMFF energy) also uses the crystal pocket and is not available at inference.

### T4. Q1c: accounting for the gap to 0.9, potent tier (mean of max(0, 0.9 - score) per ligand; categories heuristic, from FINDING 045's thresholds; exploratory)
| piece | LDDT-PLI per ligand | share of the 0.268 |
|---|---|---|
| better selection inside the existing pool (perfect selector, capped at 0.9) | 0.082 | 31% |
| pool lacks a >= 0.9 pose (0.186), of which: pocket side chains (best pool pose has atoms < 2.2 A from the crystal's own protein) | 0.092 | 34% |
|   other conformer / partial shift | 0.067 | 25% |
|   orientation (principal-axis angle of the best pool pose > 60 deg) | 0.027 | 10% |
|   second site / wrong place (> 4 A) | 0.000 / 0.000 | 0% |
| (parallel counterfactual, not additive) analog transfer replacing the pool oracle | removes 0.099 with the largest-MCS template, 0.126 with the truth-oracle best-of-3 (of the 0.186) | 37-47% |
| (parallel) truth reproducibility: mean max(0, 0.9 - cross-copy LDDT) over 26 two-copy ligands | 0.035 | not modelling error |

Reading it for the six levers asked about: **selection** is worth at most 0.082 and cannot reach 0.9 alone (31%); **better generation** is the larger part (69%), and within it **pocket side chains** (34% of the total) and **conformer/partial shift** (25%) outweigh **orientation** (10%; 045's 46% 'flipped' share is over all poses, the best pose per ligand is rarely flipped, and the metric is already symmetry-aware through `best_ligand_mapping`, so a symmetric-substituent flip costs nothing); **the second site is worth nothing for potent ligands** (29/29 on the main site; it matters for fragments, 0.083 of their shortfall); **analog/template transfer** could close roughly 50-70% of the pool shortfall (0.099-0.126 of 0.186) but only in the optimistic setting above. These pieces overlap physically (a clash-limited pose is also a shifted one), so the split is attribution by the best pool pose, not causal.

### T5. Q2: is the weak-binder crystal pose informative? (group means; effect vs potent with 95% bootstrap CI; Hedges g for continuous, difference for proportions; exploratory, ~30 metrics, no multiplicity correction)
| metric | potent (29) | moderate (31) | weak (48) | fragments, no record (73) | weak vs potent | fragment vs potent |
|---|---|---|---|---|---|---|
| ligand/pocket B ratio | 0.959 | 1.041 | 1.025 | 1.198 | g +0.55 [+0.06,+1.08] | g +1.09 [+0.80,+1.72] |
| ligand B (A^2) | 45.8 | 48.8 | 46.1 | 55.6 | +0.04 [-0.41,+0.50] | +0.73 [+0.44,+1.16] |
| partial occupancy or altloc | 0% | 0% | 2% | 1% | +0.02 [0,+0.06] | +0.01 [0,+0.04] |
| resolution / R-free | 2.07 / 0.256 | 2.11 / 0.256 | 2.04 / 0.254 | 2.03 / 0.239 | similar | slightly better |
| buried fraction (Shrake-Rupley) | 0.924 | 0.926 | 0.908 | 0.893 | g -0.42 [-0.96,+0.08] | g -0.90 [-1.53,-0.37] |
| ligand present in both dimer copies | 90% | 81% | **62%** | 63% | -0.27 [-0.44,-0.11] | -0.27 [-0.42,-0.09] |
| A<->B copy RMSD > 2 A (two-copy) | 3.8% | 4.0% | 3.3% | 8.7% | -0.01 [-0.12,+0.09] | +0.05 [-0.07,+0.15] |
| cross-copy LDDT-PLI | 0.888 | 0.886 | 0.891 | 0.885 | +0.03 [-0.43,+0.64] | -0.02 [-0.38,+0.58] |
| main-site occupancy | 100% | 97% | 98% | **82%** (13/73 off-site, CI 9-27%) | -0.02 [-0.06,0] | -0.18 [-0.26,-0.10] |
| Gln285 H-bond / Ser247 H-bond / His407 H-bond | 86 / 52 / 34% | 81 / 52 / 32% | 83 / 46 / 21% | 74 / 32 / 16% | -3 / -6 / -14 pts, all CIs include 0 | -12 / -20 / -18 pts |
| Trp299 / Phe288 / Tyr306 / Met323 contact | 100 / 100 / 97 / 79% | 90 / 100 / 87 / 65% | 92 / 98 / 81 / 50% | 62 / 77 / 68 / 44% | -8 / -2 / -15 / -29 pts (Trp299, Tyr306, Met323 CIs exclude 0) | -38 / -23 / -28 / -35 pts |
| heavy atoms | 25.4 | 25.1 | 22.6 | 14.3 | smaller | much smaller |
| nearest-potent centroid distance (median A; potent = leave-one-out) | 0.56 | 0.68 | 0.76 | 1.20 | +0.58 g [0.27,0.91] | |
| ligand efficiency pEC50/heavy | 0.251 | 0.233 | 0.221 | n/a | g -0.91 [-1.44,-0.49] | |

Overlap with the potent ligands' occupied volume: the share of ligand atoms within 1.5 A (and even 1.0 A) of any potent-ligand atom is saturated (93-96% for moderate/weak, 96% for potent, 90% for fragments) because the 29 potent ligands x copies tile the whole pocket, so it does not discriminate; the mean nearest-potent-atom distance does (potent LOO 0.42 A, weak 0.50, moderate 0.52, fragments 0.61). Positive controls: the lattice-contact count in `gt_survey.csv` was exactly 0 for every ligand (a too-clean number), so it was recomputed atom-wise (`potency_lattice.py`): 0 ligand atoms touch a symmetry mate or the other chain in any tier, while the same search finds 154 protein-image contacts, so the zero is real (the pocket is buried) and packing does not distinguish tiers.

Pose accuracy vs potency (Spearman, 95% CI): pEC50 vs final score +0.124 [-0.08,+0.30] (n=107), vs pool oracle +0.102 [-0.09,+0.29]; ligand efficiency vs final +0.226 [+0.04,+0.40]; within the weak tier pEC50 vs final -0.210 [-0.49,+0.16], pEC50 vs oracle -0.203 [-0.50,+0.11]; heavy atoms vs oracle in the weak tier -0.360 [-0.60,-0.08]. Tier gaps in score: potent minus moderate final +0.154 [+0.056,+0.255]; potent minus weak +0.112 [+0.021,+0.202]; potent minus fragments +0.036 [-0.059,+0.134]; on the oracle the gaps are +0.079 [-0.007,+0.167] and +0.070 [-0.007,+0.147]. The 8 weakest ligands (pEC50 < 4.5, essentially inactive) are on the main site (8/8), ordered (B ratio 0.96), reproduce across copies (0.93) and score 0.704 - the opposite of what a random soak artefact would give, but n=8.

**Verdict by sub-population.** Moderate and weak (pEC50 < 5.5): informative - same site, same anchors for the polar and aromatic hot spots, well ordered, copy-reproducible; the only signatures of weaker binding are less frequent occupancy of the second dimer copy and fewer peripheral contacts. Fragments with no record: partly informative - 82% in the main site and reproducible when present in two copies, but less ordered, less buried, with fewer anchor contacts and an 18% second-site share; "never tested" does not mean "does not bind", and nothing here says whether the activity is absent.

## Caveats
- Post-hoc, exploratory, descriptive; ~30 Q2 metrics with no multiplicity correction; bootstrap over ligands treats ligands as independent although they cluster in series (CIs likely too narrow). n=29 potent ligands.
- Potency tiers come from the pre-joined `final_vs_oracle_act.csv` (pEC50 from the released activity tables); the join was not re-audited. 76 ligands have no record (73 fragments + 3 drug-like); they are never treated as weak.
- "Truth quality" uses deposited-file proxies only (B-factor ratio, occupancy, altlocs, contacts, copy agreement); no electron-density maps, so no RSCC/EDIAm. Absence of a density-support number is a real limit on the "noise vs informative" question.
- The cross-copy LDDT-PLI is an ad hoc reproducibility proxy, available for 130 of 184 ligands (26 of 29 potent). The leaderboard metric takes the better of the two chains, so a model can in principle beat this number by matching one copy.
- The pool is one pose per model, not the 20-sample pools; the oracle is therefore a lower bound on what generation could supply, and partial-coverage engines (`af3_iface` 115, `af3_massive` 58, `chai` 30, `restr` 87 ligands) make per-ligand oracles unequal.
- Analog transfer is an upper-bound-style experiment: target's own crystal protein, one crystal form, conformer choice by clash against the crystal pocket, best-of-3 template choice by the true score ("truth-oracle"); templates use only chain A (else B) of each other crystal; up to 4 MCS atom mappings per pair share the 50 conformers; MCS from rdFMCS with a 2 s timeout (`timeout` flag stored per pair). The ETKDG per-embed `timeout=6` was added partway through the run (about the first 90 ligands were built without it, because a few embeddings hung for minutes); it can only affect the slow cases, but the run is not perfectly uniform. The 12 lowest-clash conformers were scored for the "conformer oracle"; the MCS-selected number scores only the clash/energy pick.
- The gap split uses 045's ad hoc thresholds and the single best pool pose per ligand; it attributes, it does not prove cause.
- None of this changes the CYP3A4 conclusions; it bounds what a PXR-style test could have shown. The transferable lesson is conditional: a crystal-matched analog is the only lever here that approaches the reproducibility ceiling, and it needs a same-series structure in the same crystal form.

## Viewer data (`data/processed/pxr_post/viewer/`)
`tiers.json` (184 records: smiles, pEC50, tier, series, final, oracle, best engine, copy RMSD, truth-quality metrics, transfer scores for variants A/B/C) and `structures.json` (16 exemplars: crystal chain A/B ligand, submitted pose, best pool pose, 6 spread pool poses, template-transfer pose, each with LDDT-PLI and engine label, all in one shared ligand atom order = crystal display-chain order, with bonds and protein pocket residues within 10 A; 2-decimal coordinates). Exemplar rule (fixed in code before inspecting structures): 4 highest and 4 lowest `final` among potent; 4 highest `final` among weak; 4 lowest `final` among weak ligands flagged unstable (copy RMSD > 1.5 A, cross-copy LDDT < 0.8, off the main site, or B ratio in the top tercile of weak). Selected: potent best x02691-1, x02792-1, x02909-1, x02859-1; potent worst x03055-1, x02793-1, x02742-1, x02800-1; weak good x00035-1, x03385-1, x03030-1, x03080-1; weak bad x03051-1, x03259-1, x03406-1, x02819-1. Submitted-pose and pool-pose scores in the viewer reproduce `potency_master.csv` exactly.
