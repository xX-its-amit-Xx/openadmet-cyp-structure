# PREREG - crystallographic water as a missing modality: does a conserved-water map recognise the right pose?

Written 2026-10-11 before any water is placed in a frame. Origin: user direction to look for evidence we have not yet considered, and to treat what is ABSENT as information. Searched the record first: no finding mentions hydration or crystal waters (grep of docs/FINDING_*.md; only an unrelated "non-water heteroatom" filter). Co-folders predict no waters, yet CYP3A4's distal pocket is hydrated, and the Type I/Type II split is itself a water event (a ligand either leaves the distal Fe-bound water or displaces it with a donor N).

## Mechanism being tested
A ligand polar atom placed on a site that is a conserved, well-bonded crystal water is cheap (it replaces a bridging water); a ligand apolar carbon placed on such a site is expensive (it strips a water that the protein holds ~in every structure); and sites that are reliably DRY across structures carry no information. If conserved waters mark the polar anchor positions of the pocket, the map should recognise the correct orientation of a ligand it has never seen, which is the failure mode (thesis A).

## Data and cleaning (chemically motivated, fixed now)
- 116 deposited CYP3A4 entries in `data/reference/rcsb/` (see `data/processed/cyp3a4_reference_geometry.parquet`). All structures are superposed onto ONE reference frame by CA atoms of the rigid core (`D:/cyp_scratch/rigid_core.json`, residue numbers); report core RMSD per structure and drop any > 1.5 A.
- A water (HOH oxygen) is KEPT only if: occupancy >= 0.5; B <= 1.5 x the median B of protein atoms within 8 A; at least 2 hydrogen-bond partners (protein/ligand/heme N or O) within 2.5-3.4 A; and the entry resolution <= 2.8 A. Waters failing these are treated as noise, not as evidence of absence.
- Region of interest: within 14 A of the heme Fe in the reference frame.
- Map rho_w(x) = (number of kept waters within 0.7 A sigma Gaussian) / (number of structures whose resolution-eligible protein covers x), computed LEAVE-ONE-LIGAND-OUT: for ligand L the map excludes every entry that contains L (and every entry with the same Butina 0.6 ligand cluster, so close analogues are also excluded).
- A matched OCCUPANCY control map rho_l(x) built the same way from other entries' ligand heavy atoms, because ligands displace waters and the water map could be re-encoding the (refuted, FINDING 030) ligand occupancy prior.

## Score (fixed form, no fitted parameters)
W(pose) = sum over ligand N/O atoms of rho_w(x) minus 1.0 x sum over ligand C atoms of rho_w(x), in the common frame, divided by ligand heavy-atom count. Variants reported, not decisive: reward-only; penalty-only.
Poses: the crystal ligand (the "answer") and the 20 Boltz-2 val87b unsteered poses per ligand (87 ligands), each placed in the reference frame by the same core-CA superposition.

## Gates (frozen, in order; a failed gate stops the programme and is recorded as FINDING 049)
- **G1, hand the answer:** for the 87 ligands, rank of W(crystal) among {W(crystal)} U {W(20 poses)}: median percentile >= 0.70 AND one-sided Wilcoxon vs 0.5 p < 0.01 AND above the 99th percentile of a null in which the water map is rotated by a random SO(3) about the Fe (2,000 draws). Also report the same for the occupancy control and for W with the occupancy map regressed out; the water term must add beyond occupancy (partial rank correlation > 0 with CI excluding 0).
- **G2, within-pool selection (only if G1 passes):** mean within-ligand Spearman(W, LDDT-PLI) >= +0.10 with ligand-bootstrap CI excluding 0, AND selecting argmax W gains >= +0.02 over random with a 99th-percentile null from the rotated map.
- **G3 (only if G2 passes):** the shipped cross-engine selector with W added as a z-scored term (single weight chosen on P450-universe poses, never on CYP3A4) must beat the selector alone by the noise floor of FINDING 007 (+0.0138) on leave-one-ligand-cluster-out folds. Nothing here touches the 20 test ligands.
## Caveats stated in advance
Waters are defined by X-ray density at 2-3 A and are partly modelling choice; 116 entries cluster on ~40 scaffolds so the effective sample is smaller; the map is CYP3A4-specific and the cryo-EM test structures may resolve waters differently (typically fewer). A failure here says the conserved-water signal is not recoverable from these data, not that waters do not matter.
