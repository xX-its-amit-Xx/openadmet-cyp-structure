# PREREG - does an MD pocket ensemble from the APO structure admit the crystal ligand poses? (gate for the MD loop-ensemble idea)

Written 2026-10-11, committed BEFORE any frame is scored. Origin: FINDING 045 addendum, hypothesis 2, the one corner FINDING 028 Addenda 1-2 and 029 left untested (crystal-derived holo and apo templates over 210-216 are refuted; an MD-derived ensemble is not).

## Question
FINDING 027/028: the co-folded CYP3A4 pocket sterically excludes the crystal ligand (71.2% of validation ligands have a closest protein contact < 2.2 A) while the crystal's own protein admits 100%. The 3 x 100 ns apo MD replicas (data/processed/cyp3a4_dynamics, started from 1TQN, never shown a ligand) sample F/G and B/C loop states. **Does that ensemble contain frames whose pocket admits the crystal pose of ligands it never saw?** This is the "hand the feature the answer" gate: if the true pose is not admitted by any frame, no ensemble-redocking or ensemble-scoring idea built on these frames can work, and the route closes.

## Design (fixed now)
- Frames: every 500 ps after the first 2 ns from each of the three replicas (about 196 frames per replica, 588 total), protein heavy atoms only (heme and waters excluded from the contact count), unwrapped by residue/chain as in `analyze_md.py`.
- For each of the 87 validation ligands: take the crystal ligand heavy atoms in the entry used for validation; superpose each frame onto that crystal by the common CA core residues (the 'core' set of `ensemble_aligned_ca.npz`); compute the closest ligand-heavy-atom to protein-heavy-atom distance, excluding the pair of the coordinating donor with the heme (heme is not in the protein set, so no exclusion is needed).
- **Admit** = closest contact >= 2.2 A (the cutoff fixed a priori in FINDING 027, which admits 100% of crystal ligands in their own crystals, minimum 2.22 A).
- **Specificity control:** for every ligand and frame, also test 200 random rotations of the ligand about its centroid (same centroid, uniform SO(3), fixed seed 20261011). A pocket that admits everything is useless for ranking. Enrichment E_L = P(admit | crystal pose) / max(P(admit | random rotation), 1/(200 x frames)) per ligand.
- Baselines computed identically: (a) static apo 1TQN, (b) static crystal protein of the ligand's own entry (must be 100%), (c) the co-fold figure 28.8% admitted (FINDING 027, not recomputed).

## Primary quantities
A_MD = fraction of the 87 ligands for which >= 1% of MD frames admit the crystal pose. A_apo = same for static 1TQN.

## Decision rules (frozen)
- **PASS (route stays open):** A_MD >= 0.60 AND A_MD - A_apo >= 0.20 AND the median per-ligand enrichment E_L >= 3.
- **FAIL (route closed):** A_MD < 0.40, OR A_MD - A_apo < 0.10. The MD-ensemble redocking idea is then closed with the F/G finding.
- Between: reported as INCONCLUSIVE, no follow-up built.
- Noise: the three replicas are reported separately; a PASS must hold in at least 2 of 3 replicas (A_MD >= 0.50 each).
- Stratification reported (not decisive): Type II vs Type I, heavy-atom terciles, ligands touching 210-216.

## What a PASS licenses (and does not)
A PASS licenses ONE follow-up, itself pre-registered before it runs: ensemble redocking of the Boltz validation poses into admitted frames, scored by the existing cross-engine selector as a tie-break only. It does not license any test-set use. It does not license fine-tuning or a new structural prior.

## Caveats stated in advance
- The heme force field is the Giammona/Case/Bayly all-atom heme with no Fe-S validation (see METHODS_and_HEME_PROVENANCE.md); Fe-SG is 2.44 A in MD against about 2.3 A in crystals.
- 100 ns x 3 replicas is short for loop opening; a FAIL here means 'not within this sampling', and is recorded that way, not as proof of closure for longer or enhanced sampling.
- The MD protein is numbered by the 1TQN residue map; the core residues are matched by number.
