# Falsifiable prediction, written 2026-10-07 before any trajectory was analysed

Test: starting from APO 1TQN (ligand-free), explicit solvent, >=3 replicas, does MD sample
side-chain states seen in ligand-bound CYP3A4 crystals?

Definitions (fixed now).
- A "holo-novel state" of residue R = a (chi1,chi2) vector observed in >=1 ligand-bound crystal chain
  that is MORE than 30 deg (max over chi of circular difference) from the apo 1TQN vector of R.
- A frame "matches" a holo state if every chi of R is within 30 deg of that crystal chain's vector.
- Pocket volume: fpocket volume of the Fe-distal active-site pocket, computed identically on ligand-stripped
  crystal chains and on trajectory frames; "within crystal range" = between crystal chain min and max.

Prediction (my honest prior, from FINDING 028's rigidity result and the short sampling):
 P1. Phe215, Arg212, Phe304: occupy a holo-novel state in <10% of frames in at least 2 of 3 replicas
     (rare or absent at tens of ns). Leu210 and Phe108 (more exposed, B-C/F-G loop) will leave their
     starting rotamer more often, but still not reach crystal-matching novel states in a majority of frames.
 P2. Active-site fpocket volume stays in the lower half of the crystal range; maximum open ligand-bound volumes
     (ritonavir/ketoconazole-class) are not reached.
 P3. The F/G loop (residues 210-220) has the largest RMSF of the pocket-lining region, and MD fluctuation
     is larger than the 0.077 A inter-ligand motion of the co-folded pocket (FINDING 028) but its sampled
     chi states are mostly a subset of the crystal chi states.
FALSIFIED if: any of Phe215/Arg212/Phe304 is in a holo-novel state in >=10% of frames in >=2 of 3 replicas
(P1), or the pocket volume exceeds the 75th percentile of the crystal range in >=10% of frames (P2).
