Q3: viewer data -> data/processed/pxr_post/viewer/{tiers.json, structures.json, exemplar_rule.md}.
EXEMPLAR RULE (fixed before looking at structures; ties broken by sid):  from the final submission score ('final'):
  potent_best  = 4 highest-final potent ligands ; potent_worst = 4 lowest-final potent ligands ;
  weak_good    = 4 highest-final ligands of the weak tier (pEC50<5.5) ;
  weak_bad     = among weak-tier ligands flagged UNSTABLE (copy RMSD>1.5 A, or cross-copy LDDT<0.8, or off the main site, or ligand/pocket B ratio in the top tercile of weak),
                 the 4 lowest-final (filled from the lowest-final weak ligands if fewer than 4 are flagged).
Per ligand: crystal chain A, chain B (if present), submitted final, best pool pose, 6 further pool poses (evenly spaced over the remaining score-ranked poses), template-transfer
pose (variant C, top-MCS template).  One shared ligand atom ordering = the crystal display-chain ligand atom order; all in the display-chain crystal frame.  2-decimal precision.

Selected: {
 "potent_worst": [
  "x03055-1",
  "x02793-1",
  "x02742-1",
  "x02800-1"
 ],
 "potent_best": [
  "x02691-1",
  "x02792-1",
  "x02909-1",
  "x02859-1"
 ],
 "weak_good": [
  "x00035-1",
  "x03385-1",
  "x03030-1",
  "x03080-1"
 ],
 "weak_bad": [
  "x03051-1",
  "x03259-1",
  "x03406-1",
  "x02819-1"
 ]
}
