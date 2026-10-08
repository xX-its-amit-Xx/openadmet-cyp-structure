# FINDING 043 — the P450 fold has no non-P450 relative in the PDB, and no complex reproduces it from two chains

**Date:** 2026-10-07 · **Status:** measured; Foldseek 10 on Explorer (Slurm 10883335 and 10895197), CPU only · **Verdict:** the
"CYP evolved from a fused protein-protein complex whose parts persist elsewhere" hypothesis finds **no structural support**; this
does NOT show the hypothesis false (see limits).

## Question
CYP3A4 (1TQN, ligand-free, 468 residues) against the PDB and AlphaFold/Swiss-Prot with no hit cap. Does any NON-P450 protein
match the whole fold, or does any pair of chains in a complex match its two halves?

## Settings, and why the first pass was not enough
Pass 1 (`-e 1e-3`, TM-align mode): every hit had TM >= 0.78, which is a threshold artefact of those settings, so distant relatives could not
appear. Pass 2 (`-e 1e6 -s 9.5 --max-seqs 100000 --tmscore-threshold 0`) removes that floor. Four middle 120-residue windows returned
ZERO hits in pass 1, a settings failure and not biology. P450 status was assigned from RCSB entity annotations (Pfam PF00067, CATH 1.10.630.10, or a
P450/CYP entity description), not from names alone. Results were ranked by **query-normalised** TM (`qtmscore`), because `alntmscore`
is normalised by the aligned region and rewards short helical matches.

## Results (PDB, permissive pass)
| query | P450 hits | non-P450 hits | non-P450 with qTM >= 0.5 and qcov >= 0.6 |
|---|---|---|---|
| full chain | 1,153 (qTM median 0.81) | 6,775 | **1**: 6M7L chain A, qTM 0.68, the X-domain of an NRPS, seen in complex with the P450 OxyA |
| N-terminal half | 924 | 7,111 | 2: ATP-citrate synthase, an RNA helicase (qTM 0.51, identity 1.7%, target-normalised TM 0.10-0.21) |
| C-terminal half | 1,150 | 6,270 | 1: again 6M7L chain A (qTM 0.72) |

Every other non-P450 full-chain hit has qTM <= 0.31 (unrelated-protein level). The half-chain hits near qTM 0.5 are huge helical-repeat
proteins (proteasome subunit, helicase, ATP-citrate synthase) at 1-2% identity with a tiny target-normalised TM: the signature of a loose helix
superposition, and no null distribution was computed, so they are not evidence of homology.

## The two P450-fold partners
Two non-catalytic P450-fold proteins act as partners inside hetero-complexes: 6M7L (the X-domain with OxyA) and 2YJN chain B (EryCII with the
glycosyltransferase EryCIII, which the PDB labels an isomerase). They match CYP3A4 at 12-13% sequence identity with probability 1.0. This is a
P450 fold used as a PPI scaffold, the REVERSE of the proposed direction. Whether the literature calls both P450-like is a recollection, not verified here.

## What this does not show
- Absence in today's PDB and Swiss-Prot is not absence in nature; ancient parts could have diverged beyond structural detection.
- No search for pairs of chains within one complex was run beyond the per-half hits above (no interface-geometry check, no shuffled-cut control).
- The literature agent found no paper proposing the fusion origin either (Europe PMC abstracts and open pages only; PMC full texts were blocked).

## Consequence for the project
No distant-fold template or "ancestral complex" prior is available for CYP3A4. This finding costs nothing against the leaderboard; it just removes a lane.
