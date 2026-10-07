# FINDING 042 — identical-ligand transfer from functional analogues is dead on coverage

**Date:** 2026-10-07 · **Status:** measured, CPU-only, public RCSB queries only · **Verdict:** **KILLED at S0** by the
rule pre-registered in `PREREG_functional_analogue_transfer.md`. **Provenance note:** the pre-registration was originally committed as `ddbebe3` on 2026-10-07 at 10:02 local time, before any coverage number existed. The public history was rewritten at 10:05 the same morning to remove a credential (see the security commit), which discarded that hash. The commit that now carries the file is dated AFTER the results; the file's text is unchanged from the original, but the 'committed first' ordering is no longer provable from git alone.

## What was asked
Do non-CYP promiscuous-ligand proteins (PXR O75469, CAR Q14994, HSA P02768, AGP1 P02763, P-gp P08183/P21447, BCRP Q9UNQ0)
carry usable information about how the SAME ligand sits in CYP3A4? S0 asks only whether any such complex exists.

## What was measured
| set | ligands | with >= 1 identical-ligand analogue complex | pre-registered kill |
|---|---|---|---|
| validation (CCD codes) | 87 | **2** (PG4 = a crystallisation additive, and CL6) | < 15 |
| test (graph-exact SMILES) | 20 | **0** | < 3 |

Method: RCSB Search API, ligand identity AND analogue UniProt accession, per ligand. Scripts:
`scripts/structure/analogue_coverage.py`; tables in `data/processed/analogue_transfer/`.

## How the number was checked rather than trusted
A coverage of 2/87 is a clean number from a query I wrote, so the query was tested on known positives first: rifampicin (RFP)
in PXR returns 1SKX, ibuprofen (IBP) in HSA returns 2BXG, heme returns 1N5U and 1O9X. Two of my first controls (SR1, WRF) returned
nothing, which was my wrong CCD recollection, not a query fault. The test-set path failed its first positive control (a SMILES typed
from memory, 400/empty) and passed only after using RCSB's own rifampicin SMILES (1SKX, graph-exact, strict and relaxed). The 0/20 stands
only with that control passing.

## Mechanism
Analogue-protein complexes are dominated by a few ligands (rifampicin, SR12813, hyperforin, warfarin, ibuprofen). The CYP3A4 crystal
ligands are drug candidates and probe compounds that were never crystallised in PXR or albumin. Identity is simply not available.

## What this does NOT refute
- **Similar-ligand** transfer (shared scaffold or MCS >= 6 heavy atoms): untested; it loses the exact atom map that made the burial
  profile comparable, so it needs its own pre-registration.
- **Pocket-similarity** transfer (ProBiS/SMAP superposition of PXR or HSA sites onto the CYP3A4 site): untested, and FINDING 030's
  4.5 A consensus width is a strong prior against any position-based version.
- The control, S2, was never reached, so nothing here says whether an analogue would beat an unrelated protein.

## Cost
Zero compute, zero downloads of structures, about 45 minutes. The correct outcome of a pre-registered pilot is sometimes S0.
