# CYP3A4 dynamics: exactly what was run, and the heme parameter provenance

## Heme parameters: NOT Shahrokh et al. 2012. This is a labelled fallback.

* The requested set is Shahrokh, Orendt, Yost, Cheatham, *J Comput Chem* 33:119-133 (2012), doi 10.1002/jcc.21922
  (PMC3242737, page opened). Its HEM/CYP mol2 files with RESP charges are only in the paper's Supporting Information
  (`NIHMS316516-supplement-Supplementary_Data.doc`). From Explorer that file is served behind a browser proof-of-work
  bot challenge (an HTML "Preparing to download" page, not the document); Europe PMC reports the article is not
  open-access for supplementary files; the Bryce AMBER parameter database (amber.manchester.ac.uk) does not host it.
  I did not script around the challenge. **No Shahrokh parameter was used and none was typed in from memory.**
* What was used instead: the **Giammona / Case / Bayly all-atom heme** from the AMBER Parameter Database,
  fetched on the Explorer login node on 2026-10-07:
  `http://amber.manchester.ac.uk/cof/heme_all.in` (PREP, residue HEM, "Yves names, Bayly-modified") and
  `http://amber.manchester.ac.uk/cof/frcmod.hemall`. The page `heme_all_inf.html` (opened) credits D. Giammona,
  D. Case, C. Bayly, reference "Giammona, DA, PhD thesis, UC Davis (1984)" (thesis not opened), and states the iron
  parameters "are appropriate for a six-coordinate (ligand bound) hemoglobin/myoglobin".
  The 6 prose lines before `MASS` in the frcmod were deleted (LEaP parsed them as keywords); no number was changed.
* Consequences, all real:
  1. The set describes a His/ligand-coordinated globin heme b. The partial charges sum to about -2.0 (Fe(II) heme with two
     propionates). With the ff14SB thiolate Cys442 (CYM, -1) the Fe/heme/Cys unit is one electron richer than the ferric
     thiolate resting state that Shahrokh parameterised. The extra charge is absorbed by the counter-ion count
     (the solute carries net +3 before ions; 46 Na+ / 49 Cl- were added, 0.15 M). Nothing was re-fitted.
  2. The set has **no Fe-S(Cys442) term**. Coordination is held by **harmonic restraints I chose**, at the 1TQN geometry:
     Fe-SG 100 kcal/mol/A^2 at r0 = 2.354 A; four N(pyrrole)-Fe-SG angles 50 kcal/mol/rad^2 at 97.3/90.9/89.6/95.4 deg.
     Observed in MD: Fe-SG 2.440 +/- 0.047 A (all 3 replicas, 100 ns each).
  3. So heme-adjacent electrostatics and the Fe-S bond are NOT validated. The side-chain and loop dynamics reported
     here are 10-25 A from the iron except Ser119/Phe304, which contact the heme-ligand region: treat those two with extra suspicion.

## System and protocol
* Start: RCSB 1TQN (apo CYP3A4, chain A, altloc A), protein 28-499 minus the unresolved 282-285 (two chains,
  **not modelled across the gap**; termini are standard zwitterionic ends), HEM, no waters/ligands. His -> HIE (ff14SB default; no pKa calculation).
* AmberTools/AMBER 24 module on Explorer: tleap, ff14SB, TIP3P, truncated octahedron 12 A, 16,804 waters, 0.15 M NaCl,
  58,198 atoms. Hydrogen mass repartitioning (3.024 amu, my own plain-python `hmr.py`, because AMBER's bundled parmed fails under numpy 2).
* pmemd.cuda (AMBER 24). Minimise 6000 steps (10 kcal/mol/A^2 on heavy atoms) -> 100 ps NVT heat 10->300 K ->
  1.0 ns NPT with restraints 10/2/0.5/0.1 kcal/mol/A^2 (2 fs) -> production 4 fs, Langevin gamma 1/ps, MC barostat, 9 A cutoff,
  frames every 20 ps (solute only). Different `ig` seeds and independent equilibrations per replica; same start structure.
* Heme/Cys restraints active throughout (above).

## Things that went wrong (kept, because they affect the numbers)
* Home-directory quota killed the first conda build (job 10895356); rebuilt venv+fpocket with HOME and every cache under /scratch.
* `gpu` partition could not take my jobs: the user's QOS submit limit (8) is saturated by other projects' pending jobs.
  `gyorilab` was accepted but estimated start was 2.5-3.5 days. I ran on `sharing` (1 h limit, 2 running jobs per user),
  as self-resubmitting 44-minute-guarded chains of the resumable `run_rep.sh` (5 ns segments).
* **Periodic-image bug (found and fixed at 35 ns of rep2).** pmemd wraps per molecule; the heme is a separate molecule, so
  restart `seg_006.rst7` of rep2 had the heme one lattice vector away (Fe-SG 92.75 A) and the AMBER distance restraint (not minimum-image)
  made the restart explode (3 failed jobs, `illegal memory access`, vmax 37 at step 0). Fixed by re-imaging the heme in the restart
  (`fix_image.py`) before each segment and `iwrap=0` afterwards. Segments before that used `iwrap=1`; analysis re-unwraps the solute residue by residue.
  Across all fixed restarts (rep1 11, rep2 13, rep3 8 checks) the heme was found displaced exactly once (rep2 seg_006); rep1/rep3 earlier restarts ran without error, so they were not displaced. The 5-ns segments are continuous otherwise.
* rep1 segment 0 ran on a Quadro RTX 8000 and a later partial segment on an RTX A5000 (cancelled, partial segment discarded); everything else on A100.
* My first chi-angle metric (the pre-registered one) is nearly vacuous for residues with many holo chains; a 15-ns smoke test of rep2
  showed this before the full runs were analysed. I kept the pre-registered numbers and added null-calibrated ones, labelled POST-HOC.
* An mdtraj `image_molecules` call left some rep2 frames with residues in another image (RMSD 23 A, RMSF correlation -0.08); replaced by residue-chain unwrapping, then everything re-run.

## Jobs
Build 10907882 (+ hmr 10907980). Stage 1 10908471 -> 10908532 -> 10910079 (final). MD (sharing partition chains):
rep1 jobs 10908910, 10909066, 10910963, 10911994, 10912348, 10913515, 10913988;
rep2 jobs 10908977, 10910048 (failed at seg 7), 10911283 (fail), 10911879 (fail), 10911997, 10912722, 10913582, 10914510;
rep3 jobs 10908978, 10910095, 10911868, 10912264, 10912909. Each replica: 100.0 ns production after 1.1 ns equilibration (20 x 5 ns segments).
Final analysis (fpocket every 200 ps after 2 ns, 490 frames per replica): 10915533/4/5 (per replica) + 10915536 (aggregate); F/G-state analysis 10916323.
