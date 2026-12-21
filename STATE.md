# STATE (read first after any compaction) - updated 2026-12-21

## What exists
- OpenADMET CYP3A4 structure-prediction track (repo `github.com/xX-its-amit-Xx/openadmet-cyp-structure`, public). Final scoring was 2026-11-03.
- Shipped entry: `submissions/03_drop_pbfilter.zip` (md5 46e416e1...), alias `450nm`, LDDT-PLI 0.4326 +- 0.0488, rank 23/59. No replacement earned. Do not resubmit.
- Docs: `docs/README.md` (index), `docs/FINAL_REPORT_structure_track.md`, `docs/PREREG_*.md`, `docs/FINDING_056` (post-mortem), `FINDING_057` (cross-challenge atlas), `docs/PROPOSAL_dynamics_data_for_flexible_pockets.md`.
- Code: `src/cypstruct/`, `scripts/{postmortem,atlas,viz,engines/mol1,ops}`. Small tables in `data/processed/{postmortem,atlas}`.

## OFFLOAD (2026-12-08, owner yes given)
- Keep-set copied and verified (files+bytes equal) to `C:\Temp\cyp_structure\{pm,gittmp,cyp_truth}`. `posthoc_cyp.py` now reads `C:/Temp/cyp_structure/pm/pool_scores.csv`. Scanners now at `C:\Temp\cyp_structure\gittmp\{histscan,secscan2}.py` (older paths below are stale).
- Second copy of all D:\cyp_scratch: Explorer `/scratch/shenoy.am/cyp_offload` (master, log `C:\Temp\master-offload\cyp-to-explorer.log`, must end VERIFIED). Explorer scratch PURGES. OneDrive copy of 2026-11-12 (`onedrive:rclone-offload/cyp-structure/`) is size-verified only.
- DONE 2026-12-09: Explorer copy VERIFIED (32136 files, 16034833321 bytes, /scratch/shenoy.am/cyp_offload/cyp_scratch); deleted rest of D:\cyp_scratch EXCEPT bioemu2_A5 (4.84 GB), odde_pilot (4.13), mol1_out (0.11): those (9.1 GB, still on D:) wait for a file-level OneDrive check, then delete. Freed 5.3 GB. Reload any other folder: copy from `/scratch/shenoy.am/cyp_offload/cyp_scratch/<folder>` to `C:\Temp\cyp_structure\<folder>` (Explorer scratch purges unread files: second copy, not archive).
- Reload one line: `ssh explorer` then rclone/scp `/scratch/shenoy.am/cyp_offload/<folder>` to `C:\Temp\cyp_structure\<folder>`; never back to D:.

## Data paths (nothing large in the repo)
- Truth structures (not in repo): `D:\cyp_scratch\cyp_truth`; pool `D:\cyp_scratch\pm\pool_drop`; atlas cache `D:\cyp_scratch\atlas`.
- Dashboard (not deployed): `D:/cyp_scratch/dashboard_pm/postmortem.html` (54.5 MB). Generator `scripts/viz/build_postmortem.py`; deploy `scripts/viz/deploy_dashboard.sh` (Cloudflare, only on Amit's say).
- Explorer: `/scratch/shenoy.am/engines/mol1` (Mol-1 pilot outputs). D: is nearly full; use `C:\Temp\<project>` for scratch.

## Run / verify / deploy
- Selector: `cypstruct.xengine.select()`. Scorer: `cypstruct.pose` (lddt_pli, bisy_rmsd). Post-mortem tables: `scripts/postmortem/pm_*.py`.
- Secret scan before ANY push: `D:/cyp_scratch/gittmp/histscan.py` and `secscan2.py` (validated). No scanner hook yet.
- Explorer check: `explorer-status` (Git Bash). Key-only SSH, `ssh explorer`.

## Running now
- 2026-12-21: Mol-1 job 12632488 COMPLETED (200 poses); scored: tied within noise (see docs/PREREG_posthoc_engines_test20.md results). OpenDDE job 12761589 `cyp-odde-test20` queued (gpu, 1 A100), out `/scratch/shenoy.am/engines/opendde/out_test20`. Next: copy out, score with `scripts/postmortem/pm_mol1.py`-style script, apply the frozen rule.
- Nothing of ours on Explorer/Modal/Colab. Jobs seen under `shenoy.am` (mol1-chal, r56_newdom_f3) belong to sibling sessions; do not touch. Do not start a second `chal_feeder.sh`.

## Git: pushed vs local
- Pushed through `600d06b` (push of later commits authorised 2026-12-21 with secret scans). Private git-ignored: BRAIN.md, POSTHOC-CYP.md, ARCHITECTURE-PICKER.md, PROMPTS.md. Run the secret scan before any push; merge, never force-push. `BRAIN.md` is private and git-ignored.
- Working tree has unrelated modified/deleted files (t5_bakeoff poses, jobs.json); do not `git add -A`.

## Key results (details in docs)
- Loss is ~86% generation (orientation / pocket exclusion); selection small and worked. No scoring-term change helps. Public priors unusable.
- Bake-off: AF3 blocked; OpenDDE, Protenix-v2, BioEmu 2, Mol-1 not BETTER. Mol-1 pilot is a COMPLEMENT, unseen n=6 unconfirmed, weights licence unstated.
- Atlas: only shared hard-residue pattern is truth B-factor; only safe cross-challenge filter is PoseBusters.

## Open decisions for Amit
0. Mol-1 and OpenDDE on the 20 test ligands: approved and running (post-hoc, descriptive). BioEmu-2 repair needs its own prereg.
1. Open the dashboard and confirm the 3D viewers work; deploy to Cloudflare?
2. Free ~15 GB on D: by deleting `D:\cyp_scratch` (copy verified by size on OneDrive)?
3. Check the portal: is alias `450nm` on the final board (not among the 38 entrants we saw)?
4. Fine-tuning learning curve (BioEmu 2 / Boltz-2 on PXR/CYP3A4): needs prereg, Modal CLI + budget check, explicit go. Est. $40-110, or public Explorer partitions.
5. Mol-1 87-ligand extension (~17 GPU-h A100): needs prereg + fair-use slot; Licence: Amit said 2026-11-12 it is fine (no more chasing).
6. Which sibling outputs (Zika, Sepiq, antibody) may the atlas read?
7. OneDrive copy done (repo 3.0 GiB, scratch 14.9 GiB); live repo stays on D:.

## Open harness items (not built)
- `scripts/ops/` pre-push secret-scan hook; a STATE-refresh habit at each stopping point.
- Next wrap: port site/ (deck, present, pitch, dashboard) onto C:\Temp\dashboard-kit and run its CHECKLIST (see site/CHANGELOG.md).
