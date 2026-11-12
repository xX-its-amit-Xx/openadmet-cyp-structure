# STATE (read first after any compaction) - updated 2026-11-12

## What exists
- OpenADMET CYP3A4 structure-prediction track (repo `github.com/xX-its-amit-Xx/openadmet-cyp-structure`, public). Final scoring was 2026-11-03.
- Shipped entry: `submissions/03_drop_pbfilter.zip` (md5 46e416e1...), alias `450nm`, LDDT-PLI 0.4326 +- 0.0488, rank 23/59. No replacement earned. Do not resubmit.
- Docs: `docs/README.md` (index), `docs/FINAL_REPORT_structure_track.md`, `docs/PREREG_*.md`, `docs/FINDING_056` (post-mortem), `FINDING_057` (cross-challenge atlas), `docs/PROPOSAL_dynamics_data_for_flexible_pockets.md`.
- Code: `src/cypstruct/`, `scripts/{postmortem,atlas,viz,engines/mol1,ops}`. Small tables in `data/processed/{postmortem,atlas}`.

## Data paths (nothing large in the repo)
- Truth structures (not in repo): `D:\cyp_scratch\cyp_truth`; pool `D:\cyp_scratch\pm\pool_drop`; atlas cache `D:\cyp_scratch\atlas`.
- Dashboard (not deployed): `D:/cyp_scratch/dashboard_pm/postmortem.html` (54.5 MB). Generator `scripts/viz/build_postmortem.py`; deploy `scripts/viz/deploy_dashboard.sh` (Cloudflare, only on Amit's say).
- Explorer: `/scratch/shenoy.am/engines/mol1` (Mol-1 pilot outputs). D: is nearly full; use `C:\Temp\<project>` for scratch.

## Run / verify / deploy
- Selector: `cypstruct.xengine.select()`. Scorer: `cypstruct.pose` (lddt_pli, bisy_rmsd). Post-mortem tables: `scripts/postmortem/pm_*.py`.
- Secret scan before ANY push: `D:/cyp_scratch/gittmp/histscan.py` and `secscan2.py` (validated). No scanner hook yet.
- Explorer check: `explorer-status` (Git Bash). Key-only SSH, `ssh explorer`.

## Running now
- Nothing of ours on Explorer/Modal/Colab. Jobs seen under `shenoy.am` (mol1-chal, r56_newdom_f3) belong to sibling sessions; do not touch. Do not start a second `chal_feeder.sh`.

## Git: pushed vs local
- Pushed through merge `5b4847a` (2026-11-03). About 10 local commits are NOT pushed (prereg amendments 1-3, FINDING 056/057, proposal, dashboard generator, atlas). Push only with Amit's say after the secret scan. Remote had 2 Devin commits; merge, never force-push.
- Working tree has unrelated modified/deleted files (t5_bakeoff poses, jobs.json); do not `git add -A`.

## Key results (details in docs)
- Loss is ~86% generation (orientation / pocket exclusion); selection small and worked. No scoring-term change helps. Public priors unusable.
- Bake-off: AF3 blocked; OpenDDE, Protenix-v2, BioEmu 2, Mol-1 not BETTER. Mol-1 pilot is a COMPLEMENT, unseen n=6 unconfirmed, weights licence unstated.
- Atlas: only shared hard-residue pattern is truth B-factor; only safe cross-challenge filter is PoseBusters.

## Open decisions for Amit
1. Open the dashboard and confirm the 3D viewers work; deploy to Cloudflare?
2. Push the ~10 local commits (after secret scan)?
3. Check the portal: is alias `450nm` on the final board (not among the 38 entrants we saw)?
4. Fine-tuning learning curve (BioEmu 2 / Boltz-2 on PXR/CYP3A4): needs prereg, Modal CLI + budget check, explicit go. Est. $40-110, or public Explorer partitions.
5. Mol-1 87-ligand extension (~17 GPU-h A100): needs prereg + fair-use slot; Molence licence answer (contact@molence.com) before any submission use.
6. Which sibling outputs (Zika, Sepiq, antibody) may the atlas read?
7. OneDrive offload of the repo: copy is safe, move waits on Amit.

## Open harness items (not built)
- `scripts/ops/` pre-push secret-scan hook; a STATE-refresh habit at each stopping point.
