# OpenBind-0 (OB0) engine runner — CYP3A4 + HEM + ligand, Explorer

Bring-up for the engine bake-off (`docs/PREREG_engine_bakeoff.md`). Smoke-tested on G0J only;
no pilot ligand was run, scored or tuned on. Bulk state lives in `/scratch/shenoy.am/engines/openbind0`.

## What "Open-Bind-R0" is
No model, repo, checkpoint or page called "R0" exists in any primary source checked (OpenBind site,
`OpenBind-Consortium` GitHub org = `OpenBind-0-model-release-info`, `openbind-docking`, `EV-A71_2A_benchmark`;
`aqlaboratory/openfold-3` v0.5.0 release; the OpenBind-0 blog). The only match is **OpenBind-0 ("OB0")**:
"the first in a new series of fully open-source co-folding models built on OpenFold3".

* Weights: OpenFold3 **v0.5.0** release, "OpenBind Model Release". Checkpoint
  `openbind-2025-06-30-174k`, file `of3-ob-2025-06-30-174k.pt` (174,000 steps; training cutoff 2025-06-30).
  (The release notes body misprints the name as `2025-06-03`; docs, S3 key and the issue tracker all say `06-30`.)
* Download (documented route, no sign-in): `https://openfold3-data.s3.amazonaws.com/openfold3-parameters/of3-ob-2025-06-30-174k.pt`
  = 2,287,872,989 bytes, S3 Last-Modified 2026-07-24, sha256
  `bd43301c011d5f87580d3e8b548658869433e4488399feb03035ba248f8e29e4` (ours, `data/processed/engines/openbind0/ckpt.sha256`).
* Licence: **Apache-2.0** for code (LICENSE in openfold-3 v0.5.0 and in the release-info repo) and the OpenBind blog
  states "OB0 is fully open source under the Apache 2.0 licence". I found no separate weights licence file; the
  Apache-2.0 statement for the model is the blog's, not a LICENSE next to the .pt.
* Training data: blog says public PDB structures only (to 2025-06), "no OpenBind data"; it also says a subset of
  EV-A71 2A protease fragment data (public, pre-cutoff) is in the training set. The blog gives no preprint for OB0.
* The vanilla "OpenFold3" in the leaderboard (0.279) is the older preview-2 weights (`of3-p2-155k`, deprecated for
  >=0.5); OB0 is NOT those weights.
* Release-info benchmark (Zenodo 22037460, 462 systems; their numbers, not ours): mean per-sample success (lig RMSD<2 A and LDDT-PLI>0.8, all rows of `per_interface_breakdown.parquet`) 0.572 (OB0),
  0.572 (OB0 + steering); Boltz-2 0.611, Boltz-2x 0.618, AlphaFold3 0.607, OpenDDE 0.610, Protenix-v1 0.662. Issue #413 on openfold-3 reports a 6-9 point shortfall
  when reproducing the released OB0 numbers end to end.

## Install recipe (repeatable)
Login-node `pip`/`uv` installs of the torch stack hung or were SIGKILLed (and ~50 MB/min onto NFS), so the
environment is built in a CPU Slurm job on node-local `/tmp` and copied once. CPU nodes reach PyPI through the
cluster proxy; compute nodes have no other internet.

    mkdir -p /scratch/shenoy.am/engines/openbind0/{scripts,in,out,logs,cache,src,tmp}
    # copy env.sh, run_ob0.py, smoke_check.py, slurm/*.sbatch into .../scripts
    sbatch scripts/install_ob0.sbatch          # 12 min -> $OB0/site  (job 10929833)
    # weights + CCD (login node, plain curl is fine):
    curl -L -o $OB0/cache/of3-ob-2025-06-30-174k.pt https://openfold3-data.s3.amazonaws.com/openfold3-parameters/of3-ob-2025-06-30-174k.pt
    curl -L -o $OB0/cache/components.of3.bcif https://openfold3-data.s3.amazonaws.com/components.bcif
    cp $OB0/cache/components.of3.bcif $OB0/site/biotite/structure/info/components.bcif   # what setup_openfold does

Versions (full list `data/processed/engines/openbind0/pip_freeze.txt`): python 3.13.5 (module), torch 2.7.1+cu126,
numpy 2.5.3, rdkit 2025.9.6, biotite 1.7.1, pytorch-lightning 2.6.6, triton 3.3.1, posebusters 0.6.5, gemmi 0.7.5.
Code: `aqlaboratory/openfold-3` commit **fb82034182ca90a75e450f89326d7c36c633f5b5** (head of PR #395 branch
`feature/stereo-steering-framework`, version pinned `0.5.0.post1`), installed non-editable. That branch is v0.5.0 +
later main commits + the steering feature; it is NOT the v0.5.0 tag. The v0.5.0 tag is cloned at `src/openfold-3`
but not installed. Nothing writes to `$HOME`: `env.sh` redirects every cache, `OPENFOLD_CACHE=$OB0/cache`.

Run: `sbatch -p gpu-short --gres=gpu:a100:1 --export=ALL,LIGANDS=...json,NSAMP=5,SEEDS="42 43",STEER=off,OUTROOT=... scripts/run_ob0.sbatch`
(`slurm/run_ob0.sbatch`; submission was refused with `QOSMaxSubmitJobPerUserLimit` for a while because the user
account's other jobs fill the limit; retry in a loop). Do not put a space-containing `POST_CMD` in `--export`
(it broke in job 10930435; the post step failed, the inference was fine).

## Inputs and what the model can express
* Protein: `data/external/cyp_sequences.fasta` record `cyp3a4|P08684`, 503 aa, residue 442 = Cys (asserted).
  Same sequence as the first record of `data/reference/cyp3a4.a3m`, the Boltz-pool construct (full length, UniProt numbering).
* MSA: the staged 6,979-sequence a3m, file `in/msa_A/cfdb_hits.a3m` (`main_msa_file_paths` -> that directory). The
  filename `cfdb_hits` is in OpenFold3's default `aln_order`, cap 10,000,000 rows, so no MSA setting overrides.
  No server, no search, no templates (`--use-msa-server False --use-templates False`).
* Heme: CCD `HEM`, chain H. **Covalent bond Cys442 SG - Fe: NOT SUPPORTED.** v0.5.0 docs (`inference.md` section 1.4
  and 1.1) list "covalently bound ligands / cross-chain covalent bonds" as "coming soon"; the query schema has no
  bond field (only a `pocket_constraint`, which constrains a ligand to protein residues and is not a bond), and
  PR #395 does not add one. So the heme is an unbonded ligand in every OB0 run. Diagnostic from the smoke test:
  the unbonded model still put Fe-SG at 2.25-2.27 A, so it learned the proximal contact on its own.
* Ligand: SMILES, chain L; OpenFold3 names the residue `LIG0` (the project scorer treats any non-heme HET as the
  ligand; `build_submission.to_submission_pdb` renames it to `LIG`).
* Output cif: chain A protein, H heme, L ligand; protein numbering 1..503 (451 CA matched by number against 6DA8).

## Chemical steering
Does not exist in any release (v0.5.0, 0.4.5). It is **open PR #395** (issue #385), branch
`feature/stereo-steering-framework`; the OpenBind blog's "+steering" arm (joint accuracy+PoseBusters success 48% -> 61%)
used an internal version. In the pinned commit only one term is wired end to end: flat-bottom RDKit distance bounds
(`distance_bounds_potential`, weight 0.01, 20 gradient steps per denoising step); chirality / E-Z / planarity / VDW
terms are listed as follow-on work. Switch: run-level, off by default, `dataset_config_kwargs.steering.enabled: True|False`
in the runner yaml (`run_ob0.py --steering on|off`; query JSONs are identical). It applies to **every ligand in the
run including HEM**, and the pocket-refinement pass is unsteered. Verified live: the saved `experiment_config.json`
shows `steering.enabled=true`; coordinates changed slightly (Fe-SG 2.266 -> 2.273 A, G0J). Cost measured: none visible.

## Smoke test, G0J (not a pilot ligand), 2 diffusion samples, 1 seed (42), A100-SXM4-80GB
| | steering OFF (job 10930376) | steering ON (job 10930435) |
|---|---|---|
| batch wall (load + MSA featurise + 1 ligand) | 241.8 s (cold node) | 104.5 s |
| model forward, 2 samples (timing.json) | 90.9 s (cold: kernel warm-up) | 38.0 s => ~19 s/sample warm |
| peak GPU memory (nvidia-smi, whole device) | 9.46 GiB | 9.46 GiB |
Per-sample checks (`smoke_check.py`, job 10930597; JSONs in `data/processed/engines/openbind0/`):
ligand present, 36 heavy atoms, element formula == SMILES (all 4 samples); heme present; G0J coordinates the iron
through pyridine N (crystal Fe-N 2.40 A in `validation_ligands.csv`): model Fe-N 2.18-2.22 A, S-Fe-N 174.6-177.0 deg;
nearest ligand atom to Fe is that N in all samples. LDDT-PLI vs 6DA8 **0.431 / 0.448** (off), 0.432 / 0.448 (on);
BiSyRMSD 5.6-5.7 A: the iron is coordinated by the right donor but the rest of this 36-atom ligand is placed wrongly,
i.e. the CYP3A4 orientation-error signature. n=1, smoke only, says nothing about the engine.
**PoseBusters (dock config, same call as `submission_audit._pb_one`): all 4 samples FAIL exactly one of 22 checks,
`minimum_distance_to_protein`**, with 1-4 ligand atoms within 2.2 A of protein atoms (min 1.56-1.76 A). Under the
organisers' `POSEBUSTERS_MAX_FAILURES = 0` gate that would zero these poses; steering did not fix it. Do not read
a rate from 4 poses of one ligand, but compute M3 early in the pilot.

## Known limitations
1. No heme-Cys442 covalent bond (not expressible). Any OB0-vs-Boltz difference is confounded by this.
2. Steering = unmerged PR code, distance-bounds term only, applies to HEM too. Reproduction of OB0's steered numbers is not claimed.
3. Code is PR-branch HEAD, not the v0.5.0 tag; steering-OFF equivalence to v0.5.0 was not tested (config key absent => same path by design).
4. Seeds: one `seed` x `n_samples` diffusion samples per forward pass; samples within a pass share the trunk (FINDING 009 warns
   that diffusion samples vary little for other engines; use several seeds for pose diversity). Not measured here.
5. Environment is `PYTHONPATH=$OB0/site` over the cluster python module, not a venv; the shared 2-job user limit and
   `QOSMaxSubmitJobPerUserLimit` mean GPU jobs may wait for hours. ~19 s/sample warm on A100 => 28 ligands x 10 samples ~ 1.5 h of GPU plus load.
6. Leftovers I created and did not delete (login-node deletes of many small files hang): `$OB0/venv` (partial, from the failed uv attempt), `$OB0/wheelhouse`.
7. `smoke_check.py` needs a Slurm CPU job or compute node (login node SIGKILLs it silently).
