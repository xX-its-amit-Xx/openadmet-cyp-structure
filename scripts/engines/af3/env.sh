# source this in every shell/sbatch. Everything lives under /scratch/shenoy.am/engines/af3 (HOME is over quota).
export AF3_ROOT=/scratch/shenoy.am/engines/af3
export XDG_CACHE_HOME=/scratch/shenoy.am/engines/af3/cache PIP_CACHE_DIR=/scratch/shenoy.am/engines/af3/pipcache UV_CACHE_DIR=/scratch/shenoy.am/engines/af3/cache/uv CONDA_PKGS_DIRS=/scratch/shenoy.am/engines/af3/cache/conda TMPDIR=/scratch/shenoy.am/engines/af3/tmp
export CONDA_ENVS_PATH=/scratch/shenoy.am/engines/af3/envs
export HF_HOME=/scratch/shenoy.am/engines/af3/cache/hf JAX_COMPILATION_CACHE_DIR=/scratch/shenoy.am/engines/af3/cache/jax
export PYTHONNOUSERSITE=1
export HOME=/scratch/shenoy.am/engines/af3/home CONDA_REGISTER_ENVS=false
