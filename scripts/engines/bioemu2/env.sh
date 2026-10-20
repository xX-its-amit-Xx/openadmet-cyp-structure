# Source me (login node and inside every sbatch). Everything under /scratch; HOME is over quota.
export BE=/scratch/shenoy.am/engines/bioemu2
export XDG_CACHE_HOME=$BE/cache/xdg
export PIP_CACHE_DIR=$BE/cache/pip
export UV_CACHE_DIR=$BE/cache/uv
export TMPDIR=$BE/tmp
export HF_HOME=$BE/hf
export TORCH_HOME=$BE/torch
export PYTHONNOUSERSITE=1
export TRITON_CACHE_DIR=$BE/cache/triton
export CUDA_CACHE_PATH=$BE/cache/cuda
export TORCHINDUCTOR_CACHE_DIR=$BE/cache/inductor
export NUMBA_CACHE_DIR=$BE/cache/numba
export MPLCONFIGDIR=$BE/cache/mpl
export BIOEMU2_MSA_CACHE=$BE/cache/msa
mkdir -p "$TRITON_CACHE_DIR" "$CUDA_CACHE_PATH" "$TORCHINDUCTOR_CACHE_DIR" "$NUMBA_CACHE_DIR" "$MPLCONFIGDIR" "$XDG_CACHE_HOME" "$PIP_CACHE_DIR" "$UV_CACHE_DIR" "$TMPDIR" "$HF_HOME" "$TORCH_HOME" "$BIOEMU2_MSA_CACHE"
