# Source me (login node and inside every sbatch). Everything lives under /scratch; HOME is over quota.
export M1=/scratch/shenoy.am/engines/mol1
export XDG_CACHE_HOME=$M1/cache/xdg
export PIP_CACHE_DIR=$M1/cache/pip
export UV_CACHE_DIR=$M1/cache/uv
export TMPDIR=$M1/tmp
export HF_HOME=$M1/hf
export TORCH_HOME=$M1/torch
export PYTHONNOUSERSITE=1
export TRITON_CACHE_DIR=$M1/cache/triton
export TORCH_EXTENSIONS_DIR=$M1/cache/torch_ext
export CUDA_CACHE_PATH=$M1/cache/cuda
export MPLCONFIGDIR=$M1/cache/mpl
export NUMBA_CACHE_DIR=$M1/cache/numba
export MOL_ROOT_DIR=$M1/data
mkdir -p "$TRITON_CACHE_DIR" "$TORCH_EXTENSIONS_DIR" "$CUDA_CACHE_PATH" "$MPLCONFIGDIR" "$NUMBA_CACHE_DIR" "$XDG_CACHE_HOME" "$PIP_CACHE_DIR" "$UV_CACHE_DIR" "$TMPDIR" "$HF_HOME" "$TORCH_HOME" "$MOL_ROOT_DIR/checkpoint" "$M1/work"
