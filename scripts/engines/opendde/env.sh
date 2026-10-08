# Source me (login node and inside every sbatch). Everything lives under /scratch; HOME is over quota.
export ODDE=/scratch/shenoy.am/engines/opendde
export XDG_CACHE_HOME=$ODDE/cache/xdg
export PIP_CACHE_DIR=$ODDE/cache/pip
export UV_CACHE_DIR=$ODDE/cache/uv
export UV_PYTHON_INSTALL_DIR=$ODDE/uvpython
export CONDA_PKGS_DIRS=$ODDE/cache/conda
export TMPDIR=$ODDE/tmp
export HF_HOME=$ODDE/hf
export TORCH_HOME=$ODDE/torch
export APPTAINER_CACHEDIR=$ODDE/cache/apptainer
export APPTAINER_TMPDIR=$ODDE/tmp
export OPENDDE_ROOT_DIR=$ODDE/data
export PYTHONNOUSERSITE=1
# Triton writes ~/.triton by default -> "Disk quota exceeded" (job 10929216). Redirect every kernel/JIT cache.
export TRITON_CACHE_DIR=$ODDE/cache/triton
export CUDA_CACHE_PATH=$ODDE/cache/cuda
export TORCHINDUCTOR_CACHE_DIR=$ODDE/cache/inductor
export NUMBA_CACHE_DIR=$ODDE/cache/numba
export MPLCONFIGDIR=$ODDE/cache/mpl
export PATH=$HOME/.local/bin:$PATH
mkdir -p "$TRITON_CACHE_DIR" "$CUDA_CACHE_PATH" "$TORCHINDUCTOR_CACHE_DIR" "$NUMBA_CACHE_DIR" "$MPLCONFIGDIR" "$XDG_CACHE_HOME" "$PIP_CACHE_DIR" "$UV_CACHE_DIR" "$UV_PYTHON_INSTALL_DIR" "$CONDA_PKGS_DIRS" "$TMPDIR" "$HF_HOME" "$TORCH_HOME" "$APPTAINER_CACHEDIR" "$OPENDDE_ROOT_DIR/checkpoint"
