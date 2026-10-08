# Source this before ANY install or run. Keeps every cache off the over-quota $HOME.
export OB0=/scratch/shenoy.am/engines/openbind0
export XDG_CACHE_HOME=$OB0/xdg
export PIP_CACHE_DIR=$OB0/pipcache
export UV_CACHE_DIR=$OB0/uvcache
export CONDA_PKGS_DIRS=$OB0/condapkgs
export TMPDIR=$OB0/tmp
export HF_HOME=$OB0/hf
export TORCH_HOME=$OB0/torch
export OPENFOLD_CACHE=$OB0/cache          # OF3 weights + CCD live here (not ~/.openfold3)
export UV_PYTHON_INSTALL_DIR=$OB0/uvpython
export UV_TOOL_DIR=$OB0/uvtools
export TRITON_CACHE_DIR=$OB0/tmp/triton
export TORCH_EXTENSIONS_DIR=$OB0/tmp/torch_ext
export MPLCONFIGDIR=$OB0/tmp/mpl
export WANDB_MODE=disabled
export WANDB_DIR=$OB0/tmp
export WANDB_CACHE_DIR=$OB0/tmp
export WANDB_CONFIG_DIR=$OB0/tmp
export PYTHONNOUSERSITE=1
export UV_LINK_MODE=copy
mkdir -p $TMPDIR $TRITON_CACHE_DIR $TORCH_EXTENSIONS_DIR $MPLCONFIGDIR
