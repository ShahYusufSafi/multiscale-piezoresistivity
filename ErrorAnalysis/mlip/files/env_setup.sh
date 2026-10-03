#!/bin/bash
# Environment setup for MACE fine-tuning on VSC-5 A100 nodes.
# Run once, on a LOGIN node. Takes ~20 min.
#
# Two VSC-5 specifics:
#   * env lives on $DATA, not $HOME  -> conda creates tens of thousands of small
#     files; $HOME is only 100 GB and inode pressure is how people wedge it.
#   * torch is pinned to the cu118 wheels to match the cuda/11.8.0 module.
set -euo pipefail

ENV_PREFIX="${DATA}/envs/mace-si"

# ---- modules (classic environment-modules, NOT Lmod: no `ml`, no `module spider`)
module purge
module load miniconda3/24.1.2
module load cuda/11.8.0

# `module load miniconda3` does not always initialise the shell function.
# shellcheck disable=SC1091
source "$(dirname "$(dirname "$(which conda)")")/etc/profile.d/conda.sh"

# ---- keep every conda/pip cache off $HOME
export CONDA_PKGS_DIRS="${DATA}/.conda_pkgs"
export PIP_CACHE_DIR="${DATA}/.pip_cache"
mkdir -p "$CONDA_PKGS_DIRS" "$PIP_CACHE_DIR"

if [ ! -d "$ENV_PREFIX" ]; then
    conda create -y -p "$ENV_PREFIX" python=3.11
fi
conda activate "$ENV_PREFIX"

# ---- torch matched to CUDA 11.8. Do not let pip resolve this on its own.
pip install --index-url https://download.pytorch.org/whl/cu118 \
    "torch==2.4.1+cu118"

# ---- MACE + the analysis stack
pip install "mace-torch>=0.3.13" ase phonopy numpy scipy matplotlib pyyaml h5py

# ---- verify on the login node (CPU only: login nodes have no GPU)
python - <<'PY'
import torch, mace, ase, phonopy
print("torch      :", torch.__version__)
print("cuda build :", torch.version.cuda)
print("mace       :", mace.__version__)
print("ase        :", ase.__version__)
print("phonopy    :", phonopy.__version__)
print("\nCUDA not visible here -- that is expected on a login node.")
print("GPU visibility is checked inside train.slrm.")
PY

cat <<EOF

Environment ready at: $ENV_PREFIX

Activate later with:
    module purge && module load miniconda3/24.1.2 cuda/11.8.0
    source \$(dirname \$(dirname \$(which conda)))/etc/profile.d/conda.sh
    conda activate $ENV_PREFIX
EOF
