#!/usr/bin/env bash
# Standalone installer for ColabMDA Hybrid ML/MM (OpenMM-ML + MACE-Polar).
# Works on Google Colab T4 GPUs and local NVIDIA workstations (including RTX 5070).
# Creates a dedicated `mlip` conda environment without modifying `cmda`.
#
# Usage:
#   bash setup.sh
#   source ~/miniforge3/etc/profile.d/conda.sh && conda activate mlip
set -euo pipefail

unset PYTHONPATH

ENV_NAME="${MLIP_ENV_NAME:-mlip}"
MINIFORGE_DIR="${COLABMDA_CONDA_ROOT:-${MINIFORGE_DIR:-$HOME/miniforge3}}"
MISSING=()

for cmd in curl wget; do
  if ! command -v "$cmd" >/dev/null 2>&1; then
    MISSING+=("$cmd")
  fi
done

if (( ${#MISSING[@]} > 0 )); then
  echo "Missing required command(s): ${MISSING[*]}" >&2
  echo "Install them first: sudo apt-get install -y curl wget ca-certificates" >&2
  exit 1
fi

USE_CONDA_BASE=""
if [[ -x "${MINIFORGE_DIR}/bin/conda" && -w "${MINIFORGE_DIR}" ]]; then
  USE_CONDA_BASE="${MINIFORGE_DIR}"
elif command -v conda >/dev/null 2>&1; then
  CANDIDATE_BASE="$(conda info --base 2>/dev/null || true)"
  if [[ -n "${CANDIDATE_BASE}" && -w "${CANDIDATE_BASE}" && -f "${CANDIDATE_BASE}/etc/profile.d/conda.sh" ]]; then
    USE_CONDA_BASE="${CANDIDATE_BASE}"
  fi
fi

if [[ -z "${USE_CONDA_BASE}" ]]; then
  echo "[STEP 1/5] Installing Miniforge in ${MINIFORGE_DIR}..."
  MINIFORGE_SH="$(mktemp "${TMPDIR:-/tmp}/colabmda-mlip-miniforge-XXXXXX.sh")"
  wget -q "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh" \
    -O "${MINIFORGE_SH}"
  bash "${MINIFORGE_SH}" -b -p "${MINIFORGE_DIR}"
  rm -f "${MINIFORGE_SH}"
  USE_CONDA_BASE="${MINIFORGE_DIR}"
fi

# shellcheck disable=SC1091
source "${USE_CONDA_BASE}/etc/profile.d/conda.sh"

conda activate base
if ! command -v mamba >/dev/null 2>&1; then
  echo "[STEP 2/5] Installing mamba into base..."
  conda install -y -q -n base -c conda-forge mamba
else
  echo "[STEP 2/5] mamba already available."
fi

echo "[STEP 3/5] Creating Python 3.12 base environment '${ENV_NAME}'..."
if conda env list | awk '{print $1}' | grep -qx "${ENV_NAME}"; then
  mamba install -y -q -n "${ENV_NAME}" -c conda-forge python=3.12 pip
else
  mamba create -y -q -n "${ENV_NAME}" -c conda-forge python=3.12 pip
fi

echo "[STEP 4/5] Installing OpenMM, OpenMM-Torch, OpenMM-ML, and MACE wheels..."
conda activate "${ENV_NAME}"
python -m pip install --upgrade --quiet pip
python -m pip install --quiet \
  "openmm>=8.6" \
  "openmmtorch>=1.5" \
  "openmmml>=1.8" \
  "mace-torch>=0.3.14" \
  "graph-longrange>=0.4.0" \
  nvidia-cuda-nvrtc-cu12 \
  mdanalysis \
  matplotlib \
  pandas \
  scipy \
  numpy \
  colabmda

# Configure conda activate/deactivate hooks so Torch and OpenMM plugin libs load cleanly.
SITE_PACKAGES="$(python -c 'import sysconfig; print(sysconfig.get_paths()["purelib"])')"
mkdir -p "${CONDA_PREFIX}/etc/conda/activate.d" "${CONDA_PREFIX}/etc/conda/deactivate.d"

cat > "${CONDA_PREFIX}/etc/conda/activate.d/mlip_env.sh" <<EOF
export _MLIP_OLD_LD_LIBRARY_PATH="\${LD_LIBRARY_PATH:-}"
export LD_LIBRARY_PATH="${SITE_PACKAGES}/nvidia/cuda_nvrtc/lib:${SITE_PACKAGES}/torch/lib:${SITE_PACKAGES}/OpenMM.libs/lib:${SITE_PACKAGES}/OpenMM.libs/lib/plugins\${LD_LIBRARY_PATH:+:\${LD_LIBRARY_PATH}}"
unset PYTHONPATH
EOF

cat > "${CONDA_PREFIX}/etc/conda/deactivate.d/mlip_env.sh" <<'EOF'
if [[ -n "${_MLIP_OLD_LD_LIBRARY_PATH:-}" ]]; then
  export LD_LIBRARY_PATH="${_MLIP_OLD_LD_LIBRARY_PATH}"
else
  unset LD_LIBRARY_PATH
fi
unset _MLIP_OLD_LD_LIBRARY_PATH
EOF

if [[ -d "/content" ]]; then
  cat > "${CONDA_PREFIX}/etc/conda/activate.d/colab_prompt.sh" <<'EOF'
if [[ -n "${PS1:-}" ]]; then
  PS1="${CONDA_PROMPT_MODIFIER:-}"'\W\$ '
fi
EOF
fi

# shellcheck disable=SC1091
source "${CONDA_PREFIX}/etc/conda/activate.d/mlip_env.sh"

echo "[STEP 5/5] Running post-install health check..."
python - <<'PY'
import MDAnalysis as mda
import graph_longrange
import mace
import openmm
import openmmml
import openmmtorch
import torch

platforms = [
    openmm.Platform.getPlatform(i).getName()
    for i in range(openmm.Platform.getNumPlatforms())
]
pot = openmmml.MLPotential("mace-polar-1-small")
print(f"[HEALTH] OpenMM: {openmm.__version__} | platforms: {platforms}")
print(f"[HEALTH] Torch: {torch.__version__} | CUDA available: {torch.cuda.is_available()}")
print(f"[HEALTH] OpenMM-ML: {openmmml.__file__} | pot={type(pot).__name__}")
print(f"[HEALTH] OpenMM-Torch: {openmmtorch.__file__}")
print(f"[HEALTH] MACE: {mace.__version__} | MDAnalysis: {mda.__version__}")
PY

echo "=============================================================================="
echo " [OK] ColabMDA MLIP environment installed: ${ENV_NAME}"
echo " Activate with:"
echo "   source ${USE_CONDA_BASE}/etc/profile.d/conda.sh && conda activate ${ENV_NAME}"
echo "=============================================================================="
