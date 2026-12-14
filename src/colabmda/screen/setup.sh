#!/usr/bin/env bash
# Rootless installer for ColabMDA Small-Molecule Virtual Screening.
# Works on Google Colab T4, local Linux/WSL2 workstations, and non-root HPC clusters.
# Never invokes sudo, never mutates a read-only system Conda base, and creates an
# isolated `screen` conda environment without modifying `cmda`.
#
# Usage:
#   bash setup.sh
#   WITH_GNINA=1 bash setup.sh              # Also install optional GNINA CNN rescoring
#   SCREEN_ENV_NAME=cmda bash setup.sh      # Install into an existing env instead
#   source ~/miniforge3/etc/profile.d/conda.sh && conda activate screen
set -euo pipefail

unset PYTHONPATH

REPO="${COLABMDA_REPO:-paulshamrat/ColabMDA}"
ENV_NAME="${SCREEN_ENV_NAME:-screen}"
MINIFORGE_DIR="${COLABMDA_CONDA_ROOT:-${MINIFORGE_DIR:-$HOME/miniforge3}}"
GNINA_VERSION="${GNINA_VERSION:-1.3.2}"
GNINA_URL="https://github.com/gnina/gnina/releases/download/v${GNINA_VERSION}/gnina.${GNINA_VERSION}"
WITH_GNINA="${WITH_GNINA:-0}"

MISSING=()
for cmd in curl wget; do
  if ! command -v "$cmd" >/dev/null 2>&1; then
    MISSING+=("$cmd")
  fi
done
if (( ${#MISSING[@]} > 0 )); then
  printf '[ERROR] Missing required command(s): %s\n' "${MISSING[*]}" >&2
  printf 'Install them first (or load a system module providing curl and wget).\n' >&2
  exit 1
fi

IS_COLAB=0
IS_HPC=0
if [[ -d "/content" ]]; then
  IS_COLAB=1
  TARGET_ENV="Google Colab (Cloud GPU)"
elif [[ -n "${SLURM_CLUSTER_NAME:-}" || -n "${SLURM_JOB_ID:-}" || -n "${PBS_JOBID:-}" ]] || \
     (command -v sbatch >/dev/null 2>&1 && [[ -z "${DISPLAY:-}" ]]); then
  IS_HPC=1
  TARGET_ENV="HPC Cluster (Headless Linux)"
else
  TARGET_ENV="Local Workstation / Linux"
fi

HAS_GPU=0
if command -v nvidia-smi >/dev/null 2>&1; then
  HAS_GPU=1
fi
WITH_UNIDOCK="${WITH_UNIDOCK:-${HAS_GPU}}"

TMP_DIR="$(mktemp -d "${TMPDIR:-/tmp}/colabmda-screen-XXXXXX")"
trap 'rm -rf "${TMP_DIR}"' EXIT

echo "=============================================================================="
echo " ColabMDA Virtual Screening Rootless Setup"
echo " Target Platform:    ${TARGET_ENV}"
echo " Environment Name:   ${ENV_NAME}"
echo " Uni-Dock GPU:       ${WITH_UNIDOCK} (GPU detected: ${HAS_GPU})"
echo " Optional GNINA:     ${WITH_GNINA}"
echo "=============================================================================="

# ------------------------------------------------------------------------------
# 1. User-owned Miniforge (never write to a read-only system Conda base)
# ------------------------------------------------------------------------------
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
  echo "[STEP 1/5] Installing user-space Miniforge in ${MINIFORGE_DIR}..."
  wget -q "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh" \
    -O "${TMP_DIR}/miniforge.sh"
  bash "${TMP_DIR}/miniforge.sh" -b -p "${MINIFORGE_DIR}"
  USE_CONDA_BASE="${MINIFORGE_DIR}"
else
  echo "[STEP 1/5] Using writable Conda base at ${USE_CONDA_BASE}."
fi

# shellcheck source=/dev/null
source "${USE_CONDA_BASE}/etc/profile.d/conda.sh"
conda activate base

if ! command -v mamba >/dev/null 2>&1; then
  echo "[STEP 2/5] Installing mamba into writable base..."
  conda install -y -q -n base -c conda-forge mamba
else
  echo "[STEP 2/5] mamba already available."
fi

# ------------------------------------------------------------------------------
# 2. Core Screening Environment (RDKit + Uni-Dock + Scientific Stack)
# ------------------------------------------------------------------------------
echo "[STEP 3/5] Provisioning Python 3.12 screening environment '${ENV_NAME}'..."
CONDA_PKGS=(python=3.12 rdkit numpy pandas matplotlib scipy pip)
if [[ "${WITH_UNIDOCK}" == "1" ]]; then
  CONDA_PKGS+=("unidock>=1.2")
fi

if conda env list | awk '{print $1}' | grep -qx "${ENV_NAME}"; then
  mamba install -y -q -n "${ENV_NAME}" -c conda-forge "${CONDA_PKGS[@]}"
else
  mamba create -y -q -n "${ENV_NAME}" -c conda-forge "${CONDA_PKGS[@]}"
fi

conda activate "${ENV_NAME}"

# ------------------------------------------------------------------------------
# 3. Python Packages (Meeko + ColabMDA from PyPI with Git fallback)
# ------------------------------------------------------------------------------
echo "[STEP 4/5] Installing Meeko and ColabMDA..."
python -m pip install --upgrade --quiet pip
python -m pip install --quiet meeko

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd 2>/dev/null || true)"
REPO_DIR="$(cd "${SCRIPT_DIR}/../../.." && pwd 2>/dev/null || true)"
if [[ -n "${COLABMDA_SOURCE:-}" && -f "${COLABMDA_SOURCE}/pyproject.toml" ]]; then
  python -m pip install --quiet --no-deps "${COLABMDA_SOURCE}"
elif [[ -n "${REPO_DIR}" && -f "${REPO_DIR}/pyproject.toml" ]]; then
  python -m pip install --quiet --no-deps -e "${REPO_DIR}"
else
  if ! python -m pip install --quiet --no-deps colabmda; then
    python -m pip install --quiet --no-deps "git+https://github.com/${REPO}.git@main"
  fi
fi

# Optional rootless GNINA binary + user-space CUDA 12 runtime wheels
mkdir -p "${CONDA_PREFIX}/etc/conda/activate.d" "${CONDA_PREFIX}/etc/conda/deactivate.d"
if [[ "${WITH_GNINA}" == "1" ]]; then
  echo "[INFO] Installing optional GNINA v${GNINA_VERSION} + user-space CUDA 12 runtime..."
  python -m pip install --quiet \
    nvidia-cuda-runtime-cu12 \
    nvidia-cublas-cu12 \
    nvidia-cuda-nvtx-cu12 \
    nvidia-cudnn-cu12
  curl -fsSL -o "${TMP_DIR}/gnina" "${GNINA_URL}"
  chmod 0755 "${TMP_DIR}/gnina"
  mv "${TMP_DIR}/gnina" "${CONDA_PREFIX}/bin/gnina"

  SITE_PACKAGES="$(python -c 'import sysconfig; print(sysconfig.get_paths()["purelib"])')"
  cat > "${CONDA_PREFIX}/etc/conda/activate.d/screen_env.sh" <<EOF
export _SCREEN_OLD_LD_LIBRARY_PATH="\${LD_LIBRARY_PATH:-}"
export LD_LIBRARY_PATH="${CONDA_PREFIX}/lib:${SITE_PACKAGES}/nvidia/cuda_runtime/lib:${SITE_PACKAGES}/nvidia/cublas/lib:${SITE_PACKAGES}/nvidia/cuda_nvtx/lib:${SITE_PACKAGES}/nvidia/cudnn/lib\${LD_LIBRARY_PATH:+:\${LD_LIBRARY_PATH}}"
unset PYTHONPATH
EOF
  cat > "${CONDA_PREFIX}/etc/conda/deactivate.d/screen_env.sh" <<'EOF'
if [[ -n "${_SCREEN_OLD_LD_LIBRARY_PATH:-}" ]]; then
  export LD_LIBRARY_PATH="${_SCREEN_OLD_LD_LIBRARY_PATH}"
else
  unset LD_LIBRARY_PATH
fi
unset _SCREEN_OLD_LD_LIBRARY_PATH
EOF
  # shellcheck source=/dev/null
  source "${CONDA_PREFIX}/etc/conda/activate.d/screen_env.sh"
fi

if [[ -d "/content" ]]; then
  cat > "${CONDA_PREFIX}/etc/conda/activate.d/colab_prompt.sh" <<'EOF'
if [[ -n "${PS1:-}" ]]; then
  PS1="${CONDA_PROMPT_MODIFIER:-}"'\W\$ '
fi
EOF
fi

# ------------------------------------------------------------------------------
# 4. Health Check
# ------------------------------------------------------------------------------
echo "[STEP 5/5] Running post-install health check..."
python - <<'PY'
import shutil
import subprocess
import colabmda
import meeko
import rdkit

print(f"[HEALTH] ColabMDA: {colabmda.__version__}")
print(f"[HEALTH] RDKit:    {rdkit.__version__} | Meeko: {meeko.__version__}")
for tool in ("unidock", "gnina"):
    exe = shutil.which(tool)
    if exe:
        proc = subprocess.run([exe, "--version"], capture_output=True, text=True, check=False)
        line = (proc.stdout or proc.stderr).strip().splitlines()[:1]
        print(f"[HEALTH] {tool}: {' '.join(line) or exe} (rc={proc.returncode})")
PY

echo "=============================================================================="
echo " [OK] ColabMDA screening environment ready: ${ENV_NAME}"
echo " Activate with:"
echo "   source ${USE_CONDA_BASE}/etc/profile.d/conda.sh && conda activate ${ENV_NAME}"
echo "=============================================================================="
