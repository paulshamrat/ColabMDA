#!/usr/bin/env bash
set -euo pipefail

# ==============================================================================
# ColabMDA Universal Bootstrap Script (Google Colab & Local Workstation)
# ==============================================================================
#
# Usage:
#   bash scripts/setup.sh
#   bash scripts/setup.sh <release_tag>
#   WITH_MODELLER=1 bash scripts/setup.sh
#   WITH_MODELLER=1 KEY_MODELLER="YOUR_LICENSE_KEY" bash scripts/setup.sh
#
# What this script does:
#   1. Detects environment automatically (Google Colab VM vs Local Workstation)
#   2. Verifies GPU availability (Tesla T4 / A100 / L4 / local NVIDIA or CPU fallback)
#   3. Installs Miniforge conda manager in $HOME/miniforge3 (if missing)
#   4. Provisions core simulation environment (OpenMM, AmberTools, MDAnalysis)
#   5. Configures MODELLER (enabled by default locally, unattended on Colab)
#   6. Installs PyMOL & google-colab-cli on local workstation environments
#   7. Installs ColabMDA and registers CLI entrypoints (colabmda and cmda)
#   8. Runs an automated post-install health check
# ==============================================================================

REPO="${COLABMDA_REPO:-paulshamrat/ColabMDA}"
TAG="${1:-latest}"
OPENMM_CUDA_VERSION="${COLABMDA_CUDA_VERSION:-13.0}"
ENV_NAME="${ENV_NAME:-cmda}"
MINIFORGE_DIR="${COLABMDA_CONDA_ROOT:-${MINIFORGE_DIR:-$HOME/miniforge3}}"

# Check system tools before downloads, environment changes or license prompts.
missing_tools=()
for tool in git curl wget; do
  if ! command -v "$tool" >/dev/null 2>&1; then
    missing_tools+=("$tool")
  fi
done
if (( ${#missing_tools[@]} )); then
  printf '[ERROR] Missing required command(s): %s\n' "${missing_tools[*]}" >&2
  printf '%s\n' \
    'On Ubuntu/WSL2, run:' \
    '  sudo apt-get update' \
    '  sudo apt-get install -y git curl wget ca-certificates' \
    'Then rerun this installer.' >&2
  exit 1
fi

# Detect execution platform
IS_COLAB=0
IS_HPC=0
if [[ -d "/content" ]]; then
  IS_COLAB=1
elif [[ -n "${SLURM_CLUSTER_NAME:-}" || -n "${SLURM_JOB_ID:-}" || -n "${PBS_JOBID:-}" ]] || \
     (command -v sbatch >/dev/null 2>&1 && [[ -z "${DISPLAY:-}" ]]); then
  IS_HPC=1
fi

if [[ "${IS_COLAB}" == "1" ]]; then
  TARGET_ENV="Google Colab (Cloud GPU)"
  WITH_MODELLER="${WITH_MODELLER:-0}"
  WITH_PYMOL="${WITH_PYMOL:-0}"
  WITH_COLAB_CLI="${WITH_COLAB_CLI:-0}"
elif [[ "${IS_HPC}" == "1" ]]; then
  TARGET_ENV="HPC Cluster (Headless Linux)"
  WITH_MODELLER="${WITH_MODELLER:-0}"
  WITH_PYMOL="${WITH_PYMOL:-0}"
  WITH_COLAB_CLI="${WITH_COLAB_CLI:-0}"
else
  TARGET_ENV="Local Workstation / Linux"
  WITH_MODELLER="${WITH_MODELLER:-1}"
  WITH_PYMOL="${WITH_PYMOL:-1}"
  WITH_COLAB_CLI="${WITH_COLAB_CLI:-1}"
fi

WITH_LIGAND="${WITH_LIGAND:-0}"
WITH_AMBERTOOLS="${WITH_AMBERTOOLS:-1}"

DRIVE_RUNS_DIR="${DRIVE_RUNS_DIR:-}"
if [[ -z "${DRIVE_RUNS_DIR}" ]] && [[ -d "/content/drive/MyDrive" ]]; then
  DRIVE_RUNS_DIR="/content/drive/MyDrive/research/projects"
fi

SCRIPT_DIR=""
if [[ -n "${BASH_SOURCE[0]:-}" ]]; then
  SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd 2>/dev/null || true)"
fi
REPO_DIR=""
if [[ -n "${SCRIPT_DIR}" ]]; then
  REPO_DIR="$(cd "${SCRIPT_DIR}/.." && pwd 2>/dev/null || true)"
fi
if [[ -z "${COLABMDA_SOURCE:-}" ]] && [[ -n "${REPO_DIR}" ]] && [[ -f "${REPO_DIR}/pyproject.toml" ]]; then
  COLABMDA_SOURCE="${REPO_DIR}"
fi

INSTALL_REF="${INSTALL_REF:-}"
if [[ -z "${INSTALL_REF}" ]]; then
  if [[ "${TAG}" == "latest" ]]; then
    INSTALL_REF="main"
  else
    INSTALL_REF="${TAG}"
  fi
fi

echo "=============================================================================="
echo " Starting ColabMDA Environment Bootstrap (${TAG})"
echo " Target Platform:    ${TARGET_ENV}"
echo " Environment Name:   ${ENV_NAME}"
echo "=============================================================================="

# ------------------------------------------------------------------------------
# 1. GPU Check
# ------------------------------------------------------------------------------
echo "[STEP 1/6] Checking GPU availability..."
HAS_GPU=0
if command -v nvidia-smi >/dev/null 2>&1; then
  HAS_GPU=1
  nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv,noheader || true
else
  if [[ "${IS_COLAB}" == "1" ]]; then
    echo "[WARN] nvidia-smi not detected on Colab. Ensure runtime type is set to GPU (T4/A100)."
  else
    echo "[INFO] No NVIDIA GPU detected locally. Configuring for CPU/OpenCL OpenMM..."
  fi
fi

# ------------------------------------------------------------------------------
# 2. Miniforge & Mamba Installation (User-level: never mutate a read-only base)
# ------------------------------------------------------------------------------
echo "[STEP 2/6] Ensuring Miniforge at ${MINIFORGE_DIR}..."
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
  echo "[INFO] Downloading and installing user-space Miniforge..."
  MINIFORGE_SH="$(mktemp "${TMPDIR:-/tmp}/colabmda-miniforge-XXXXXX.sh")"
  wget -q https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh -O "${MINIFORGE_SH}"
  bash "${MINIFORGE_SH}" -b -p "${MINIFORGE_DIR}"
  rm -f "${MINIFORGE_SH}"
  USE_CONDA_BASE="${MINIFORGE_DIR}"
fi

export PATH="${USE_CONDA_BASE}/bin:${PATH}"
# shellcheck source=/dev/null
source "${USE_CONDA_BASE}/etc/profile.d/conda.sh"

conda activate base

if ! command -v mamba >/dev/null 2>&1; then
  echo "[INFO] Installing mamba in writable base environment..."
  conda install -y -n base -c conda-forge mamba
fi

# ------------------------------------------------------------------------------
# 3. Core OpenMM + AmberTools Simulation Environment
# ------------------------------------------------------------------------------
echo "[STEP 3/6] Setting up simulation environment: ${ENV_NAME}..."
SPEC=$(mktemp /tmp/colabmda-environment-XXXXXX.yml)
trap 'rm -f "$SPEC"' EXIT
if [[ -n "${COLABMDA_SOURCE:-}" && -f "${COLABMDA_SOURCE}/environment.yml" ]]; then
  cp "$COLABMDA_SOURCE/environment.yml" "$SPEC"
elif [[ -n "${SCRIPT_DIR:-}" && -f "${SCRIPT_DIR}/../environment.yml" ]]; then
  cp "${SCRIPT_DIR}/../environment.yml" "$SPEC"
else
  wget -q "https://raw.githubusercontent.com/${REPO}/${INSTALL_REF}/environment.yml" -O "$SPEC"
fi

if [[ "${HAS_GPU}" == "1" ]]; then
  [[ "$OPENMM_CUDA_VERSION" =~ ^[0-9]+\.[0-9]+$ ]] || { echo 'Invalid CUDA version' >&2; exit 2; }
  sed -i -E "s/cuda-version=[0-9.]+/cuda-version=${OPENMM_CUDA_VERSION}/" "$SPEC"
else
  # Strip cuda-version requirement for non-GPU machines
  sed -i '/cuda-version=/d' "$SPEC"
fi

if [[ "$WITH_AMBERTOOLS" != 1 ]]; then sed -i '/^  - ambertools$/d' "$SPEC"; fi
if conda env list | awk '{print $1}' | grep -qx "${ENV_NAME}"; then
  mamba env update -y -q -n "$ENV_NAME" -f "$SPEC"
else
  mamba env create -y -q -n "$ENV_NAME" -f "$SPEC"
fi
if [[ "$WITH_LIGAND" == 1 ]]; then
  mamba install -y -q -n "$ENV_NAME" -c conda-forge openff-toolkit openmmforcefields
fi

conda activate "${ENV_NAME}"
python -m pip install --upgrade pip

# ------------------------------------------------------------------------------
# 4. MODELLER, PyMOL, and Google Colab CLI Setup
# ------------------------------------------------------------------------------
is_placeholder_modeller_key() {
  case "${1:-}" in
    ""|YOUR_MODELLER_KEY|YOUR_LICENSE_KEY|YOUR_KEY|"<YOUR_MODELLER_KEY>"|"<YOUR_LICENSE_KEY>")
      return 0
      ;;
    *)
      return 1
      ;;
  esac
}

if [[ "${WITH_MODELLER}" != "1" && ( -n "${KEY_MODELLER:-}" || -n "${MODELLER_LICENSE:-}" ) ]]; then
  WITH_MODELLER="1"
fi

if [[ "${WITH_MODELLER}" == "1" ]]; then
  echo "[STEP 4/6] Setting up MODELLER..."
  mamba install -y -q -n "${ENV_NAME}" -c salilab -c conda-forge modeller
  conda activate "${ENV_NAME}"

  if [[ -z "${KEY_MODELLER:-}" && -n "${MODELLER_LICENSE:-}" ]]; then
    export KEY_MODELLER="${MODELLER_LICENSE}"
  fi
  HAD_PLACEHOLDER_KEY=0
  if [[ -n "${KEY_MODELLER:-}" ]] && is_placeholder_modeller_key "${KEY_MODELLER}"; then
    echo "[WARN] Placeholder MODELLER key '${KEY_MODELLER}' detected; ignoring placeholder."
    unset KEY_MODELLER
    HAD_PLACEHOLDER_KEY=1
  fi
  if [[ -z "${KEY_MODELLER:-}" ]]; then
    if [[ -t 0 ]]; then
      read -r -s -p "Enter MODELLER license key (KEY_MODELLER): " KEY_MODELLER
      printf '\n'
      export KEY_MODELLER
    elif [[ "${HAD_PLACEHOLDER_KEY}" == "1" && -t 1 && -r /dev/tty && -w /dev/tty ]]; then
      read -r -s -p "Enter MODELLER license key (KEY_MODELLER): " KEY_MODELLER </dev/tty
      printf '\n' >/dev/tty
      export KEY_MODELLER
    fi
  fi
  if [[ -n "${KEY_MODELLER:-}" ]] && is_placeholder_modeller_key "${KEY_MODELLER}"; then
    echo "[WARN] Placeholder MODELLER key '${KEY_MODELLER}' ignored."
    unset KEY_MODELLER
  fi
  if [[ -z "${KEY_MODELLER:-}" ]]; then
    echo "[WARN] MODELLER installed but KEY_MODELLER not set."
    echo "[WARN] Obtain a free academic key at: https://salilab.org/modeller/"
    echo "[WARN] Set it later: export KEY_MODELLER='YOUR_LICENSE_KEY'"
  else
    python - <<'PY_LICENSE'
import json
import os
import re
import tempfile
from pathlib import Path

prefix = Path(os.environ["CONDA_PREFIX"])
prefix.chmod(0o700)
key = os.environ["KEY_MODELLER"]

def private_write(path, text):
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as handle:
        temporary = Path(handle.name)
        handle.write(text)
    temporary.chmod(0o600)
    temporary.replace(path)

state = prefix / "conda-meta/state"
settings = json.loads(state.read_text()) if state.exists() else {}
settings.setdefault("env_vars", {})["KEY_MODELLER"] = key
private_write(state, json.dumps(settings, indent=2) + "\n")
for cfg in prefix.glob("lib/modeller-*/modlib/modeller/config.py"):
    text = re.sub(r"^license\s*=.*$", lambda _: "license = " + repr(key), cfg.read_text(), flags=re.M)
    private_write(cfg, text)
print("[INFO] Private MODELLER environment and license files configured.")
PY_LICENSE
    if python -c "import modeller" >/dev/null 2>&1; then
      echo "[INFO] KEY_MODELLER verified and configured."
    else
      echo "[WARN] KEY_MODELLER was written, but Modeller rejected the license key."
      echo "[WARN] Verify your academic license key at: https://salilab.org/modeller/"
    fi
  fi
else
  echo "[STEP 4/6] Skipping MODELLER (pass WITH_MODELLER=1 to enable)."
fi

if [[ "${WITH_PYMOL}" == "1" ]]; then
  echo "[INFO] Installing Open-Source PyMOL for molecular visualization..."
  mamba install -y -q -n "${ENV_NAME}" -c conda-forge pymol-open-source || true
fi

if [[ "${WITH_COLAB_CLI}" == "1" ]]; then
  echo "[INFO] Installing google-colab-cli for cloud coordination..."
  python -m pip install --quiet google-colab-cli || true
fi

# ------------------------------------------------------------------------------
# 5. ColabMDA Package Installation
# ------------------------------------------------------------------------------
echo "[STEP 5/6] Installing ColabMDA (${TAG})..."

if [[ -n "${COLABMDA_SOURCE:-}" ]]; then
  python -m pip install -e "$COLABMDA_SOURCE"
elif [[ "${TAG}" == "latest" && -z "${COLABMDA_GIT_INSTALL:-}" && "${INSTALL_REF}" == "main" ]]; then
  python -m pip install --upgrade colabmda || python -m pip install --upgrade "git+https://github.com/${REPO}.git@${INSTALL_REF}"
elif [[ "${TAG}" =~ ^v?[0-9]+\.[0-9]+\.[0-9]+$ && -z "${COLABMDA_GIT_INSTALL:-}" ]]; then
  python -m pip install --upgrade "colabmda==${TAG#v}" || python -m pip install --upgrade "git+https://github.com/${REPO}.git@${INSTALL_REF}"
else
  python -m pip install --upgrade "git+https://github.com/${REPO}.git@${INSTALL_REF}"
fi

# Register global CLI shortcuts in /usr/local/bin if writable
if [[ -w "/usr/local/bin" ]]; then
  ln -sf "${USE_CONDA_BASE}/envs/${ENV_NAME}/bin/cmda" /usr/local/bin/cmda 2>/dev/null || true
  ln -sf "${USE_CONDA_BASE}/envs/${ENV_NAME}/bin/colabmda" /usr/local/bin/colabmda 2>/dev/null || true
fi

# Auto-activate in ~/.bashrc and set compact prompt (\W) on Google Colab
if [[ "${IS_COLAB}" == "1" ]]; then
  ENV_PREFIX="${CONDA_PREFIX:-${USE_CONDA_BASE}/envs/${ENV_NAME}}"
  mkdir -p "${ENV_PREFIX}/etc/conda/activate.d"
  cat > "${ENV_PREFIX}/etc/conda/activate.d/colab_prompt.sh" <<'EOF'
if [[ -n "${PS1:-}" ]]; then
  PS1="${CONDA_PROMPT_MODIFIER:-}"'\W\$ '
fi
EOF

  if ! grep -q "conda activate ${ENV_NAME}" "${HOME}/.bashrc" 2>/dev/null; then
    {
      echo ""
      echo "# ColabMDA environment auto-activation"
      echo "if [[ -f \"${USE_CONDA_BASE}/etc/profile.d/conda.sh\" ]]; then"
      echo "  source \"${USE_CONDA_BASE}/etc/profile.d/conda.sh\""
      echo "  conda activate ${ENV_NAME}"
      echo "fi"
    } >> "${HOME}/.bashrc"
  fi
fi

# ------------------------------------------------------------------------------
# 6. Automated Post-Install Health Check (Self-Test)
# ------------------------------------------------------------------------------
echo "[STEP 6/6] Running automated post-install health check..."
python - <<'PY'
import sys
from openmm import Platform
from openmm.app import ForceField
import colabmda

# 1. Platform validation
platforms = [Platform.getPlatform(i).getName() for i in range(Platform.getNumPlatforms())]
print(f"[HEALTH] Available OpenMM platforms: {platforms}")
if "CUDA" in platforms:
    print("[HEALTH] CUDA platform: OK")
else:
    print("[HEALTH] OpenMM CPU/Reference platform: OK")

# 2. Forcefield validation
try:
    ForceField("amber19-all.xml", "amber19/opc.xml")
    print("[HEALTH] Amber19/OPC ForceField XML: OK")
except Exception as e:
    print(f"[WARN] ForceField XML check warning: {e}")

# 3. Core libraries
import MDAnalysis
print(f"[HEALTH] MDAnalysis v{MDAnalysis.__version__}: OK")
version = getattr(colabmda, "__version__", getattr(colabmda, "VERSION", "0.2.0"))
print(f"[HEALTH] ColabMDA v{version}: OK")
PY

if command -v tleap >/dev/null 2>&1 || [[ -x "${MINIFORGE_DIR}/envs/${ENV_NAME}/bin/tleap" ]]; then
  echo "[HEALTH] AmberTools tleap: OK"
fi

if python -c "import modeller" >/dev/null 2>&1; then
  echo "[HEALTH] MODELLER: OK"
elif [[ "${WITH_MODELLER}" == "1" ]]; then
  echo "[WARN] MODELLER health check failed (missing or invalid KEY_MODELLER)."
  echo "[WARN] Obtain a free academic key at: https://salilab.org/modeller/"
fi

if python -c "import pymol" >/dev/null 2>&1; then
  echo "[HEALTH] PyMOL: OK"
fi

if command -v colab >/dev/null 2>&1 || [[ -x "${MINIFORGE_DIR}/envs/${ENV_NAME}/bin/colab" ]]; then
  echo "[HEALTH] Google Colab CLI: OK"
fi

if [[ -n "$DRIVE_RUNS_DIR" ]]; then
  mkdir -p "$DRIVE_RUNS_DIR"
fi

echo "=============================================================================="
echo " [OK] ColabMDA Environment Successfully Installed!"
echo " Target Platform:    ${TARGET_ENV}"
echo " Env Name:           ${ENV_NAME}"
if [[ -n "${DRIVE_RUNS_DIR}" ]]; then
  echo " Google Drive:       ${DRIVE_RUNS_DIR}"
fi
echo ""
echo " IMPORTANT: Activate the environment in this terminal session:"
echo "   source ${MINIFORGE_DIR}/etc/profile.d/conda.sh"
echo "   conda activate ${ENV_NAME}"
echo "=============================================================================="
