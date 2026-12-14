#!/usr/bin/env bash
#SBATCH --job-name=cmda-screen
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gpus=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --signal=INT@120
set -euo pipefail

# Portable single-GPU screening script for both local workstations and HPC clusters.
#   Local Linux / workstation: bash examples/screen/screen.sh PROJECT_ROOT STATE VARIANT SITE LIBRARY [SEARCH_MODE]
#   HPC Slurm (single GPU):    sbatch examples/screen/screen.sh PROJECT_ROOT STATE VARIANT SITE LIBRARY [SEARCH_MODE]
#   HPC Slurm (GPU array):     sbatch --array=1-20 examples/screen/screen.sh PROJECT_ROOT STATE VARIANT SITE LIBRARY [SEARCH_MODE]

if [[ $# -lt 5 || $# -gt 6 ]]; then
  echo "Usage: $0 PROJECT_ROOT STATE VARIANT SITE LIBRARY [balance|fast|detail]" >&2
  exit 2
fi

PROJECT_ROOT="$1"
STATE="$2"
VARIANT="$3"
SITE="$4"
LIBRARY="$5"
SEARCH_MODE="${6:-balance}"

[[ -d "${PROJECT_ROOT}" ]] || { echo "Project directory not found: ${PROJECT_ROOT}" >&2; exit 2; }
for val in "${STATE}" "${VARIANT}" "${SITE}" "${LIBRARY}"; do
  [[ "${val}" =~ ^[A-Za-z0-9][A-Za-z0-9_-]*$ ]] || { echo "Invalid identifier: ${val}" >&2; exit 2; }
done
[[ "${SEARCH_MODE}" =~ ^(fast|balance|detail)$ ]] || { echo "Invalid search mode: ${SEARCH_MODE}" >&2; exit 2; }

CONDA_ROOT="${COLABMDA_CONDA_ROOT:-$HOME/miniforge3}"
ENV_NAME="${COLABMDA_SCREEN_ENV:-screen}"
if [[ -f "${CONDA_ROOT}/etc/profile.d/conda.sh" ]]; then
  # shellcheck source=/dev/null
  source "${CONDA_ROOT}/etc/profile.d/conda.sh"
  conda activate "${ENV_NAME}"
fi

export PYTHONUNBUFFERED=1
export MPLBACKEND=Agg
cd "${PROJECT_ROOT}"

if command -v nvidia-smi >/dev/null 2>&1; then
  nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv,noheader || true
fi

EXTRA_ARGS=()
if [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then
  EXTRA_ARGS+=(--chunk "${SLURM_ARRAY_TASK_ID}")
fi

cmda screen dock \
  --state "${STATE}" \
  --variant "${VARIANT}" \
  --site "${SITE}" \
  --library "${LIBRARY}" \
  --search-mode "${SEARCH_MODE}" \
  --root "${PROJECT_ROOT}" \
  "${EXTRA_ARGS[@]}"
