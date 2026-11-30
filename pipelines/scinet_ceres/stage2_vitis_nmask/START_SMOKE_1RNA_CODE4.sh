#!/usr/bin/env bash
set -euo pipefail

SLURM_ACCOUNT="${SLURM_ACCOUNT:-${SBATCH_ACCOUNT:-}}"
: "${SLURM_ACCOUNT:?Set SLURM_ACCOUNT (or SBATCH_ACCOUNT) before submitting Slurm jobs}"

PROJECT_ROOT="${PROJECT_ROOT:-$PWD/work}"
CODE3_RUN_ROOT="${CODE3_RUN_ROOT:-${PROJECT_ROOT}/runs/CODE3_CERES_v1.0.2}"
PKG_NAME="CODE4_CERES_Tempranillo36_Nmask_v1.0.0"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CODE_DIR="${CODE_DIR:-${SCRIPT_DIR}}"
RUN_ROOT="${PROJECT_ROOT}/runs/CODE4_CERES_Nmask_v1.0.0"
SLURM_LOG_DIR="${RUN_ROOT}/logs/slurm"

mkdir -p "${RUN_ROOT}" "${SLURM_LOG_DIR}" "${RUN_ROOT}/exports"

cat > "${RUN_ROOT}/project_code4.env" <<EOF
export PROJECT_ROOT="${PROJECT_ROOT}"
export CODE3_RUN_ROOT="${CODE3_RUN_ROOT}"
export PKG_NAME="${PKG_NAME}"
export CODE_DIR="${CODE_DIR}"
export RUN_ROOT="${RUN_ROOT}"
EOF

export PROJECT_ROOT CODE3_RUN_ROOT PKG_NAME CODE_DIR RUN_ROOT
source "${CODE_DIR}/scripts/load_tools.sh" --check

echo ""
echo "=== Submitting CODE4 1-RNA Smoke Test (ERR11156449 = TT1SPV, task_id=23, 15,780,520 pairs) ==="

JOB0=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
  --export=ALL \
  --output="${SLURM_LOG_DIR}/00_prep_nmask_%j.out" \
  --error="${SLURM_LOG_DIR}/00_prep_nmask_%j.err" \
  "${CODE_DIR}/scripts/00_prep_nmask_ref.sh")

JOB1=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
  --array=23-23 \
  --dependency="afterok:${JOB0}" \
  --kill-on-invalid-dep=yes \
  --export=ALL \
  --output="${SLURM_LOG_DIR}/01_smoke_nmask_%A_%a.out" \
  --error="${SLURM_LOG_DIR}/01_smoke_nmask_%A_%a.err" \
  "${CODE_DIR}/scripts/01_tempranillo36_nmask_array.sh")

JOB2=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
  --dependency="afterany:${JOB0}:${JOB1}" \
  --export=ALL,PIPELINE_MODE=smoke \
  --output="${SLURM_LOG_DIR}/03_collect_smoke_%j.out" \
  --error="${SLURM_LOG_DIR}/03_collect_smoke_%j.err" \
  "${CODE_DIR}/scripts/03_collect_code4_zip.sh")

cat > "${RUN_ROOT}/submitted_smoke_jobs.txt" <<EOF
SUBMITTED_UTC=$(date -u +%Y-%m-%dT%H:%M:%SZ)
RUN_ROOT=${RUN_ROOT}
JOB0_PREP_NMASK=${JOB0}
JOB1_SMOKE_1RNA=${JOB1}
JOB2_COLLECT_SMOKE=${JOB2}
EOF

cat "${RUN_ROOT}/submitted_smoke_jobs.txt"
echo "Monitor: bash ${CODE_DIR}/STATUS_CODE4_CERES.sh"
