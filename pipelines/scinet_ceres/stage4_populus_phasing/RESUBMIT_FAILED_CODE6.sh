#!/usr/bin/env bash
set -euo pipefail

SLURM_ACCOUNT="${SLURM_ACCOUNT:-${SBATCH_ACCOUNT:-}}"
: "${SLURM_ACCOUNT:?Set SLURM_ACCOUNT (or SBATCH_ACCOUNT) before submitting Slurm jobs}"

PROJECT_ROOT="${PROJECT_ROOT:-$PWD/work}"
PKG_NAME="CODE6_CERES_Populus_Haplotype_Phasing_v1.0.0"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CODE_DIR="${CODE_DIR:-${SCRIPT_DIR}}"
RUN_ROOT="${PROJECT_ROOT}/runs/CODE6_CERES_Populus_Phasing_v1.0.0"
SLURM_LOG_DIR="${RUN_ROOT}/logs/slurm"

source "${RUN_ROOT}/project_code6.env"
source "${CODE_DIR}/scripts/load_tools.sh"

MISS_WGS=$(python3 "${CODE_DIR}/scripts/validate_code6.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --mode full --list-missing-wgs)
echo "Missing N-masked F1 WGS tasks: ${MISS_WGS:-NONE}"

JOB1="NONE"
if [ -n "${MISS_WGS}" ]; then
  JOB1=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
    --array="${MISS_WGS}%32" \
    --export=ALL \
    --output="${SLURM_LOG_DIR}/01_wgs_retry_%A_%a.out" \
    --error="${SLURM_LOG_DIR}/01_wgs_retry_%A_%a.err" \
    "${CODE_DIR}/scripts/01_f1_wgs100_nmask_array.sh")
  JOB2=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
    --dependency="afterok:${JOB1}" \
    --kill-on-invalid-dep=yes \
    --export=ALL,PIPELINE_MODE=full \
    --output="${SLURM_LOG_DIR}/02_phase_retry_%j.out" \
    --error="${SLURM_LOG_DIR}/02_phase_retry_%j.err" \
    "${CODE_DIR}/scripts/02_phase_and_aggregate_code6.sh")
  JOB3=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
    --dependency="afterany:${JOB1}:${JOB2}" \
    --export=ALL,PIPELINE_MODE=full \
    --output="${SLURM_LOG_DIR}/03_col_retry_%j.out" \
    --error="${SLURM_LOG_DIR}/03_col_retry_%j.err" \
    "${CODE_DIR}/scripts/03_validate_and_collect_code6.sh")
else
  JOB2=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
    --export=ALL,PIPELINE_MODE=full \
    --output="${SLURM_LOG_DIR}/02_phase_retry_%j.out" \
    --error="${SLURM_LOG_DIR}/02_phase_retry_%j.err" \
    "${CODE_DIR}/scripts/02_phase_and_aggregate_code6.sh")
  JOB3=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
    --dependency="afterany:${JOB2}" \
    --export=ALL,PIPELINE_MODE=full \
    --output="${SLURM_LOG_DIR}/03_col_retry_%j.out" \
    --error="${SLURM_LOG_DIR}/03_col_retry_%j.err" \
    "${CODE_DIR}/scripts/03_validate_and_collect_code6.sh")
fi

cat > "${RUN_ROOT}/submitted_resubmit_jobs.txt" <<EOF
SUBMITTED_UTC=$(date -u +%Y-%m-%dT%H:%M:%SZ)
RUN_ROOT=${RUN_ROOT}
JOB1_WGS_RETRY=${JOB1}
JOB2_PHASE_AND_AGG=${JOB2}
JOB3_COLLECT_FULL=${JOB3}
EOF

echo "Recovery jobs submitted!"
cat "${RUN_ROOT}/submitted_resubmit_jobs.txt"
