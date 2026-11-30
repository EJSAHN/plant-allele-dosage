#!/usr/bin/env bash
set -euo pipefail

SLURM_ACCOUNT="${SLURM_ACCOUNT:-${SBATCH_ACCOUNT:-}}"
: "${SLURM_ACCOUNT:?Set SLURM_ACCOUNT (or SBATCH_ACCOUNT) before submitting Slurm jobs}"

PROJECT_ROOT="${PROJECT_ROOT:-$PWD/work}"
PKG_NAME="CODE5_CERES_Populus_Validation_v1.0.0"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CODE_DIR="${CODE_DIR:-${SCRIPT_DIR}}"
RUN_ROOT="${PROJECT_ROOT}/runs/CODE5_CERES_Populus_v1.0.0"
SLURM_LOG_DIR="${RUN_ROOT}/logs/slurm"

source "${RUN_ROOT}/project_code5.env"
source "${CODE_DIR}/scripts/load_tools.sh"

MISS_WGS=$(python3 "${CODE_DIR}/scripts/validate_code5.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --mode full --list-missing-wgs)
MISS_RNA=$(python3 "${CODE_DIR}/scripts/validate_code5.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --mode full --list-missing-rna)

echo "Missing F1 WGS tasks: ${MISS_WGS:-NONE}"
echo "Missing F1 RNA tasks: ${MISS_RNA:-NONE}"

DEPS=()
JOB1="NONE"
JOB2="NONE"

if [ -n "${MISS_WGS}" ]; then
  JOB1=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
    --array="${MISS_WGS}%10" \
    --export=ALL \
    --output="${SLURM_LOG_DIR}/01_wgs_retry_%A_%a.out" \
    --error="${SLURM_LOG_DIR}/01_wgs_retry_%A_%a.err" \
    "${CODE_DIR}/scripts/01_f1_wgs100_array.sh")
  DEPS+=("${JOB1}")
fi

if [ -n "${MISS_RNA}" ]; then
  JOB2=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
    --array="${MISS_RNA}%32" \
    --export=ALL \
    --output="${SLURM_LOG_DIR}/02_rna_retry_%A_%a.out" \
    --error="${SLURM_LOG_DIR}/02_rna_retry_%A_%a.err" \
    "${CODE_DIR}/scripts/02_f1_rna300_array.sh")
  DEPS+=("${JOB2}")
fi

if [ "${#DEPS[@]}" -gt 0 ]; then
  DEP_STR=$(IFS=:; echo "${DEPS[*]}")
  JOB3=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
    --dependency="afterok:${DEP_STR}" \
    --kill-on-invalid-dep=yes \
    --export=ALL,PIPELINE_MODE=full \
    --output="${SLURM_LOG_DIR}/03_agg_retry_%j.out" \
    --error="${SLURM_LOG_DIR}/03_agg_retry_%j.err" \
    "${CODE_DIR}/scripts/03_aggregate_poplar_results.sh")
  JOB4=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
    --dependency="afterany:${DEP_STR}:${JOB3}" \
    --export=ALL,PIPELINE_MODE=full \
    --output="${SLURM_LOG_DIR}/04_col_retry_%j.out" \
    --error="${SLURM_LOG_DIR}/04_col_retry_%j.err" \
    "${CODE_DIR}/scripts/04_collect_code5_zip.sh")
else
  JOB3=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
    --export=ALL,PIPELINE_MODE=full \
    --output="${SLURM_LOG_DIR}/03_agg_retry_%j.out" \
    --error="${SLURM_LOG_DIR}/03_agg_retry_%j.err" \
    "${CODE_DIR}/scripts/03_aggregate_poplar_results.sh")
  JOB4=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
    --dependency="afterany:${JOB3}" \
    --export=ALL,PIPELINE_MODE=full \
    --output="${SLURM_LOG_DIR}/04_col_retry_%j.out" \
    --error="${SLURM_LOG_DIR}/04_col_retry_%j.err" \
    "${CODE_DIR}/scripts/04_collect_code5_zip.sh")
fi

cat > "${RUN_ROOT}/submitted_resubmit_jobs.txt" <<EOF
SUBMITTED_UTC=$(date -u +%Y-%m-%dT%H:%M:%SZ)
RUN_ROOT=${RUN_ROOT}
JOB1_WGS_RETRY=${JOB1}
JOB2_RNA_RETRY=${JOB2}
JOB3_AGGREGATE=${JOB3}
JOB4_COLLECT_FULL=${JOB4}
EOF

echo "Recovery jobs submitted!"
cat "${RUN_ROOT}/submitted_resubmit_jobs.txt"
