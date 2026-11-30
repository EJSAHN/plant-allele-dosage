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

mkdir -p "${RUN_ROOT}" "${SLURM_LOG_DIR}" "${RUN_ROOT}/exports"

cat > "${RUN_ROOT}/project_code5.env" <<EOF
export PROJECT_ROOT="${PROJECT_ROOT}"
export PKG_NAME="${PKG_NAME}"
export CODE_DIR="${CODE_DIR}"
export RUN_ROOT="${RUN_ROOT}"
EOF

export PROJECT_ROOT PKG_NAME CODE_DIR RUN_ROOT
source "${CODE_DIR}/scripts/load_tools.sh" --check

echo ""
echo "=== Submitting CODE5 Full Populus Validation Pipeline (3 Parents + 100 F1 WGS + 300 F1 N-Masked RNA) ==="

JOB0A=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
  --export=ALL \
  --output="${SLURM_LOG_DIR}/00a_ref_%j.out" \
  --error="${SLURM_LOG_DIR}/00a_ref_%j.err" \
  "${CODE_DIR}/scripts/00a_prep_pop_ref.sh")

JOB0B=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
  --array=1-3 \
  --dependency="afterok:${JOB0A}" \
  --kill-on-invalid-dep=yes \
  --export=ALL \
  --output="${SLURM_LOG_DIR}/00b_par_%A_%a.out" \
  --error="${SLURM_LOG_DIR}/00b_par_%A_%a.err" \
  "${CODE_DIR}/scripts/00b_parent_wgs_array.sh")

JOB0C=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
  --dependency="afterok:${JOB0B}" \
  --kill-on-invalid-dep=yes \
  --export=ALL \
  --output="${SLURM_LOG_DIR}/00c_snp_%j.out" \
  --error="${SLURM_LOG_DIR}/00c_snp_%j.err" \
  "${CODE_DIR}/scripts/00c_parent_snps_nmask_index.sh")

JOB1=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
  --array=1-100%10 \
  --dependency="afterok:${JOB0C}" \
  --kill-on-invalid-dep=yes \
  --export=ALL \
  --output="${SLURM_LOG_DIR}/01_wgs100_%A_%a.out" \
  --error="${SLURM_LOG_DIR}/01_wgs100_%A_%a.err" \
  "${CODE_DIR}/scripts/01_f1_wgs100_array.sh")

JOB2=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
  --array=1-300%32 \
  --dependency="afterok:${JOB0C}" \
  --kill-on-invalid-dep=yes \
  --export=ALL \
  --output="${SLURM_LOG_DIR}/02_rna300_%A_%a.out" \
  --error="${SLURM_LOG_DIR}/02_rna300_%A_%a.err" \
  "${CODE_DIR}/scripts/02_f1_rna300_array.sh")

JOB3=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
  --dependency="afterok:${JOB1}:${JOB2}" \
  --kill-on-invalid-dep=yes \
  --export=ALL,PIPELINE_MODE=full \
  --output="${SLURM_LOG_DIR}/03_agg_%j.out" \
  --error="${SLURM_LOG_DIR}/03_agg_%j.err" \
  "${CODE_DIR}/scripts/03_aggregate_poplar_results.sh")

JOB4=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
  --dependency="afterany:${JOB0A}:${JOB0B}:${JOB0C}:${JOB1}:${JOB2}:${JOB3}" \
  --export=ALL,PIPELINE_MODE=full \
  --output="${SLURM_LOG_DIR}/04_col_full_%j.out" \
  --error="${SLURM_LOG_DIR}/04_col_full_%j.err" \
  "${CODE_DIR}/scripts/04_collect_code5_zip.sh")

cat > "${RUN_ROOT}/submitted_full_jobs.txt" <<EOF
SUBMITTED_UTC=$(date -u +%Y-%m-%dT%H:%M:%SZ)
RUN_ROOT=${RUN_ROOT}
JOB0A_PREP_REF=${JOB0A}
JOB0B_PARENT_WGS3=${JOB0B}
JOB0C_SNPS_NMASK=${JOB0C}
JOB1_F1_WGS100=${JOB1}
JOB2_F1_RNA300=${JOB2}
JOB3_AGGREGATE=${JOB3}
JOB4_COLLECT_FULL=${JOB4}
EOF

echo "Submitted successfully!"
cat "${RUN_ROOT}/submitted_full_jobs.txt"
echo ""
echo "Monitor anytime:"
echo "  bash ${CODE_DIR}/STATUS_CODE5_CERES.sh"
echo "If any array task fails due to transient network error, recover cleanly with:"
echo "  bash ${CODE_DIR}/RESUBMIT_FAILED_CODE5.sh"
echo "Expected review ZIP (~35-55 MB) when COMPLETE:"
echo "  ${RUN_ROOT}/exports/${PKG_NAME}_full_REVIEW.zip"
