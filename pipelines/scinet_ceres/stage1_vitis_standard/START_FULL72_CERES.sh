#!/usr/bin/env bash
#===============================================================================
# START_FULL72_CERES.sh — Full 72-RNA + 2-WGS Production Pipeline (CODE3 v1.0.2)
#===============================================================================
set -euo pipefail

SLURM_ACCOUNT="${SLURM_ACCOUNT:-${SBATCH_ACCOUNT:-}}"
: "${SLURM_ACCOUNT:?Set SLURM_ACCOUNT (or SBATCH_ACCOUNT) before submitting Slurm jobs}"

PROJECT_ROOT="${PROJECT_ROOT:-$PWD/work}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CODE_DIR="${CODE_DIR:-${SCRIPT_DIR}}"
RUN_ROOT="${PROJECT_ROOT}/runs/CODE3_CERES_v1.0.2"
SLURM_LOG_DIR="${RUN_ROOT}/logs/slurm"

mkdir -p "${RUN_ROOT}" "${SLURM_LOG_DIR}" "${RUN_ROOT}/exports"

if [ ! -f "${CODE_DIR}/meta/grape72_samples.tsv" ]; then
  echo "ERROR: Package not found under ${CODE_DIR}" >&2
  exit 1
fi

cat > "${RUN_ROOT}/project_v1.0.2.env" <<EOF
export PROJECT_ROOT="${PROJECT_ROOT}"
export CODE_DIR="${CODE_DIR}"
export RUN_ROOT="${RUN_ROOT}"
EOF

echo "=== Disk Space Check ==="
df -h "${PROJECT_ROOT}" || true

export PROJECT_ROOT CODE_DIR RUN_ROOT
source "${CODE_DIR}/scripts/load_tools.sh" --check

echo ""
echo "=== Submitting Full 4-Stage Pipeline (72 RNA array %12 + 2 WGS + Two-Pass ASE + Strict Validator) ==="

JOB0=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
  --export=ALL,PROJECT_ROOT="${PROJECT_ROOT}",CODE_DIR="${CODE_DIR}",RUN_ROOT="${RUN_ROOT}" \
  --output="${SLURM_LOG_DIR}/00_prep_ref_%j.out" \
  --error="${SLURM_LOG_DIR}/00_prep_ref_%j.err" \
  "${CODE_DIR}/scripts/00_prep_ref.sh")

JOB1=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
  --array=1-72%12 \
  --dependency="afterok:${JOB0}" \
  --kill-on-invalid-dep=yes \
  --export=ALL,PROJECT_ROOT="${PROJECT_ROOT}",CODE_DIR="${CODE_DIR}",RUN_ROOT="${RUN_ROOT}" \
  --output="${SLURM_LOG_DIR}/01_grape72_%A_%a.out" \
  --error="${SLURM_LOG_DIR}/01_grape72_%A_%a.err" \
  "${CODE_DIR}/scripts/01_grape72_array.sh")

JOB2=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
  --dependency="afterok:${JOB1}" \
  --kill-on-invalid-dep=yes \
  --export=ALL,PROJECT_ROOT="${PROJECT_ROOT}",CODE_DIR="${CODE_DIR}",RUN_ROOT="${RUN_ROOT}" \
  --output="${SLURM_LOG_DIR}/02_wgs_ase_%j.out" \
  --error="${SLURM_LOG_DIR}/02_wgs_ase_%j.err" \
  "${CODE_DIR}/scripts/02_wgs_and_joint_ase.sh")

JOB3=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
  --dependency="afterany:${JOB0}:${JOB1}:${JOB2}" \
  --export=ALL,PROJECT_ROOT="${PROJECT_ROOT}",CODE_DIR="${CODE_DIR}",RUN_ROOT="${RUN_ROOT}",PIPELINE_MODE=full \
  --output="${SLURM_LOG_DIR}/03_collect_full_%j.out" \
  --error="${SLURM_LOG_DIR}/03_collect_full_%j.err" \
  "${CODE_DIR}/scripts/03_collect_review_zip.sh")

cat > "${RUN_ROOT}/submitted_full_jobs.txt" <<EOF
SUBMITTED_UTC=$(date -u +%Y-%m-%dT%H:%M:%SZ)
RUN_ROOT=${RUN_ROOT}
JOB0_PREP_REF=${JOB0}
JOB1_GRAPE72_ARRAY=${JOB1}
JOB2_WGS_TWOPASS_ASE=${JOB2}
JOB3_COLLECT_FULL=${JOB3}
EOF

echo "Submitted successfully! (You may now log out / turn off your local PC.)"
cat "${RUN_ROOT}/submitted_full_jobs.txt"
echo ""
echo "Monitor anytime:"
echo "  bash ${CODE_DIR}/STATUS_CODE3_CERES.sh"
echo "Expected review ZIP when COMPLETE:"
echo "  ${RUN_ROOT}/exports/CODE3_CERES_Grape72_WGS_v1.0.2_full_REVIEW.zip"
