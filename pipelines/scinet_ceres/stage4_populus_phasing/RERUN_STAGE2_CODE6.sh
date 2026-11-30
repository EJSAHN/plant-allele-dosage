#!/usr/bin/env bash
set -euo pipefail

SLURM_ACCOUNT="${SLURM_ACCOUNT:-${SBATCH_ACCOUNT:-}}"
: "${SLURM_ACCOUNT:?Set SLURM_ACCOUNT (or SBATCH_ACCOUNT) before submitting Slurm jobs}"

# Fast Stage-2 + Stage-3 ONLY re-run on CERES (~2-3 minutes wall-clock).
# Reuses 100% of already-completed Stage 0 (testcross SNPs) and Stage 1 (100/100 N-masked F1 WGS) outputs.
PROJECT_ROOT="${PROJECT_ROOT:-$PWD/work}"
PKG_NAME="CODE6_CERES_Populus_Haplotype_Phasing_v1.0.0"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CODE_DIR="${CODE_DIR:-${SCRIPT_DIR}}"
RUN_ROOT="${PROJECT_ROOT}/runs/CODE6_CERES_Populus_Phasing_v1.0.0"
CODE5_RUN_ROOT="${CODE5_RUN_ROOT:-${PROJECT_ROOT}/runs/CODE5_CERES_Populus_v1.0.0}"
SLURM_LOG_DIR="${RUN_ROOT}/logs/slurm"

[ -f "${RUN_ROOT}/project_code6.env" ] || { echo "ERROR: Missing ${RUN_ROOT}/project_code6.env (run Stage 0/1 first!)" >&2; exit 1; }
source "${RUN_ROOT}/project_code6.env"
source "${CODE_DIR}/scripts/load_tools.sh" --check

echo ""
echo "=== Pre-flight Check: Verifying Stage 0 & 100/100 Stage 1 Outputs Are Already Complete ==="
MISS_WGS=$(python3 "${CODE_DIR}/scripts/validate_code6.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --mode full --list-missing-wgs)
if [ -n "${MISS_WGS}" ]; then
  echo "ERROR: Missing Stage 1 F1 WGS task IDs: ${MISS_WGS}" >&2
  echo "Run RESUBMIT_FAILED_CODE6.sh first." >&2
  exit 1
fi
echo "  [OK] 100/100 N-masked F1 WGS outputs verified ready — skipping Stage 0 & Stage 1!"

# Non-destructively archive previous aggregated outputs before Stage 2 v1.1.0 overwrite
if [ -d "${RUN_ROOT}/aggregated" ] && [ ! -d "${RUN_ROOT}/aggregated_v1.0.0_backup" ]; then
  cp -a "${RUN_ROOT}/aggregated" "${RUN_ROOT}/aggregated_v1.0.0_backup"
  echo "  [BACKUP] Archived prior v1.0.0 aggregated/ to ${RUN_ROOT}/aggregated_v1.0.0_backup"
fi

echo ""
echo "=== Submitting CODE6 v1.1.0 Stage-2 + Stage-3 Re-run (Triploid-Excluded Phase-1 Learning + Exact 1/3 Triploid Scoring) ==="
JOB2=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
  --export=ALL,PIPELINE_MODE=full \
  --output="${SLURM_LOG_DIR}/02_phase_v110_%j.out" \
  --error="${SLURM_LOG_DIR}/02_phase_v110_%j.err" \
  "${CODE_DIR}/scripts/02_phase_and_aggregate_code6.sh")

JOB3=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
  --dependency="afterany:${JOB2}" \
  --export=ALL,PIPELINE_MODE=full \
  --output="${SLURM_LOG_DIR}/03_col_v110_%j.out" \
  --error="${SLURM_LOG_DIR}/03_col_v110_%j.err" \
  "${CODE_DIR}/scripts/03_validate_and_collect_code6.sh")

cat > "${RUN_ROOT}/submitted_resubmit_jobs.txt" <<EOF
SUBMITTED_UTC=$(date -u +%Y-%m-%dT%H:%M:%SZ)
RUN_ROOT=${RUN_ROOT}
PATCH_VERSION=v1.1.0_triploid_excluded
JOB1_WGS_RETRY=NONE
JOB2_PHASE_AND_AGG=${JOB2}
JOB3_COLLECT_FULL=${JOB3}
EOF

echo "Stage-2 + Stage-3 v1.1.0 re-run submitted (~2-3 minutes wall-clock)!"
cat "${RUN_ROOT}/submitted_resubmit_jobs.txt"
echo ""
echo "Monitor anytime:"
echo "  bash ${CODE_DIR}/STATUS_CODE6_CERES.sh"
echo "Updated review ZIP when COMPLETE:"
echo "  ${RUN_ROOT}/exports/${PKG_NAME}_full_REVIEW.zip"
