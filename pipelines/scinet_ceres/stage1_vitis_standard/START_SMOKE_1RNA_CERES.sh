#!/usr/bin/env bash
#===============================================================================
# START_SMOKE_1RNA_CERES.sh — 1-RNA Compute-Node Smoke Test (CODE3 v1.0.2)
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

echo "=== Disk Space Check (Note: check project quota separately if needed) ==="
df -h "${PROJECT_ROOT}" || true

export PROJECT_ROOT CODE_DIR RUN_ROOT
source "${CODE_DIR}/scripts/load_tools.sh" --check

echo ""
echo "=== Submitting 1-RNA Smoke Test (ERR11156449 = TT1SPV, task_id=59, 15,780,520 pairs) ==="

JOB0=$(sbatch --parsable --account="${SLURM_ACCOUNT}"   --export=ALL,PROJECT_ROOT="${PROJECT_ROOT}",CODE_DIR="${CODE_DIR}",RUN_ROOT="${RUN_ROOT}"   --output="${SLURM_LOG_DIR}/00_prep_ref_%j.out"   --error="${SLURM_LOG_DIR}/00_prep_ref_%j.err"   "${CODE_DIR}/scripts/00_prep_ref.sh")

JOB1=$(sbatch --parsable --account="${SLURM_ACCOUNT}"   --array=59-59   --dependency="afterok:${JOB0}"   --kill-on-invalid-dep=yes   --export=ALL,PROJECT_ROOT="${PROJECT_ROOT}",CODE_DIR="${CODE_DIR}",RUN_ROOT="${RUN_ROOT}"   --output="${SLURM_LOG_DIR}/01_smoke_rna_%A_%a.out"   --error="${SLURM_LOG_DIR}/01_smoke_rna_%A_%a.err"   "${CODE_DIR}/scripts/01_grape72_array.sh")

JOB2=$(sbatch --parsable --account="${SLURM_ACCOUNT}"   --dependency="afterany:${JOB0}:${JOB1}"   --export=ALL,PROJECT_ROOT="${PROJECT_ROOT}",CODE_DIR="${CODE_DIR}",RUN_ROOT="${RUN_ROOT}",PIPELINE_MODE=smoke   --output="${SLURM_LOG_DIR}/03_collect_smoke_%j.out"   --error="${SLURM_LOG_DIR}/03_collect_smoke_%j.err"   "${CODE_DIR}/scripts/03_collect_review_zip.sh")

cat > "${RUN_ROOT}/submitted_smoke_jobs.txt" <<EOF
SUBMITTED_UTC=$(date -u +%Y-%m-%dT%H:%M:%SZ)
RUN_ROOT=${RUN_ROOT}
SMOKE_RUN=ERR11156449
JOB0_PREP_REF=${JOB0}
JOB1_SMOKE_1RNA=${JOB1}
JOB2_COLLECT_SMOKE=${JOB2}
EOF

cat "${RUN_ROOT}/submitted_smoke_jobs.txt"
echo ""
echo "Monitor anytime:"
echo "  bash ${CODE_DIR}/STATUS_CODE3_CERES.sh"
echo "After smoke STATUS=COMPLETE, launch full 72 RNA + 2 WGS (reuses ref & smoke RNA):"
echo "  bash ${CODE_DIR}/START_FULL72_CERES.sh"
