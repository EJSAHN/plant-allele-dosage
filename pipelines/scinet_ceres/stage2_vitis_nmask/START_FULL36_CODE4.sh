#/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="${PROJECT_ROOT:-$PWD/work}"
CODE3_RUN_ROOT="${CODE3_RUN_ROOT:-${PROJECT_ROOT}/runs/CODE3_CERES_v1.0.2}"
PKG_NAME="CODE4_CERES_Tempranillo36_Nmask_v1.0.0"
CODE_DIR="${PROJECT_ROOT}/code/${PKG_NAME}"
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
echo "=== Submitting CODE4 Full 36-RNA N-Masked Tempranillo Pipeline (%12 concurrency) ==="

JOB0=$(sbatch --parsable \
  --export=ALL \
  --output="${SLURM_LOG_DIR}/00_prep_nmask_%j.out" \
  --error="${SLURM_LOG_DIR}/00_prep_nmask_%j.err" \
  "${CODE_DIR}/scripts/00_prep_nmask_ref.sh")

JOB1=$(sbatch --parsable \
  --array=1-36%12 \
  --dependency="afterok:${JOB0}" \
  --kill-on-invalid-dep=yes \
  --export=ALL \
  --output="${SLURM_LOG_DIR}/01_temp36_nmask_%A_%a.out" \
  --error="${SLURM_LOG_DIR}/01_temp36_nmask_%A_%a.err" \
  "${CODE_DIR}/scripts/01_tempranillo36_nmask_array.sh")

JOB2=$(sbatch --parsable \
  --dependency="afterok:${JOB1}" \
  --kill-on-invalid-dep=yes \
  --export=ALL \
  --output="${SLURM_LOG_DIR}/02_nmask_ase_%j.out" \
  --error="${SLURM_LOG_DIR}/02_nmask_ase_%j.err" \
  "${CODE_DIR}/scripts/02_nmask_ase_and_qc.sh")

JOB3=$(sbatch --parsable \
  --dependency="afterany:${JOB0}:${JOB1}:${JOB2}" \
  --export=ALL,PIPELINE_MODE=full \
  --output="${SLURM_LOG_DIR}/03_collect_full_%j.out" \
  --error="${SLURM_LOG_DIR}/03_collect_full_%j.err" \
  "${CODE_DIR}/scripts/03_collect_code4_zip.sh")

cat > "${RUN_ROOT}/submitted_full_jobs.txt" <<EOF
SUBMITTED_UTC=$(date -u +%Y-%m-%dT%H:%M:%SZ)
RUN_ROOT=${RUN_ROOT}
JOB0_PREP_NMASK=${JOB0}
JOB1_TEMP36_NMASK_ARRAY=${JOB1}
JOB2_NMASK_ASE=${JOB2}
JOB3_COLLECT_FULL=${JOB3}
EOF

echo "Submitted successfully!"
cat "${RUN_ROOT}/submitted_full_jobs.txt"
echo ""
echo "Monitor anytime:"
echo "  bash ${CODE_DIR}/STATUS_CODE4_CERES.sh"
echo "Expected review ZIP (~45-55 MB) when COMPLETE:"
echo "  ${RUN_ROOT}/exports/CODE4_CERES_Tempranillo36_Nmask_v1.0.0_full_REVIEW.zip"
