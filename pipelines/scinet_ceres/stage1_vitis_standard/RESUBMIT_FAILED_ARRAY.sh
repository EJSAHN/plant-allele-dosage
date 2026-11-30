#/usr/bin/env bash
set -euo pipefail
PROJECT_ROOT="${PROJECT_ROOT:-$PWD/work}"
CODE_DIR="${PROJECT_ROOT}/code/CODE3_CERES_Grape72_WGS_v1.0.2"
RUN_ROOT="${PROJECT_ROOT}/runs/CODE3_CERES_v1.0.2"
SLURM_LOG_DIR="${RUN_ROOT}/logs/slurm"
source "${RUN_ROOT}/project_v1.0.2.env"
source "${CODE_DIR}/scripts/load_tools.sh"

MISSING_IDS=$(python3 "${CODE_DIR}/scripts/validate_outputs.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --list-missing-rna)

if [ -n "${MISSING_IDS}" ]; then
  echo "Resubmitting missing/invalid RNA-seq task IDs: ${MISSING_IDS}"
  JOB1=$(sbatch --parsable \
    --array="${MISSING_IDS}%12" \
    --export=ALL,PROJECT_ROOT="${PROJECT_ROOT}",CODE_DIR="${CODE_DIR}",RUN_ROOT="${RUN_ROOT}" \
    --output="${SLURM_LOG_DIR}/01_grape72_%A_%a.out" \
    --error="${SLURM_LOG_DIR}/01_grape72_%A_%a.err" \
    "${CODE_DIR}/scripts/01_grape72_array.sh")
  DEP2="--dependency=afterok:${JOB1} --kill-on-invalid-dep=yes"
  DEP3="--dependency=afterany:${JOB1}:"
  echo "  JOB1_RETRY=${JOB1}"
else
  echo "All 72/72 RNA-seq runs passed strict validation! Re-running Stage 2 & Stage 3 only."
  DEP2=""
  DEP3="--dependency=afterany:"
fi

JOB2=$(sbatch --parsable ${DEP2} \
  --export=ALL,PROJECT_ROOT="${PROJECT_ROOT}",CODE_DIR="${CODE_DIR}",RUN_ROOT="${RUN_ROOT}" \
  --output="${SLURM_LOG_DIR}/02_wgs_ase_%j.out" \
  --error="${SLURM_LOG_DIR}/02_wgs_ase_%j.err" \
  "${CODE_DIR}/scripts/02_wgs_and_joint_ase.sh")

JOB3=$(sbatch --parsable ${DEP3}${JOB2} \
  --export=ALL,PROJECT_ROOT="${PROJECT_ROOT}",CODE_DIR="${CODE_DIR}",RUN_ROOT="${RUN_ROOT}",PIPELINE_MODE=full \
  --output="${SLURM_LOG_DIR}/03_collect_full_%j.out" \
  --error="${SLURM_LOG_DIR}/03_collect_full_%j.err" \
  "${CODE_DIR}/scripts/03_collect_review_zip.sh")

echo "  JOB2_WGS_TWOPASS_ASE=${JOB2}"
echo "  JOB3_COLLECT_FULL=${JOB3}"
