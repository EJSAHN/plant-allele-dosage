#/usr/bin/env bash
#SBATCH --job-name=c5v100_agg
#SBATCH --account=${SLURM_ACCOUNT:-your_slurm_account}
#SBATCH --partition=ceres
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00

set -euo pipefail
source "${RUN_ROOT}/project_code5.env"
source "${CODE_DIR}/scripts/load_tools.sh"

MODE="${PIPELINE_MODE:-full}"
echo "[STAGE 3] Aggregating CODE5 Populus results (mode=${MODE}) on $(hostname)..."

MISS_WGS=$(python3 "${CODE_DIR}/scripts/validate_code5.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --mode "${MODE}" --list-missing-wgs)
if [ -n "${MISS_WGS}" ]; then
  echo "ERROR: Missing or invalid F1 WGS task IDs: ${MISS_WGS}" >&2
  echo "Run RESUBMIT_FAILED_CODE5.sh before Stage 3." >&2
  exit 1
fi

MISS_RNA=$(python3 "${CODE_DIR}/scripts/validate_code5.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --mode "${MODE}" --list-missing-rna)
if [ -n "${MISS_RNA}" ]; then
  echo "ERROR: Missing or invalid F1 RNA task IDs: ${MISS_RNA}" >&2
  echo "Run RESUBMIT_FAILED_CODE5.sh before Stage 3." >&2
  exit 1
fi

python3 "${CODE_DIR}/scripts/aggregate_poplar_code5.py" \
  --run-root "${RUN_ROOT}" \
  --code-dir "${CODE_DIR}" \
  --mode "${MODE}"

echo "[STAGE 3 DONE] Aggregated Populus dosage + expression + N-masked ASE tables ready."
