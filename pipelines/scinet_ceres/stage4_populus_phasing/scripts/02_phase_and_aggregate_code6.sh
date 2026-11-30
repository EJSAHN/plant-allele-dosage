#/usr/bin/env bash
#SBATCH --job-name=c6v100_phs
#SBATCH --account=${SLURM_ACCOUNT:-your_slurm_account}
#SBATCH --partition=ceres
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00

set -euo pipefail
source "${RUN_ROOT}/project_code6.env"
source "${CODE_DIR}/scripts/load_tools.sh"

MODE="${PIPELINE_MODE:-full}"
THREADS=${SLURM_CPUS_PER_TASK:-8}

t0=$(date +%s)
echo "[STAGE 2] Aggregating N-masked WGS + Full-Sib 4-Haplotype Phasing (mode=${MODE}, CPUs=${THREADS}) on $(hostname)..."

MISS_WGS=$(python3 "${CODE_DIR}/scripts/validate_code6.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --mode "${MODE}" --list-missing-wgs)
if [ -n "${MISS_WGS}" ]; then
  echo "ERROR: Missing or invalid N-masked F1 WGS task IDs: ${MISS_WGS}" >&2
  echo "Run RESUBMIT_FAILED_CODE6.sh before Stage 2." >&2
  exit 1
fi

echo "[STEP 2A] Running 2-pass diploid-normalized N-masked WGS aggregation & CODE5 event core DNA audit..."
set +e
python3 "${CODE_DIR}/scripts/aggregate_nmask_wgs_cnv.py" \
  --run-root "${RUN_ROOT}" \
  --code-dir "${CODE_DIR}" \
  --code5-run-root "${CODE5_RUN_ROOT}" \
  --mode "${MODE}"
AGG_RC=$?
set -e
if [ "${AGG_RC}" -ne 0 ]; then
  echo "[WARN] Stage 2A DNA-audit QC returned ${AGG_RC}; continuing to Stage 2B phasing (validator will report 2A status)." >&2
fi

if [ "${MODE}" = "full" ]; then
  echo "[STEP 2B] Running triploid-excluded LOTO-EM full-sib 4-haplotype phasing + 50/50 split-half CV across 19 chromosomes..."
  EXTRA_EXCL_ARG=()
  if [ -n "${EXCLUDE_LEARNING:-}" ]; then
    EXTRA_EXCL_ARG=(--exclude-learning "${EXCLUDE_LEARNING}")
  fi
  python3 "${CODE_DIR}/scripts/phase_fullsib_haplotypes.py" \
    --run-root "${RUN_ROOT}" \
    --code-dir "${CODE_DIR}" \
    --code5-run-root "${CODE5_RUN_ROOT}" \
    --ploidy-tsv "${RUN_ROOT}/aggregated/poplar100_wgs_ploidy.tsv" \
    --bin-size 250000 \
    --recomb-rate-per-mb 0.06 \
    --error-rate 0.005 \
    --workers "${THREADS}" \
    "${EXTRA_EXCL_ARG[@]}"
else
  echo "[STEP 2B SKIP] Smoke mode (n=2 trees): full-sib phasing requires full 100-tree population."
fi

echo "[STAGE 2 DONE] Elapsed=$(( $(date +%s) - t0 ))s"
