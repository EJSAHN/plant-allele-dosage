#/usr/bin/env bash
#SBATCH --job-name=c3v102_col
#SBATCH --account=${SLURM_ACCOUNT:-your_slurm_account}
#SBATCH --partition=ceres
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00

set -euo pipefail
source "${RUN_ROOT}/project_v1.0.2.env"
source "${CODE_DIR}/scripts/load_tools.sh"

MODE="${PIPELINE_MODE:-full}"
EXPORT_DIR="${RUN_ROOT}/exports"
mkdir -p "${EXPORT_DIR}"

VAL_JSON="${RUN_ROOT}/VALIDATION_REPORT_${MODE}.json"
set +e
python3 "${CODE_DIR}/scripts/validate_outputs.py" \
  --run-root "${RUN_ROOT}" \
  --code-dir "${CODE_DIR}" \
  --mode "${MODE}" \
  --out-json "${VAL_JSON}"
VAL_RC=$?
set -e

REVIEW_ZIP="${EXPORT_DIR}/CODE3_CERES_Grape72_WGS_v1.0.2_${MODE}_REVIEW.zip"
DIAG_ZIP="${EXPORT_DIR}/CODE3_CERES_Grape72_WGS_v1.0.2_${MODE}_DIAGNOSTIC_INCOMPLETE.zip"

if [ "${VAL_RC}" -eq 0 ]; then
  STATUS="COMPLETE"
  ZIP_OUT="${REVIEW_ZIP}"
  rm -f "${DIAG_ZIP}"
else
  STATUS="INCOMPLETE_CHECK_LOGS"
  ZIP_OUT="${DIAG_ZIP}"
  # Quarantine any stale prior REVIEW.zip so exports/ never presents an outdated success ZIP after a failed run
  if [ -f "${REVIEW_ZIP}" ]; then
    mkdir -p "${EXPORT_DIR}/stale_previous_runs"
    mv -f "${REVIEW_ZIP}" "${EXPORT_DIR}/stale_previous_runs/$(basename "${REVIEW_ZIP}" .zip)_stale_$(date -u +%Y%m%dT%H%M%SZ).zip"
  fi
fi
rm -f "${ZIP_OUT}"

STATUS_FILE="${RUN_ROOT}/STATUS_SUMMARY_${MODE}.txt"
{
  echo "PACKAGE=CODE3_CERES_Grape72_WGS_v1.0.2"
  echo "PIPELINE_MODE=${MODE}"
  echo "SLURM_COLLECTOR_JOBID=${SLURM_JOB_ID:-local}"
  echo "TIMESTAMP_UTC=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "RUN_ROOT=${RUN_ROOT}"
  echo "STATUS=${STATUS}"
  echo "EXIT_CODE=${VAL_RC}"
} > "${STATUS_FILE}"

STAGE_TMP="${TMPDIR:-/tmp}/c3v102_zip_${SLURM_JOB_ID:-local}_${MODE}"
rm -rf "${STAGE_TMP}"
mkdir -p "${STAGE_TMP}/counts" "${STAGE_TMP}/align_logs" "${STAGE_TMP}/ase_joint" "${STAGE_TMP}/slurm_logs" "${STAGE_TMP}/meta" "${STAGE_TMP}/ref_qc"

cp -f "${STATUS_FILE}" "${VAL_JSON}" "${RUN_ROOT}/project_v1.0.2.env" "${STAGE_TMP}/" 2>/dev/null || true
cp -f "${CODE_DIR}/meta/grape72_samples.tsv" "${CODE_DIR}/meta/wgs2_samples.tsv" "${STAGE_TMP}/meta/" 2>/dev/null || true
[ -f "${RUN_ROOT}/ref/ref_concordance_qc.json" ] && cp -f "${RUN_ROOT}/ref/ref_concordance_qc.json" "${STAGE_TMP}/ref_qc/"
[ -d "${RUN_ROOT}/counts" ] && cp -f "${RUN_ROOT}/counts/"*_counts.txt "${RUN_ROOT}/counts/"*_counts.txt.summary "${STAGE_TMP}/counts/" 2>/dev/null || true
[ -d "${RUN_ROOT}/logs/align" ] && cp -f "${RUN_ROOT}/logs/align/"*_hisat2.log "${STAGE_TMP}/align_logs/" 2>/dev/null || true
[ -d "${RUN_ROOT}/ase_joint" ] && cp -f "${RUN_ROOT}/ase_joint/"* "${STAGE_TMP}/ase_joint/" 2>/dev/null || true
[ -d "${RUN_ROOT}/logs/slurm" ] && cp -f "${RUN_ROOT}/logs/slurm/"*.out "${RUN_ROOT}/logs/slurm/"*.err "${STAGE_TMP}/slurm_logs/" 2>/dev/null || true

(cd "${STAGE_TMP}" && zip -qr "${ZIP_OUT}" .)
rm -rf "${STAGE_TMP}"

SHA=$(sha256sum "${ZIP_OUT}" | awk '{print $1}')
{
  echo "UPLOAD_THIS_ZIP=${ZIP_OUT}"
  echo "ZIP_SHA256=${SHA}"
  echo "ZIP_SIZE=$(du -h "${ZIP_OUT}" | awk '{print $1}')"
} >> "${STATUS_FILE}"

cat "${STATUS_FILE}"
exit "${VAL_RC}"
