#/usr/bin/env bash
#SBATCH --job-name=c5v100_col
#SBATCH --account=${SLURM_ACCOUNT:-your_slurm_account}
#SBATCH --partition=ceres
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00

set -euo pipefail
source "${RUN_ROOT}/project_code5.env"
source "${CODE_DIR}/scripts/load_tools.sh"

MODE="${PIPELINE_MODE:-full}"
EXPORTS="${RUN_ROOT}/exports"
mkdir -p "${EXPORTS}"

VAL_JSON="${RUN_ROOT}/VALIDATION_REPORT_${MODE}.json"
STATUS_TXT="${RUN_ROOT}/STATUS_SUMMARY_${MODE}.txt"
OUT_ZIP="${EXPORTS}/${PKG_NAME}_${MODE}_REVIEW.zip"

set +e
python3 "${CODE_DIR}/scripts/validate_code5.py" \
  --run-root "${RUN_ROOT}" \
  --code-dir "${CODE_DIR}" \
  --mode "${MODE}" \
  --out-json "${VAL_JSON}"
VAL_RC=$?
set -e

STATUS="COMPLETE"
if [ "${VAL_RC}" -ne 0 ]; then
  STATUS="INCOMPLETE"
  if [ -f "${OUT_ZIP}" ]; then
    mkdir -p "${EXPORTS}/stale_previous_runs"
    mv -f "${OUT_ZIP}" "${EXPORTS}/stale_previous_runs/$(basename "${OUT_ZIP}").stale_$(date -u +%Y%m%dT%H%M%SZ)"
  fi
fi

STAGE="${TMPDIR:-/tmp}/c5v100_stage_${MODE}_${SLURM_JOB_ID:-local}"
rm -rf "${STAGE}"
mkdir -p "${STAGE}"/{meta,ref_qc,parent_qc,aggregated,align_logs,slurm_logs}
trap 'rm -rf "${STAGE}"' EXIT

cp -f "${RUN_ROOT}/project_code5.env" "${STAGE}/"
cp -f "${VAL_JSON}" "${STAGE}/"
cp -f "${CODE_DIR}/meta/"*.tsv "${STAGE}/meta/"

for f in ref_concordance_qc.json strandness_qc.json fc_strand.txt pop_tri_v4_genes.tsv.gz; do
  [ -f "${RUN_ROOT}/ref/${f}" ] && cp -f "${RUN_ROOT}/ref/${f}" "${STAGE}/ref_qc/"
done
for f in nmask_qc.json parent_snps_qc.json exonic_diag_snps_gene_summary.tsv.gz; do
  [ -f "${RUN_ROOT}/parent_snps/${f}" ] && cp -f "${RUN_ROOT}/parent_snps/${f}" "${STAGE}/parent_qc/"
done
cp -f "${RUN_ROOT}/parent_bams/"*_wgs_qc.json "${STAGE}/parent_qc/" 2>/dev/null || true
cp -f "${RUN_ROOT}/aggregated/"* "${STAGE}/aggregated/" 2>/dev/null || true

# Compact alignment summary table across all RNA runs (instead of 300 loose files, include both summary TSV + logs)
cp -f "${RUN_ROOT}/logs/align/"*_hisat2.log "${STAGE}/align_logs/" 2>/dev/null || true
cp -f "${RUN_ROOT}/counts/"*_counts.txt.summary "${STAGE}/align_logs/" 2>/dev/null || true
cp -f "${RUN_ROOT}/logs/slurm/"*.out "${STAGE}/slurm_logs/" 2>/dev/null || true
cp -f "${RUN_ROOT}/logs/slurm/"*.err "${STAGE}/slurm_logs/" 2>/dev/null || true

cat > "${STATUS_TXT}" <<EOF
PACKAGE=${PKG_NAME}
PIPELINE_MODE=${MODE}
SLURM_COLLECTOR_JOBID=${SLURM_JOB_ID:-local}
TIMESTAMP_UTC=$(date -u +%Y-%m-%dT%H:%M:%SZ)
RUN_ROOT=${RUN_ROOT}
STATUS=${STATUS}
EXIT_CODE=${VAL_RC}
EOF
cp -f "${STATUS_TXT}" "${STAGE}/"

TMP_ZIP="${EXPORTS}/.$(basename "${OUT_ZIP}").tmp"
rm -f "${TMP_ZIP}"
(cd "${STAGE}" && zip -qr "${TMP_ZIP}" .)
mv -f "${TMP_ZIP}" "${OUT_ZIP}"

ZIP_SHA=$(sha256sum "${OUT_ZIP}" | awk '{print $1}')
ZIP_SZ=$(ls -lh "${OUT_ZIP}" | awk '{print $5}')
{
  echo "UPLOAD_THIS_ZIP=${OUT_ZIP}"
  echo "ZIP_SHA256=${ZIP_SHA}"
  echo "ZIP_SIZE=${ZIP_SZ}"
} >> "${STATUS_TXT}"

cat "${STATUS_TXT}"
exit "${VAL_RC}"
