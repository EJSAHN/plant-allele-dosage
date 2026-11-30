#!/usr/bin/env bash
set -euo pipefail

SLURM_ACCOUNT="${SLURM_ACCOUNT:-${SBATCH_ACCOUNT:-}}"
: "${SLURM_ACCOUNT:?Set SLURM_ACCOUNT (or SBATCH_ACCOUNT) before submitting Slurm jobs}"

PROJECT_ROOT="${PROJECT_ROOT:-$PWD/work}"
PKG_NAME="CODE6_CERES_Populus_Haplotype_Phasing_v1.0.0"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CODE_DIR="${CODE_DIR:-${SCRIPT_DIR}}"
RUN_ROOT="${PROJECT_ROOT}/runs/CODE6_CERES_Populus_Phasing_v1.0.0"
CODE5_RUN_ROOT="${CODE5_RUN_ROOT:-${PROJECT_ROOT}/runs/CODE5_CERES_Populus_v1.0.0}"
SLURM_LOG_DIR="${RUN_ROOT}/logs/slurm"

# Pre-flight verification of required read-only CODE5 inputs
echo "=== Pre-flight Check of Required CODE5 Inputs (${CODE5_RUN_ROOT}) ==="
REQ_INPUTS=(
  "${CODE5_RUN_ROOT}/parent_bams/SO598SL_chr1_19_dedup.bam"
  "${CODE5_RUN_ROOT}/parent_bams/SO546SL_chr1_19_dedup.bam"
  "${CODE5_RUN_ROOT}/parent_bams/SO361SL_chr1_19_dedup.bam"
  "${CODE5_RUN_ROOT}/ref/pop_tri_v4_ensembl60.fa"
  "${CODE5_RUN_ROOT}/ref/pop_tri_v4_nmask.fa"
  "${CODE5_RUN_ROOT}/ref/pop_tri_v4_nmask.BUILD_COMPLETE"
  "${CODE5_RUN_ROOT}/ref/pop_tri_v4_bins100k.bed"
  "${CODE5_RUN_ROOT}/ref/pop_tri_v4_bins500k.bed"
  "${CODE5_RUN_ROOT}/ref/pop_tri_v4_genes.tsv.gz"
  "${CODE5_RUN_ROOT}/parent_snps/wgs_diag_snps.tsv.gz"
  "${CODE5_RUN_ROOT}/aggregated/poplar100_cnv_calls.tsv"
  "${CODE5_RUN_ROOT}/aggregated/poplar100_maternity_qc.tsv"
)
for p in "${REQ_INPUTS[@]}"; do
  [ -s "${p}" ] || { echo "ERROR: Missing required CODE5 file: ${p}" >&2; exit 1; }
done
echo "  [OK] All 12 required CODE5 inputs verified present and non-empty."

mkdir -p "${RUN_ROOT}" "${SLURM_LOG_DIR}" "${RUN_ROOT}/exports"

cat > "${RUN_ROOT}/project_code6.env" <<EOF
export PROJECT_ROOT="${PROJECT_ROOT}"
export PKG_NAME="${PKG_NAME}"
export CODE_DIR="${CODE_DIR}"
export RUN_ROOT="${RUN_ROOT}"
export CODE5_RUN_ROOT="${CODE5_RUN_ROOT}"
EOF

export PROJECT_ROOT PKG_NAME CODE_DIR RUN_ROOT CODE5_RUN_ROOT
source "${CODE_DIR}/scripts/load_tools.sh" --check

echo ""
echo "=== Submitting CODE6 Full Populus 4-Haplotype Phasing + N-Masked WGS Audit Pipeline ==="
echo "  Stage 0: Parental pseudo-testcross SNP calling (chr 1-19, 16 CPUs, ~10-12 min)"
echo "  Stage 1: 100 F1 WGS N-masked HISAT2 alignment & quantification (1-100%32, ~5 min)"
echo "  Stage 2: 2-pass diploid WGS audit + zero-leakage LOTO-EM phasing + 50/50 split-half CV (~2-4 min)"
echo "  Stage 3: Strict validation & compact review ZIP collection (~1 min)"

JOB0=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
  --export=ALL \
  --output="${SLURM_LOG_DIR}/00_tc_%j.out" \
  --error="${SLURM_LOG_DIR}/00_tc_%j.err" \
  "${CODE_DIR}/scripts/00_call_testcross_snps.sh")

JOB1=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
  --array=1-100%32 \
  --dependency="afterok:${JOB0}" \
  --kill-on-invalid-dep=yes \
  --export=ALL \
  --output="${SLURM_LOG_DIR}/01_wgs100_%A_%a.out" \
  --error="${SLURM_LOG_DIR}/01_wgs100_%A_%a.err" \
  "${CODE_DIR}/scripts/01_f1_wgs100_nmask_array.sh")

JOB2=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
  --dependency="afterok:${JOB1}" \
  --kill-on-invalid-dep=yes \
  --export=ALL,PIPELINE_MODE=full \
  --output="${SLURM_LOG_DIR}/02_phase_%j.out" \
  --error="${SLURM_LOG_DIR}/02_phase_%j.err" \
  "${CODE_DIR}/scripts/02_phase_and_aggregate_code6.sh")

JOB3=$(sbatch --parsable --account="${SLURM_ACCOUNT}" \
  --dependency="afterany:${JOB0}:${JOB1}:${JOB2}" \
  --export=ALL,PIPELINE_MODE=full \
  --output="${SLURM_LOG_DIR}/03_col_full_%j.out" \
  --error="${SLURM_LOG_DIR}/03_col_full_%j.err" \
  "${CODE_DIR}/scripts/03_validate_and_collect_code6.sh")

cat > "${RUN_ROOT}/submitted_full_jobs.txt" <<EOF
SUBMITTED_UTC=$(date -u +%Y-%m-%dT%H:%M:%SZ)
RUN_ROOT=${RUN_ROOT}
CODE5_RUN_ROOT=${CODE5_RUN_ROOT}
JOB0_TESTCROSS_SNPS=${JOB0}
JOB1_F1_WGS100_NMASK=${JOB1}
JOB2_PHASE_AND_AGG=${JOB2}
JOB3_COLLECT_FULL=${JOB3}
EOF

echo ""
echo "Submitted successfully!"
cat "${RUN_ROOT}/submitted_full_jobs.txt"
echo ""
echo "Monitor anytime:"
echo "  bash ${CODE_DIR}/STATUS_CODE6_CERES.sh"
echo "If any F1 WGS array task fails due to transient network error, recover cleanly with:"
echo "  bash ${CODE_DIR}/RESUBMIT_FAILED_CODE6.sh"
echo "Expected review ZIP (~15-25 MB) when COMPLETE:"
echo "  ${RUN_ROOT}/exports/${PKG_NAME}_full_REVIEW.zip"
