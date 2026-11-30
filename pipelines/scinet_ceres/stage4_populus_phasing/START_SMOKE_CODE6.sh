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

for p in \
  "${CODE5_RUN_ROOT}/parent_bams/SO598SL_chr1_19_dedup.bam" \
  "${CODE5_RUN_ROOT}/parent_bams/SO546SL_chr1_19_dedup.bam" \
  "${CODE5_RUN_ROOT}/parent_bams/SO361SL_chr1_19_dedup.bam" \
  "${CODE5_RUN_ROOT}/ref/pop_tri_v4_ensembl60.fa" \
  "${CODE5_RUN_ROOT}/ref/pop_tri_v4_nmask.fa" \
  "${CODE5_RUN_ROOT}/ref/pop_tri_v4_nmask.BUILD_COMPLETE" \
  "${CODE5_RUN_ROOT}/ref/pop_tri_v4_bins100k.bed" \
  "${CODE5_RUN_ROOT}/ref/pop_tri_v4_bins500k.bed" \
  "${CODE5_RUN_ROOT}/ref/pop_tri_v4_genes.tsv.gz" \
  "${CODE5_RUN_ROOT}/parent_snps/wgs_diag_snps.tsv.gz" \
  "${CODE5_RUN_ROOT}/aggregated/poplar100_cnv_calls.tsv" \
  "${CODE5_RUN_ROOT}/aggregated/poplar100_maternity_qc.tsv"; do
  [ -s "${p}" ] || { echo "ERROR: Missing required CODE5 file: ${p}" >&2; exit 1; }
done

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
echo "=== Submitting CODE6 Smoke Test (Stage 0 Testcross SNPs + 2 F1 N-Masked WGS + Audit) ==="

JOB0=$(sbatch --parsable --account="${SLURM_ACCOUNT}" --export=ALL --output="${SLURM_LOG_DIR}/00_tc_%j.out" --error="${SLURM_LOG_DIR}/00_tc_%j.err" "${CODE_DIR}/scripts/00_call_testcross_snps.sh")
JOB1=$(sbatch --parsable --account="${SLURM_ACCOUNT}" --array=1-2 --dependency="afterok:${JOB0}" --kill-on-invalid-dep=yes --export=ALL --output="${SLURM_LOG_DIR}/01_wgs_smk_%A_%a.out" --error="${SLURM_LOG_DIR}/01_wgs_smk_%A_%a.err" "${CODE_DIR}/scripts/01_f1_wgs100_nmask_array.sh")
JOB2=$(sbatch --parsable --account="${SLURM_ACCOUNT}" --dependency="afterok:${JOB1}" --kill-on-invalid-dep=yes --export=ALL,PIPELINE_MODE=smoke --output="${SLURM_LOG_DIR}/02_phase_smk_%j.out" --error="${SLURM_LOG_DIR}/02_phase_smk_%j.err" "${CODE_DIR}/scripts/02_phase_and_aggregate_code6.sh")
JOB3=$(sbatch --parsable --account="${SLURM_ACCOUNT}" --dependency="afterany:${JOB0}:${JOB1}:${JOB2}" --export=ALL,PIPELINE_MODE=smoke --output="${SLURM_LOG_DIR}/03_col_smk_%j.out" --error="${SLURM_LOG_DIR}/03_col_smk_%j.err" "${CODE_DIR}/scripts/03_validate_and_collect_code6.sh")

cat > "${RUN_ROOT}/submitted_smoke_jobs.txt" <<EOF
SUBMITTED_UTC=$(date -u +%Y-%m-%dT%H:%M:%SZ)
RUN_ROOT=${RUN_ROOT}
CODE5_RUN_ROOT=${CODE5_RUN_ROOT}
JOB0_TESTCROSS_SNPS=${JOB0}
JOB1_F1_WGS2_NMASK=${JOB1}
JOB2_PHASE_SMOKE=${JOB2}
JOB3_COLLECT_SMOKE=${JOB3}
EOF

echo "Smoke pipeline submitted!"
cat "${RUN_ROOT}/submitted_smoke_jobs.txt"
