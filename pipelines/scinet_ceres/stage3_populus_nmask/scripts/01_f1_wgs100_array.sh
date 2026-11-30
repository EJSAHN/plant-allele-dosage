#/usr/bin/env bash
#SBATCH --job-name=c5v100_wgs
#SBATCH --account=${SLURM_ACCOUNT:-your_slurm_account}
#SBATCH --partition=ceres
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=01:00:00

set -euo pipefail
source "${RUN_ROOT}/project_code5.env"
source "${CODE_DIR}/scripts/load_tools.sh"

META="${CODE_DIR}/meta/f1_wgs100.tsv"
REF_FA="${RUN_ROOT}/ref/pop_tri_v4_ensembl60.fa"
GENES_GZ="${RUN_ROOT}/ref/pop_tri_v4_genes.tsv.gz"
BINS100="${RUN_ROOT}/ref/pop_tri_v4_bins100k.bed"
BINS500="${RUN_ROOT}/ref/pop_tri_v4_bins500k.bed"
WGS_SNPS_GZ="${RUN_ROOT}/parent_snps/wgs_diag_snps.tsv.gz"
WGS_SNPS_BED="${RUN_ROOT}/parent_snps/wgs_diag_snps.bed"
OUT_DIR="${RUN_ROOT}/wgs_f1"
mkdir -p "${OUT_DIR}"

ROW_NUM=$((SLURM_ARRAY_TASK_ID + 1))
LINE=$(sed -n "${ROW_NUM}p" "${META}")
[ -n "${LINE}" ] || { echo "ERROR: Empty F1 WGS row ${SLURM_ARRAY_TASK_ID}" >&2; exit 1; }

GENO=$(echo "${LINE}" | awk -F'\t' '{print $2}')
ACCS_STR=$(echo "${LINE}" | awk -F'\t' '{print $3}')
S3_STR=$(echo "${LINE}" | awk -F'\t' '{print $5}')
ENA_STR=$(echo "${LINE}" | awk -F'\t' '{print $6}')

if python3 "${CODE_DIR}/scripts/validate_code5.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --check-single-wgs "${GENO}" 2>/dev/null; then
  echo "[SKIP] F1 WGS already validated: ${GENO}"
  exit 0
fi

THREADS=${SLURM_CPUS_PER_TASK:-4}
WORK="${TMPDIR:-/tmp}/c5_wgs_${SLURM_ARRAY_JOB_ID:-local}_${SLURM_ARRAY_TASK_ID}_${GENO}"
mkdir -p "${WORK}"
trap 'rm -rf "${WORK}"' EXIT

t0=$(date +%s)
echo "[START F1 WGS] Task=${SLURM_ARRAY_TASK_ID} GENO=${GENO} ACCS=${ACCS_STR} Host=$(hostname)"

IFS=';' read -r -a ACCS <<< "${ACCS_STR}"
IFS=';' read -r -a S3S <<< "${S3_STR}"
IFS=';' read -r -a ENAS <<< "${ENA_STR}"

FQS=()
for idx in "${!ACCS[@]}"; do
  SRR="${ACCS[$idx]}"
  S3U="${S3S[$idx]}"
  ENAU="${ENAS[$idx]}"
  if curl -fsSL --retry 4 --retry-delay 5 -o "${WORK}/${SRR}.sra" "${S3U}" \
     && fasterq-dump "${WORK}/${SRR}.sra" -O "${WORK}" -t "${WORK}" -e "${THREADS}" --skip-technical \
     && [ -s "${WORK}/${SRR}.fastq" ]; then
    rm -f "${WORK}/${SRR}.sra"
    FQS+=("${WORK}/${SRR}.fastq")
  else
    echo "[WARN] S3 failed for ${SRR}; falling back to ENA HTTPS..."
    rm -f "${WORK}/${SRR}.sra" "${WORK}/${SRR}.fastq"
    curl -fsSL --retry 5 --retry-delay 5 -o "${WORK}/${SRR}.fastq.gz" "${ENAU}"
    FQS+=("${WORK}/${SRR}.fastq.gz")
  fi
done

# Concatenate if >1 run (e.g. GWR_100_69) and align SE F1 WGS with minimap2 -ax sr
if [ "${#FQS[@]}" -eq 1 ]; then
  IN_FQ="${FQS[0]}"
  minimap2 -ax sr -t "${THREADS}" "${REF_FA}" "${IN_FQ}" \
    | samtools view -@ 1 -b -F 2308 -q 20 - \
    | samtools sort -@ 2 -m 1G -o "${WORK}/${GENO}.sorted.bam" -
else
  {
    for f in "${FQS[@]}"; do
      if [[ "${f}" == *.gz ]]; then gzip -dc "${f}"; else cat "${f}"; fi
    done
  } | minimap2 -ax sr -t "${THREADS}" "${REF_FA}" - \
    | samtools view -@ 1 -b -F 2308 -q 20 - \
    | samtools sort -@ 2 -m 1G -o "${WORK}/${GENO}.sorted.bam" -
fi
rm -f "${FQS[@]}"
samtools index -@ "${THREADS}" "${WORK}/${GENO}.sorted.bam"

python3 "${CODE_DIR}/scripts/quantify_f1_wgs.py" \
  --genotype "${GENO}" \
  --bam "${WORK}/${GENO}.sorted.bam" \
  --unmasked-fa "${REF_FA}" \
  --genes-gz "${GENES_GZ}" \
  --bins100k-bed "${BINS100}" \
  --bins500k-bed "${BINS500}" \
  --wgs-diag-snps-gz "${WGS_SNPS_GZ}" \
  --wgs-diag-snps-bed "${WGS_SNPS_BED}" \
  --out-prefix "${WORK}/${GENO}"

for suf in _bins100k.tsv.gz _bins500k.tsv.gz _genes.tsv.gz _wgs_qc.json; do
  mv -f "${WORK}/${GENO}${suf}" "${OUT_DIR}/${GENO}${suf}"
done

python3 "${CODE_DIR}/scripts/validate_code5.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --check-single-wgs "${GENO}"
echo "[DONE F1 WGS] Task=${SLURM_ARRAY_TASK_ID} GENO=${GENO} OK in $(( $(date +%s) - t0 ))s"
