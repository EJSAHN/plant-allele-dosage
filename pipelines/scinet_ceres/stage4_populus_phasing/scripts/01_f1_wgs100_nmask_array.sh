#/usr/bin/env bash
#SBATCH --job-name=c6v100_wgs
#SBATCH --account=${SLURM_ACCOUNT:-your_slurm_account}
#SBATCH --partition=ceres
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=01:00:00

set -euo pipefail
source "${RUN_ROOT}/project_code6.env"
source "${CODE_DIR}/scripts/load_tools.sh"

META="${CODE_DIR}/meta/f1_wgs100.tsv"
C5_REF="${CODE5_RUN_ROOT}/ref"
C5_SNPS="${CODE5_RUN_ROOT}/parent_snps"
TC_DIR="${RUN_ROOT}/testcross_snps"

UNMASKED_FA="${C5_REF}/pop_tri_v4_ensembl60.fa"
NMASK_HT2="${C5_REF}/pop_tri_v4_nmask"
GENES_GZ="${C5_REF}/pop_tri_v4_genes.tsv.gz"
BINS100="${C5_REF}/pop_tri_v4_bins100k.bed"
BINS500="${C5_REF}/pop_tri_v4_bins500k.bed"
WGS_DIAG_GZ="${C5_SNPS}/wgs_diag_snps.tsv.gz"
MAT_TC_GZ="${TC_DIR}/mat_testcross_snps.tsv.gz"
PAT_TC_GZ="${TC_DIR}/pat_testcross_snps.tsv.gz"
SPLIT_DIR="${TC_DIR}/wgs_split_beds"

OUT_DIR="${RUN_ROOT}/wgs_f1_nmask"
LOG_DIR="${RUN_ROOT}/logs/align"
mkdir -p "${OUT_DIR}" "${LOG_DIR}"

ROW_NUM=$((SLURM_ARRAY_TASK_ID + 1))
LINE=$(sed -n "${ROW_NUM}p" "${META}")
[ -n "${LINE}" ] || { echo "ERROR: Empty F1 WGS row ${SLURM_ARRAY_TASK_ID}" >&2; exit 1; }

GENO=$(echo "${LINE}" | awk -F'\t' '{print $2}')
ACCS_STR=$(echo "${LINE}" | awk -F'\t' '{print $3}')
EXP_READS=$(echo "${LINE}" | awk -F'\t' '{print $4}')
S3_STR=$(echo "${LINE}" | awk -F'\t' '{print $5}')
ENA_STR=$(echo "${LINE}" | awk -F'\t' '{print $6}')

if python3 "${CODE_DIR}/scripts/validate_code6.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --check-single-wgs "${GENO}" 2>/dev/null; then
  echo "[SKIP] N-masked F1 WGS already validated: ${GENO}"
  exit 0
fi

THREADS=${SLURM_CPUS_PER_TASK:-4}
HISAT_T=$(( THREADS > 1 ? THREADS - 1 : 1 ))

WORK="${TMPDIR:-/tmp}/c6_wgs_${SLURM_ARRAY_JOB_ID:-local}_${SLURM_ARRAY_TASK_ID}_${GENO}"
mkdir -p "${WORK}"
trap 'rm -rf "${WORK}"' EXIT

t0=$(date +%s)
echo "[START C6 F1 WGS] Task=${SLURM_ARRAY_TASK_ID} GENO=${GENO} ACCS=${ACCS_STR} EXP_READS=${EXP_READS} Host=$(hostname)"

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

FQ_CSV=$(IFS=,; echo "${FQS[*]}")

# 1. Align SE F1 WGS reads to the N-masked Pop_tri_v4 HISAT2 genomic index (--no-spliced-alignment)
#    Strictly retain unique primary alignments on chr 1-19 (-F 2308 -q 30; HISAT2 unique MAPQ=60)
hisat2 -p "${HISAT_T}" --no-spliced-alignment \
  -x "${NMASK_HT2}" \
  -U "${FQ_CSV}" \
  --summary-file "${WORK}/${GENO}_hisat2.log" \
| samtools view -@ 1 -b -F 2308 -q 30 - \
| samtools sort -@ 2 -m 1G -o "${WORK}/${GENO}.sorted.bam" -
rm -f "${FQS[@]}"
samtools index -@ "${THREADS}" "${WORK}/${GENO}.sorted.bam"
mv -f "${WORK}/${GENO}_hisat2.log" "${LOG_DIR}/${GENO}_hisat2.log"

# 2. Single-pass 4-way parallel bcftools mpileup across union target SNPs
#    CRITICAL: pass ORIGINAL UNMASKED FASTA to bcftools mpileup -f
printf "1 1,14,15,19\n2 2,6,16,18\n3 3,5,10,12,17\n4 4,7,8,9,11,13\n" \
| xargs -n2 -P4 bash -c 'set -euo pipefail; bcftools mpileup -Ou -B -I --ignore-RG -f "$0" -r "$4" -T "$1/grp_$3.bed" -q 30 -Q 20 -d 200 --annotate FORMAT/AD "$2" 2>"$2.$3.err" | bcftools query -f "%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n" > "$2.$3.tsv"' \
  "${UNMASKED_FA}" "${SPLIT_DIR}" "${WORK}/${GENO}.sorted.bam"

# 3. Quantify unbiased N-masked 100k/500k bins, genes, species-diagnostic alleles, & testcross SNP counts
cat "${WORK}/${GENO}.sorted.bam".{1..4}.tsv \
| python3 "${CODE_DIR}/scripts/quantify_f1_wgs_code6.py" \
    --genotype "${GENO}" \
    --expected-reads "${EXP_READS}" \
    --hisat2-log "${LOG_DIR}/${GENO}_hisat2.log" \
    --bam "${WORK}/${GENO}.sorted.bam" \
    --genes-gz "${GENES_GZ}" \
    --bins100k-bed "${BINS100}" \
    --bins500k-bed "${BINS500}" \
    --wgs-diag-snps-gz "${WGS_DIAG_GZ}" \
    --mat-tc-snps-gz "${MAT_TC_GZ}" \
    --pat-tc-snps-gz "${PAT_TC_GZ}" \
    --out-prefix "${WORK}/${GENO}"

for suf in _bins100k.tsv.gz _bins500k.tsv.gz _genes.tsv.gz _mat_tc.tsv.gz _pat_tc.tsv.gz _wgs_nmask_qc.json; do
  mv -f "${WORK}/${GENO}${suf}" "${OUT_DIR}/${GENO}${suf}"
done

python3 "${CODE_DIR}/scripts/validate_code6.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --check-single-wgs "${GENO}"
echo "[DONE C6 F1 WGS] Task=${SLURM_ARRAY_TASK_ID} GENO=${GENO} OK in $(( $(date +%s) - t0 ))s"
