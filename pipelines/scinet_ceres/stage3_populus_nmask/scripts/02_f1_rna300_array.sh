#/usr/bin/env bash
#SBATCH --job-name=c5v100_rna
#SBATCH --account=${SLURM_ACCOUNT:-your_slurm_account}
#SBATCH --partition=ceres
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=24G
#SBATCH --time=04:00:00

set -euo pipefail
source "${RUN_ROOT}/project_code5.env"
source "${CODE_DIR}/scripts/load_tools.sh"

META="${CODE_DIR}/meta/f1_rna300.tsv"
REF_DIR="${RUN_ROOT}/ref"
SNP_DIR="${RUN_ROOT}/parent_snps"
UNMASKED_FA="${REF_DIR}/pop_tri_v4_ensembl60.fa"
GTF="${REF_DIR}/Populus_trichocarpa.Pop_tri_v4.60.gtf"
SS="${REF_DIR}/splicesites.txt"
FC_STRAND=$(cat "${REF_DIR}/fc_strand.txt" | tr -d '[:space:]')

OUT_CNT="${RUN_ROOT}/counts"
OUT_ASE="${RUN_ROOT}/rna_ase"
OUT_LOG="${RUN_ROOT}/logs/align"
mkdir -p "${OUT_CNT}" "${OUT_ASE}" "${OUT_LOG}"

ROW_NUM=$((SLURM_ARRAY_TASK_ID + 1))
LINE=$(sed -n "${ROW_NUM}p" "${META}")
[ -n "${LINE}" ] || { echo "ERROR: Empty RNA row ${SLURM_ARRAY_TASK_ID}" >&2; exit 1; }

GENO=$(echo "${LINE}" | awk -F'\t' '{print $2}')
SRR=$(echo "${LINE}" | awk -F'\t' '{print $4}')
S3_URL=$(echo "${LINE}" | awk -F'\t' '{print $8}')
ENA_URL=$(echo "${LINE}" | awk -F'\t' '{print $9}')

if python3 "${CODE_DIR}/scripts/validate_code5.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --check-single-rna "${SRR}" 2>/dev/null; then
  echo "[SKIP] RNA already validated: ${SRR} (${GENO})"
  exit 0
fi

THREADS=${SLURM_CPUS_PER_TASK:-6}
HISAT_T=$(( THREADS > 2 ? THREADS - 2 : 1 ))
SORT_T=$(( THREADS > 2 ? 2 : 1 ))

WORK="${TMPDIR:-/tmp}/c5_rna_${SLURM_ARRAY_JOB_ID:-local}_${SLURM_ARRAY_TASK_ID}_${SRR}"
mkdir -p "${WORK}"
trap 'rm -rf "${WORK}"' EXIT

t0=$(date +%s)
echo "[START F1 RNA] Task=${SLURM_ARRAY_TASK_ID} SRR=${SRR} GENO=${GENO} FC_STRAND=${FC_STRAND} Host=$(hostname)"

IN_FQ=""
if curl -fsSL --retry 4 --retry-delay 5 -o "${WORK}/${SRR}.sra" "${S3_URL}" \
   && fasterq-dump "${WORK}/${SRR}.sra" -O "${WORK}" -t "${WORK}" -e "${THREADS}" --skip-technical \
   && [ -s "${WORK}/${SRR}.fastq" ]; then
  rm -f "${WORK}/${SRR}.sra"
  IN_FQ="${WORK}/${SRR}.fastq"
  echo "[FETCH] AWS S3 + fasterq-dump OK for ${SRR}"
else
  echo "[WARN] S3 failed for ${SRR}; falling back to ENA HTTPS..."
  rm -f "${WORK}/${SRR}.sra" "${WORK}/${SRR}.fastq"
  curl -fsSL --retry 5 --retry-delay 5 -o "${WORK}/${SRR}.fastq.gz" "${ENA_URL}"
  IN_FQ="${WORK}/${SRR}.fastq.gz"
  echo "[FETCH] ENA HTTPS OK for ${SRR}"
fi

# 1. Align SE 100-bp RNA-seq to N-masked Pop_tri_v4 HISAT2 index
hisat2 -p "${HISAT_T}" --dta \
  --known-splicesite-infile "${SS}" \
  -x "${REF_DIR}/pop_tri_v4_nmask" \
  -U "${IN_FQ}" \
  --summary-file "${WORK}/${SRR}_hisat2.log" \
| samtools sort -@ "${SORT_T}" -m 2G -o "${WORK}/${SRR}.sorted.bam" -
rm -f "${IN_FQ}"
mv -f "${WORK}/${SRR}_hisat2.log" "${OUT_LOG}/${SRR}_hisat2.log"

# 2. Gene expression counts using empirically detected strandness (single-end, NO -p)
featureCounts -T "${THREADS}" -s "${FC_STRAND}" \
  -a "${GTF}" \
  -o "${WORK}/${SRR}_counts.txt" \
  "${WORK}/${SRR}.sorted.bam"
mv -f "${WORK}/${SRR}_counts.txt" "${OUT_CNT}/${SRR}_counts.txt"
mv -f "${WORK}/${SRR}_counts.txt.summary" "${OUT_CNT}/${SRR}_counts.txt.summary"

# 3. Filter unique primary alignments (-F 2308 -q 30; NO coordinate markdup on single-end RNA-seq)
#    and extract N-masked parental allele counts at exonic species-diagnostic + mother-discriminating SNPs
#    CRITICAL: pass ORIGINAL UNMASKED FASTA to bcftools mpileup -f
samtools index -@ "${THREADS}" "${WORK}/${SRR}.sorted.bam"
samtools view -@ 2 -b -F 2308 -q 30 "${WORK}/${SRR}.sorted.bam" \
  1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 \
  -o "${WORK}/${SRR}_q30.bam"
rm -f "${WORK}/${SRR}.sorted.bam" "${WORK}/${SRR}.sorted.bam.bai"
samtools index -@ "${THREADS}" "${WORK}/${SRR}_q30.bam"

printf "1 1,19\n2 2,17,18\n3 3,14,15,16\n4 4,5,13\n5 6,11,12\n6 7,8,9,10\n" | xargs -n2 -P6 bash -c 'set -euo pipefail; bcftools mpileup -Ou -B -I --ignore-RG -f "$0" -r "$4" -T "$1/split_beds/grp_$3.bed" -q 30 -Q 20 -d 5000 --annotate FORMAT/AD "$2" 2>"$2.$3.err" | bcftools query -f "%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n" > "$2.$3.tsv"' "${UNMASKED_FA}" "${SNP_DIR}" "${WORK}/${SRR}_q30.bam"
cat "${WORK}/${SRR}_q30.bam".{1..6}.tsv | python3 "${CODE_DIR}/scripts/extract_poplar_rna_ase.py" --run-accession "${SRR}" --genotype "${GENO}" --exonic-diag-snps-gz "${SNP_DIR}/exonic_diag_snps.tsv.gz" --mother-diag-snps-gz "${SNP_DIR}/mother_diag_snps.tsv.gz" --out-gene-ase-gz "${WORK}/${SRR}_gene_ase.tsv.gz" --out-qc-json "${WORK}/${SRR}_rna_ase_qc.json"

mv -f "${WORK}/${SRR}_gene_ase.tsv.gz" "${OUT_ASE}/${SRR}_gene_ase.tsv.gz"
mv -f "${WORK}/${SRR}_rna_ase_qc.json" "${OUT_ASE}/${SRR}_rna_ase_qc.json"

python3 "${CODE_DIR}/scripts/validate_code5.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --check-single-rna "${SRR}"
echo "[DONE F1 RNA] Task=${SLURM_ARRAY_TASK_ID} SRR=${SRR} (${GENO}) OK in $(( $(date +%s) - t0 ))s"
