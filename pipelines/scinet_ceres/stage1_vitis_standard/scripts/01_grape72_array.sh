#/usr/bin/env bash
#SBATCH --job-name=c3v102_rna
#SBATCH --account=${SLURM_ACCOUNT:-your_slurm_account}
#SBATCH --partition=ceres
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=02:00:00

set -euo pipefail
source "${RUN_ROOT}/project_v1.0.2.env"
source "${CODE_DIR}/scripts/load_tools.sh"

META="${CODE_DIR}/meta/grape72_samples.tsv"
REF_DIR="${RUN_ROOT}/ref"
OUT_BAM="${RUN_ROOT}/bams"
OUT_CNT="${RUN_ROOT}/counts"
OUT_LOG="${RUN_ROOT}/logs/align"
mkdir -p "${OUT_BAM}" "${OUT_CNT}" "${OUT_LOG}"

ROW_NUM=$((SLURM_ARRAY_TASK_ID + 1))
LINE=$(sed -n "${ROW_NUM}p" "${META}")
if [ -z "${LINE}" ]; then
  echo "ERROR: Empty metadata row for SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID}" >&2
  exit 1
fi

ERR=$(echo "${LINE}" | awk -F'\t' '{print $2}')
S3_URL=$(echo "${LINE}" | awk -F'\t' '{print $16}')
ENA_R1=$(echo "${LINE}" | awk -F'\t' '{print $17}')
ENA_R2=$(echo "${LINE}" | awk -F'\t' '{print $18}')

# Exact thread budget inside 8-CPU Slurm allocation (zero oversubscription)
THREADS=${SLURM_CPUS_PER_TASK:-8}
HISAT_T=$(( THREADS > 2 ? THREADS - 2 : 1 ))
SORT_T=$(( THREADS > 2 ? 2 : 1 ))

# Strict validation-based skip (checks exact 30,661 genes, sum==Assigned, exact ENA pair count, readable BAM)
if python3 "${CODE_DIR}/scripts/validate_outputs.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --check-single-rna "${ERR}" 2>/dev/null; then
  echo "[SKIP] Already validated complete: ${ERR} (task ${SLURM_ARRAY_TASK_ID})"
  exit 0
fi

WORK="${TMPDIR:-/tmp}/c3v102_${SLURM_ARRAY_JOB_ID:-local}_${SLURM_ARRAY_TASK_ID}_${ERR}"
mkdir -p "${WORK}"
trap 'rm -rf "${WORK}"' EXIT

t0=$(date +%s)
echo "[START] Task=${SLURM_ARRAY_TASK_ID} ERR=${ERR} Host=$(hostname) CPUs=${THREADS} (HISAT2=${HISAT_T}+sort=${SORT_T})"

# 1. Fetch paired-end reads: S3 + fasterq-dump together; if EITHER fails, clean fallback to ENA paired FASTQ
R1=""
R2=""
if curl -fsSL --retry 4 --retry-delay 5 -o "${WORK}/${ERR}.sra" "${S3_URL}" \
   && fasterq-dump "${WORK}/${ERR}.sra" -O "${WORK}" -t "${WORK}" -e "${THREADS}" --split-files --skip-technical \
   && [ -s "${WORK}/${ERR}_1.fastq" ] && [ -s "${WORK}/${ERR}_2.fastq" ]; then
  rm -f "${WORK}/${ERR}.sra"
  R1="${WORK}/${ERR}_1.fastq"
  R2="${WORK}/${ERR}_2.fastq"
  echo "[FETCH] Using AWS S3 + fasterq-dump for ${ERR}"
else
  echo "[WARN] S3 download or fasterq-dump failed for ${ERR}; falling back to ENA HTTPS paired FASTQ..."
  rm -f "${WORK}/${ERR}.sra" "${WORK}/${ERR}"*.fastq
  curl -fsSL --retry 5 --retry-delay 5 -o "${WORK}/${ERR}_1.fastq.gz" "${ENA_R1}"
  curl -fsSL --retry 5 --retry-delay 5 -o "${WORK}/${ERR}_2.fastq.gz" "${ENA_R2}"
  R1="${WORK}/${ERR}_1.fastq.gz"
  R2="${WORK}/${ERR}_2.fastq.gz"
  echo "[FETCH] Using ENA HTTPS paired FASTQ for ${ERR}"
fi

# 2. HISAT2 alignment on matched Ensembl 12X.52 reference (budget: HISAT_T + SORT_T = THREADS)
hisat2 -p "${HISAT_T}" --rna-strandness RF --dta \
  --known-splicesite-infile "${REF_DIR}/splicesites.txt" \
  -x "${REF_DIR}/vitis12x_ens52" \
  -1 "${R1}" -2 "${R2}" \
  --summary-file "${WORK}/${ERR}_hisat2.log" \
| samtools sort -@ "${SORT_T}" -m 2G -o "${WORK}/${ERR}.sorted.bam" -
rm -f "${R1}" "${R2}"
mv -f "${WORK}/${ERR}_hisat2.log" "${OUT_LOG}/${ERR}_hisat2.log"

# 3. Unfiltered gene-level read counting across ALL 30,661 CRIBI V1 genes (-s 2 = RF)
featureCounts -T "${THREADS}" -p --countReadPairs -s 2 -B -C \
  -a "${REF_DIR}/Vitis_vinifera.12X.52.gtf" \
  -o "${WORK}/${ERR}_counts.txt" \
  "${WORK}/${ERR}.sorted.bam"
mv -f "${WORK}/${ERR}_counts.txt" "${OUT_CNT}/${ERR}_counts.txt"
mv -f "${WORK}/${ERR}_counts.txt.summary" "${OUT_CNT}/${ERR}_counts.txt.summary"

# 4. Compact chr1,2,5,9 primary unique deduplicated BAM (budget: 2+2+1+2+1 = 8 threads exact)
samtools index -@ "${THREADS}" "${WORK}/${ERR}.sorted.bam"
samtools view -@ 2 -b -f 2 -F 2308 -q 30 "${WORK}/${ERR}.sorted.bam" 1 2 5 9 \
  | samtools collate -@ 2 -O -u - "${WORK}/col" \
  | samtools fixmate -@ 1 -m -u - - \
  | samtools sort -@ 2 -u - \
  | samtools markdup -@ 1 -r - "${WORK}/${ERR}_chr1259_dedup.bam"
samtools index -@ "${THREADS}" "${WORK}/${ERR}_chr1259_dedup.bam"
mv -f "${WORK}/${ERR}_chr1259_dedup.bam" "${OUT_BAM}/${ERR}_chr1259_dedup.bam"
mv -f "${WORK}/${ERR}_chr1259_dedup.bam.bai" "${OUT_BAM}/${ERR}_chr1259_dedup.bam.bai"

# 5. Immediate strict self-validation (fails task immediately if pairs/counts/BAM mismatch)
python3 "${CODE_DIR}/scripts/validate_outputs.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --check-single-rna "${ERR}"

t1=$(date +%s)
echo "[DONE] Task=${SLURM_ARRAY_TASK_ID} ERR=${ERR} validated OK in $((t1 - t0))s"
