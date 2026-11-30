#/usr/bin/env bash
#SBATCH --job-name=c5v100_par
#SBATCH --account=${SLURM_ACCOUNT:-your_slurm_account}
#SBATCH --partition=ceres
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=32G
#SBATCH --time=02:30:00

set -euo pipefail
source "${RUN_ROOT}/project_code5.env"
source "${CODE_DIR}/scripts/load_tools.sh"

META="${CODE_DIR}/meta/parent_wgs3.tsv"
REF_FA="${RUN_ROOT}/ref/pop_tri_v4_ensembl60.fa"
OUT_DIR="${RUN_ROOT}/parent_bams"
mkdir -p "${OUT_DIR}"

ROW_NUM=$((SLURM_ARRAY_TASK_ID + 1))
LINE=$(sed -n "${ROW_NUM}p" "${META}")
[ -n "${LINE}" ] || { echo "ERROR: Empty parent row ${SLURM_ARRAY_TASK_ID}" >&2; exit 1; }

PID=$(echo "${LINE}" | awk -F'\t' '{print $2}')
ROLE=$(echo "${LINE}" | awk -F'\t' '{print $3}')
ACCS_STR=$(echo "${LINE}" | awk -F'\t' '{print $4}')
EXP_PAIRS=$(echo "${LINE}" | awk -F'\t' '{print $5}')
S3_STR=$(echo "${LINE}" | awk -F'\t' '{print $6}')
R1_STR=$(echo "${LINE}" | awk -F'\t' '{print $7}')
R2_STR=$(echo "${LINE}" | awk -F'\t' '{print $8}')

if python3 "${CODE_DIR}/scripts/validate_code5.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --check-single-parent "${PID}" 2>/dev/null; then
  echo "[SKIP] Parent WGS already validated: ${PID}"
  exit 0
fi

THREADS=${SLURM_CPUS_PER_TASK:-12}
MM2_T=$(( THREADS > 4 ? THREADS - 4 : 1 ))
WORK="${TMPDIR:-/tmp}/c5_par_${SLURM_ARRAY_JOB_ID:-local}_${PID}"
mkdir -p "${WORK}"
trap 'rm -rf "${WORK}"' EXIT

t0=$(date +%s)
echo "[START PARENT] PID=${PID} (${ROLE}) ACCS=${ACCS_STR} Host=$(hostname) CPUs=${THREADS}"

IFS=';' read -r -a ACCS <<< "${ACCS_STR}"
IFS=';' read -r -a S3S <<< "${S3_STR}"
IFS=';' read -r -a R1S <<< "${R1_STR}"
IFS=';' read -r -a R2S <<< "${R2_STR}"

RAW_BAMS=()
for idx in "${!ACCS[@]}"; do
  SRR="${ACCS[$idx]}"
  S3U="${S3S[$idx]}"
  E1U="${R1S[$idx]}"
  E2U="${R2S[$idx]}"
  echo "[FETCH] Parent ${PID} run ${SRR}..."
  R1=""
  R2=""
  if curl -fsSL --retry 4 --retry-delay 5 -o "${WORK}/${SRR}.sra" "${S3U}" \
     && fasterq-dump "${WORK}/${SRR}.sra" -O "${WORK}" -t "${WORK}" -e "${THREADS}" --split-files --skip-technical \
     && [ -s "${WORK}/${SRR}_1.fastq" ] && [ -s "${WORK}/${SRR}_2.fastq" ]; then
    rm -f "${WORK}/${SRR}.sra"
    R1="${WORK}/${SRR}_1.fastq"
    R2="${WORK}/${SRR}_2.fastq"
    echo "[FETCH OK] AWS S3 + fasterq-dump for ${SRR}"
  else
    echo "[WARN] S3 failed for ${SRR}; falling back to ENA HTTPS..."
    rm -f "${WORK}/${SRR}.sra" "${WORK}/${SRR}"*.fastq
    curl -fsSL --retry 5 --retry-delay 5 -o "${WORK}/${SRR}_1.fastq.gz" "${E1U}"
    curl -fsSL --retry 5 --retry-delay 5 -o "${WORK}/${SRR}_2.fastq.gz" "${E2U}"
    R1="${WORK}/${SRR}_1.fastq.gz"
    R2="${WORK}/${SRR}_2.fastq.gz"
  fi

  # Align with minimap2 -ax sr, keep chr 1-19 properly paired primary alignments q>=20
  minimap2 -ax sr -t "${MM2_T}" "${REF_FA}" "${R1}" "${R2}" \
    | samtools view -@ 2 -b -f 2 -F 2308 -q 20 - \
    | samtools sort -@ 2 -m 2G -o "${WORK}/${SRR}.sorted.bam" -
  rm -f "${R1}" "${R2}"
  samtools index -@ "${THREADS}" "${WORK}/${SRR}.sorted.bam"
  samtools view -@ 4 -b "${WORK}/${SRR}.sorted.bam" 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 \
    -o "${WORK}/${SRR}_chr1_19.bam"
  rm -f "${WORK}/${SRR}.sorted.bam" "${WORK}/${SRR}.sorted.bam.bai"
  RAW_BAMS+=("${WORK}/${SRR}_chr1_19.bam")
done

if [ "${#RAW_BAMS[@]}" -eq 1 ]; then
  MERGED="${RAW_BAMS[0]}"
else
  MERGED="${WORK}/${PID}_merged.bam"
  samtools merge -@ "${THREADS}" "${MERGED}" "${RAW_BAMS[@]}"
  rm -f "${RAW_BAMS[@]}"
fi

# Deduplicate paired-end parental WGS cleanly
samtools collate -@ 4 -O -u "${MERGED}" "${WORK}/col" \
  | samtools fixmate -@ 2 -m -u - - \
  | samtools sort -@ 4 -m 2G -u - \
  | samtools markdup -@ 2 -r - "${WORK}/${PID}_chr1_19_dedup.bam"
rm -f "${MERGED}"
samtools index -@ "${THREADS}" "${WORK}/${PID}_chr1_19_dedup.bam"

MAPPED=$(samtools view -@ "${THREADS}" -c "${WORK}/${PID}_chr1_19_dedup.bam")
mv -f "${WORK}/${PID}_chr1_19_dedup.bam" "${OUT_DIR}/${PID}_chr1_19_dedup.bam"
mv -f "${WORK}/${PID}_chr1_19_dedup.bam.bai" "${OUT_DIR}/${PID}_chr1_19_dedup.bam.bai"

python3 - "${PID}" "${ROLE}" "${ACCS_STR}" "${EXP_PAIRS}" "${MAPPED}" "${OUT_DIR}/${PID}_wgs_qc.json" <<'PYEOF'
import json, sys
from pathlib import Path
pid, role, accs, exp_p, mapped, out_p = sys.argv[1:]
mapped_i = int(mapped)
qc = {
    "parent_id": pid,
    "role": role,
    "run_accessions": accs.split(";"),
    "expected_read_pairs": int(exp_p),
    "dedup_q20_chr1_19_reads": mapped_i,
    "est_mean_depth_x": round(mapped_i * 100.0 / 390_000_000.0, 2),
    "pass": mapped_i >= 15_000_000,
}
Path(out_p).write_text(json.dumps(qc, indent=2) + "\n", encoding="utf-8")
print("PARENT_WGS_QC:", json.dumps(qc))
if not qc["pass"]:
    sys.exit(f"ERROR: Too few mapped reads for parent {pid}: {mapped_i}")
PYEOF

python3 "${CODE_DIR}/scripts/validate_code5.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --check-single-parent "${PID}"
t1=$(date +%s)
echo "[DONE PARENT] ${PID} validated OK in $((t1 - t0))s (reads=${MAPPED})"
