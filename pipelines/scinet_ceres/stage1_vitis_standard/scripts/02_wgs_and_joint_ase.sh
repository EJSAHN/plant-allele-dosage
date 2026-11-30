#/usr/bin/env bash
#SBATCH --job-name=c3v102_wgs
#SBATCH --account=${SLURM_ACCOUNT:-your_slurm_account}
#SBATCH --partition=ceres
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=06:00:00

set -euo pipefail
source "${RUN_ROOT}/project_v1.0.2.env"
source "${CODE_DIR}/scripts/load_tools.sh"

REF_FA="${RUN_ROOT}/ref/vitis_12x_ensembl52.fa"
OUT_WGS="${RUN_ROOT}/wgs_bams"
OUT_ASE="${RUN_ROOT}/ase_joint"
mkdir -p "${OUT_WGS}" "${OUT_ASE}"

WORK="${TMPDIR:-/tmp}/c3v102_wgs_ase_${SLURM_JOB_ID:-local}"
mkdir -p "${WORK}"
trap 'rm -rf "${WORK}"' EXIT

THREADS=${SLURM_CPUS_PER_TASK:-16}
MM2_T=$(( THREADS > 4 ? THREADS - 4 : 1 ))
echo "[STAGE 2] Host=$(hostname) CPUs=${THREADS} (minimap2=${MM2_T}+view=2+sort=2)"

# 0. Strict manifest check: refuse to run Stage 2 unless ALL 72 RNA-seq runs pass strict validation
MISSING_RNA=$(python3 "${CODE_DIR}/scripts/validate_outputs.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --list-missing-rna)
if [ -n "${MISSING_RNA}" ]; then
  echo "ERROR: Missing or invalid RNA-seq task IDs: ${MISSING_RNA}" >&2
  echo "Run RESUBMIT_FAILED_ARRAY.sh before Stage 2." >&2
  exit 1
fi
echo "[CHECK] All 72/72 RNA-seq runs passed strict validation."

# 1. Align Tempranillo 30x WGS (PRJNA301084: SRR2895164 TT, SRR2895165 TB) with S3 + ENA paired (_1/_2) fallback
while IFS=$'\t' read -r TAG SRR GENO S3_URL ENA_R1 ENA_R2; do
  [ "${TAG}" = "wgs_tag" ] && continue
  if python3 "${CODE_DIR}/scripts/validate_outputs.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --check-single-wgs "${TAG}"; then
    echo "[SKIP] WGS already validated: ${TAG}"
    continue
  fi
  echo "[WGS] Fetching & aligning ${TAG} (${SRR})..."
  R1=""
  R2=""
  if curl -fsSL --retry 4 --retry-delay 5 -o "${WORK}/${SRR}.sra" "${S3_URL}" \
     && fasterq-dump "${WORK}/${SRR}.sra" -O "${WORK}" -t "${WORK}" -e "${THREADS}" --split-files --skip-technical \
     && [ -s "${WORK}/${SRR}_1.fastq" ] && [ -s "${WORK}/${SRR}_2.fastq" ]; then
    rm -f "${WORK}/${SRR}.sra"
    R1="${WORK}/${SRR}_1.fastq"
    R2="${WORK}/${SRR}_2.fastq"
    echo "[WGS FETCH] Using AWS S3 + fasterq-dump for ${SRR}"
  else
    echo "[WARN] S3/fasterq-dump failed for ${SRR}; falling back to ENA paired-end (_1/_2) FASTQ (skipping singleton)..."
    rm -f "${WORK}/${SRR}.sra" "${WORK}/${SRR}"*.fastq
    curl -fsSL --retry 5 --retry-delay 5 -o "${WORK}/${SRR}_1.fastq.gz" "${ENA_R1}"
    curl -fsSL --retry 5 --retry-delay 5 -o "${WORK}/${SRR}_2.fastq.gz" "${ENA_R2}"
    R1="${WORK}/${SRR}_1.fastq.gz"
    R2="${WORK}/${SRR}_2.fastq.gz"
  fi

  minimap2 -ax sr -t "${MM2_T}" "${REF_FA}" "${R1}" "${R2}" \
    | samtools view -@ 2 -b -f 2 -F 2308 -q 30 - \
    | samtools sort -@ 2 -m 2G -o "${WORK}/${TAG}.bam" -
  rm -f "${R1}" "${R2}"

  samtools index -@ "${THREADS}" "${WORK}/${TAG}.bam"
  samtools view -@ 4 -b "${WORK}/${TAG}.bam" 1 2 5 9 \
    | samtools collate -@ 4 -O -u - "${WORK}/col_${TAG}" \
    | samtools fixmate -@ 2 -m -u - - \
    | samtools sort -@ 4 -u - \
    | samtools markdup -@ 2 -r - "${WORK}/${TAG}_chr1259_dedup.bam"
  samtools index -@ "${THREADS}" "${WORK}/${TAG}_chr1259_dedup.bam"
  mv -f "${WORK}/${TAG}_chr1259_dedup.bam" "${OUT_WGS}/${TAG}_chr1259_dedup.bam"
  mv -f "${WORK}/${TAG}_chr1259_dedup.bam.bai" "${OUT_WGS}/${TAG}_chr1259_dedup.bam.bai"
  rm -f "${WORK}/${TAG}.bam" "${WORK}/${TAG}.bam.bai"

  python3 "${CODE_DIR}/scripts/validate_outputs.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --check-single-wgs "${TAG}"
  echo "[WGS DONE] ${TAG} validated OK."
done < "${CODE_DIR}/meta/wgs2_samples.tsv"

WGS_TT_BAM="${OUT_WGS}/WGS_TT_SRR2895164_chr1259_dedup.bam"
WGS_TB_BAM="${OUT_WGS}/WGS_TB_SRR2895165_chr1259_dedup.bam"

# 2. Fail-safe WGS per-gene depth (enforces BOTH >=50 diploid controls AND >=250/313 hemizygous targets)
python3 "${CODE_DIR}/scripts/calc_wgs_gene_depth.py" \
  "${CODE_DIR}/meta/vitis_12x_dna_gene_manifest.tsv.gz" \
  "${WGS_TT_BAM}" \
  "${WGS_TB_BAM}" \
  "${OUT_ASE}/wgs_tt_tb_gene_depth.tsv" \
  --qc-json "${OUT_ASE}/wgs_depth_qc.json"

# Deterministic ordered BAM list strictly from manifests (2 WGS + 72 RNA = 74)
BAMS=("${WGS_TT_BAM}" "${WGS_TB_BAM}")
COL_NAMES=("WGS_TT_SRR2895164" "WGS_TB_SRR2895165")
while IFS=$'\t' read -r tid err rest; do
  [ "${tid}" = "task_id" ] && continue
  BAMS+=("${RUN_ROOT}/bams/${err}_chr1259_dedup.bam")
  COL_NAMES+=("${err}")
done < "${CODE_DIR}/meta/grape72_samples.tsv"

printf '%s\n' "${BAMS[@]}" > "${OUT_ASE}/bam_order.txt"
N_BAMS=${#BAMS[@]}
echo "[ASE] Deterministic BAM list ready: ${N_BAMS} BAMs (2 WGS + 72 RNA)"

REGIONS=(
  "hemi_2A:2:13000000-13740000"
  "hemi_2B1:2:13740001-15500000"
  "hemi_2B2:2:15500001-17160000"
  "hemi_2C:2:17160001-18500000"
  "hemi_5A:5:13380000-14390000"
  "hemi_5B:5:17120000-18480000"
  "hemi_5C:5:20830000-21950000"
  "ctrl_1:1:1000000-3500000"
  "ctrl_2:2:1000000-3500000"
  "ctrl_5:5:1000000-3500000"
)

# 3. PRIMARY PASS: Two-Pass WGS-Anchored Tempranillo ASE (cell format: ref,alt,other)
echo "[PASS 1 - PRIMARY] Discovering biallelic DNA SNPs strictly from 2 WGS BAMs, then quantifying 74 BAMs (ref,alt,other)..."
t0=$(date +%s)
PIDS=()
for item in "${REGIONS[@]}"; do
  TAG="${item%%:*}"
  REG="${item#*:}"
  (
    bcftools mpileup -Ou -B -I --ignore-RG -f "${REF_FA}" -r "${REG}" \
      -q 30 -Q 20 -d 2000 --annotate FORMAT/AD,FORMAT/DP "${WGS_TT_BAM}" "${WGS_TB_BAM}" 2>"${WORK}/${TAG}_wgs.err" \
    | bcftools call -mv -Ou 2>>"${WORK}/${TAG}_wgs.err" \
    | bcftools view -v snps -m2 -M2 -Ou \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL[\t%GT][\t%AD]\n' > "${WORK}/${TAG}_wgs_sites.tsv"

    if [ -s "${WORK}/${TAG}_wgs_sites.tsv" ]; then
      awk -F'\t' '{print $1"\t"($2-1)"\t"$2}' "${WORK}/${TAG}_wgs_sites.tsv" > "${WORK}/${TAG}_wgs_pos.bed"
      bcftools mpileup -Ou -B -I --ignore-RG -f "${REF_FA}" -r "${REG}" -T "${WORK}/${TAG}_wgs_pos.bed" \
        -q 30 -Q 20 -d 2000 --annotate FORMAT/AD,FORMAT/DP "${BAMS[@]}" 2>"${WORK}/${TAG}_force.err" \
      | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' > "${WORK}/${TAG}_mp74.tsv"

      python3 "${CODE_DIR}/scripts/extract_wgs_anchored_ad.py" \
        "${WORK}/${TAG}_wgs_sites.tsv" \
        "${WORK}/${TAG}_mp74.tsv" \
        "${WORK}/${TAG}_anchored.tsv" \
        "${N_BAMS}"
    else
      : > "${WORK}/${TAG}_anchored.tsv"
    fi
  ) &
  PIDS+=($!)
done

FAIL=0
for pid in "${PIDS[@]}"; do
  wait "$pid" || FAIL=1
done
if [ "${FAIL}" -ne 0 ]; then
  echo "ERROR: Primary WGS-anchored ASE pass failed:" >&2
  head -n 20 "${WORK}"/*_wgs.err "${WORK}"/*_force.err >&2 || true
  exit 1
fi

HDR_ANCH="chrom\tpos\tref\talt\tqual\tWGS_TT_GT\tWGS_TB_GT"
for cn in "${COL_NAMES[@]}"; do
  HDR_ANCH="${HDR_ANCH}\t${cn}"
done
{
  printf "${HDR_ANCH}\n"
  for item in "${REGIONS[@]}"; do
    TAG="${item%%:*}"
    cat "${WORK}/${TAG}_anchored.tsv"
  done
} | gzip -c > "${OUT_ASE}/wgs_anchored_tempranillo_ase_ad.tsv.gz"
t1=$(date +%s)
echo "[PASS 1 DONE] wgs_anchored_tempranillo_ase_ad.tsv.gz finished in $((t1 - t0))s | rows=$(zcat "${OUT_ASE}/wgs_anchored_tempranillo_ase_ad.tsv.gz" | wc -l)"

# 4. SECONDARY PASS: Exploratory Joint-74 SNP Calling (for Garnacha chr2 LOH where Garnacha WGS is absent)
echo "[PASS 2 - EXPLORATORY] Joint 74-BAM SNP calling (for Garnacha chr2 LOH)..."
t2=$(date +%s)
PIDS=()
for item in "${REGIONS[@]}"; do
  TAG="${item%%:*}"
  REG="${item#*:}"
  (
    bcftools mpileup -Ou -B -I --ignore-RG -f "${REF_FA}" -r "${REG}" \
      -q 30 -Q 20 -d 2000 --annotate FORMAT/AD,FORMAT/DP "${BAMS[@]}" 2>"${WORK}/${TAG}_exp.err" \
    | bcftools call -mv -Ou 2>>"${WORK}/${TAG}_exp.err" \
    | bcftools view -v snps -m2 -M2 -Ou \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL[\t%AD]\n' > "${WORK}/${TAG}_exp.tsv"
  ) &
  PIDS+=($!)
done

FAIL=0
for pid in "${PIDS[@]}"; do
  wait "$pid" || FAIL=1
done
if [ "${FAIL}" -ne 0 ]; then
  echo "ERROR: Exploratory joint-74 pass failed:" >&2
  head -n 20 "${WORK}"/*_exp.err >&2 || true
  exit 1
fi

HDR_EXP="chrom\tpos\tref\talt\tqual"
for cn in "${COL_NAMES[@]}"; do
  HDR_EXP="${HDR_EXP}\t${cn}"
done
{
  printf "${HDR_EXP}\n"
  for item in "${REGIONS[@]}"; do
    TAG="${item%%:*}"
    cat "${WORK}/${TAG}_exp.tsv"
  done
} | gzip -c > "${OUT_ASE}/exploratory_joint74_snps_ad.tsv.gz"
t3=$(date +%s)
echo "[PASS 2 DONE] exploratory_joint74_snps_ad.tsv.gz finished in $((t3 - t2))s | rows=$(zcat "${OUT_ASE}/exploratory_joint74_snps_ad.tsv.gz" | wc -l)"
