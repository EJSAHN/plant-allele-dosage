#/usr/bin/env bash
#SBATCH --job-name=c4v100_ref
#SBATCH --account=${SLURM_ACCOUNT:-your_slurm_account}
#SBATCH --partition=ceres
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=02:00:00

set -euo pipefail
source "${RUN_ROOT}/project_code4.env"
source "${CODE_DIR}/scripts/load_tools.sh"

OUT_REF="${RUN_ROOT}/ref"
OUT_ASE="${RUN_ROOT}/ase_nmask"
mkdir -p "${OUT_REF}" "${OUT_ASE}"

CODE3_FA="${CODE3_RUN_ROOT}/ref/vitis_12x_ensembl52.fa"
CODE3_GTF="${CODE3_RUN_ROOT}/ref/Vitis_vinifera.12X.52.gtf"
CODE3_SS="${CODE3_RUN_ROOT}/ref/splicesites.txt"
WGS_TT="${CODE3_RUN_ROOT}/wgs_bams/WGS_TT_SRR2895164_chr1259_dedup.bam"
WGS_TB="${CODE3_RUN_ROOT}/wgs_bams/WGS_TB_SRR2895165_chr1259_dedup.bam"
CODE3_ASE="${CODE3_RUN_ROOT}/ase_joint/wgs_anchored_tempranillo_ase_ad.tsv.gz"
CODE3_DQC="${CODE3_RUN_ROOT}/ase_joint/wgs_depth_qc.json"

for req in "${CODE3_FA}" "${CODE3_GTF}" "${CODE3_SS}" "${WGS_TT}" "${WGS_TB}" "${CODE3_ASE}" "${CODE3_DQC}"; do
  if [ ! -s "${req}" ]; then
    echo "ERROR: Missing required CODE3 input: ${req}" >&2
    exit 1
  fi
done

if [ -f "${OUT_REF}/vitis12x_ens52_nmask.BUILD_COMPLETE" ] \
   && [ -s "${OUT_REF}/nmask_qc.json" ] \
   && [ -s "${OUT_ASE}/wgs_indels_10regions.tsv.gz" ] \
   && [ -s "${OUT_ASE}/wgs_chr9_depth_qc.json" ]; then
  echo "[SKIP] Stage 0 N-masked reference, WGS INDELs, and chr9 WGS depth already complete."
  exit 0
fi

THREADS=${SLURM_CPUS_PER_TASK:-8}
WORK="${TMPDIR:-/tmp}/c4v100_ref_${SLURM_JOB_ID:-local}"
mkdir -p "${WORK}"
trap 'rm -rf "${WORK}"' EXIT

echo "[STAGE 0] Host=$(hostname) CPUs=${THREADS} | CODE3_RUN_ROOT=${CODE3_RUN_ROOT}"

# 1. Discover ALL WGS SNPs (QUAL>=20, ALT_DP>=2) across chr 1, 2, 5, 9 in 4 parallel streams
echo "[STEP 0A] Calling all WGS SNPs on chr 1, 2, 5, 9 for comprehensive N-masking..."
PIDS=()
for CH in 1 2 5 9; do
  (
    bcftools mpileup -Ou -B -I --ignore-RG -f "${CODE3_FA}" -r "${CH}" \
      -q 30 -Q 20 -d 2000 --annotate FORMAT/AD "${WGS_TT}" "${WGS_TB}" 2>"${WORK}/snp_chr${CH}.err" \
    | bcftools call -mv -Ou 2>>"${WORK}/snp_chr${CH}.err" \
    | bcftools view -v snps -i 'QUAL>=20' -Ou \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' \
    | awk -F'\t' '{
        split($5,a,","); split($6,b,",");
        alt=0;
        for(i=2;i<=length(a);i++) alt+=a[i];
        for(i=2;i<=length(b);i++) alt+=b[i];
        if(alt>=2) print $1"\t"$2;
      }' > "${WORK}/wgs_snps_chr${CH}.pos"
  ) &
  PIDS+=($!)
done

# 2. Simultaneously call WGS INDELs (WITHOUT -I) across the 10 target regions for INDEL-proximity filtering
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
# Run up to 4 INDEL callers alongside 4 SNP callers (= 8 total <= 8 CPUs)
INDEL_SCRIPT="${WORK}/run_indels.sh"
cat > "${INDEL_SCRIPT}" <<'INDEOF'
#/usr/bin/env bash
set -euo pipefail
TAG="$1"; REG="$2"; FA="$3"; TT="$4"; TB="$5"; OUT="$6"
bcftools mpileup -Ou -B --ignore-RG -f "${FA}" -r "${REG}" \
  -q 30 -Q 20 -d 2000 --annotate FORMAT/AD "${TT}" "${TB}" 2>"${OUT}.err" \
| bcftools call -mv -Ou 2>>"${OUT}.err" \
| bcftools view -v indels -i 'QUAL>=20' -Ou \
| bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL[\t%GT][\t%AD]\n' > "${OUT}"
INDEOF
chmod +x "${INDEL_SCRIPT}"

# Wait for SNP discovery first (4 parallel streams), then run 8-way INDEL discovery (zero CPU oversubscription)
FAIL=0
for pid in "${PIDS[@]}"; do
  wait "$pid" || FAIL=1
done
[ "${FAIL}" -eq 0 ] || { echo "ERROR: WGS SNP discovery failed" >&2; exit 1; }
wc -l "${WORK}"/wgs_snps_chr*.pos

echo "[STEP 0B] Calling WGS INDELs across the 10 target regions (8-way parallel)..."
PIDS=()
RUNNING=0
for item in "${REGIONS[@]}"; do
  TAG="${item%%:*}"
  REG="${item#*:}"
  "${INDEL_SCRIPT}" "${TAG}" "${REG}" "${CODE3_FA}" "${WGS_TT}" "${WGS_TB}" "${WORK}/indels_${TAG}.tsv" &
  PIDS+=($!)
  RUNNING=$((RUNNING + 1))
  if [ "${RUNNING}" -ge 8 ]; then
    wait "${PIDS[0]}" || FAIL=1
    PIDS=("${PIDS[@]:1}")
    RUNNING=$((RUNNING - 1))
  fi
done
for pid in "${PIDS[@]}"; do
  wait "$pid" || FAIL=1
done
[ "${FAIL}" -eq 0 ] || { echo "ERROR: WGS INDEL discovery failed" >&2; exit 1; }

{
  printf "chrom\tpos\tref\talt\tqual\tWGS_TT_GT\tWGS_TB_GT\tWGS_TT_AD\tWGS_TB_AD\n"
  for item in "${REGIONS[@]}"; do
    TAG="${item%%:*}"
    cat "${WORK}/indels_${TAG}.tsv"
  done
} | gzip -c > "${OUT_ASE}/wgs_indels_10regions.tsv.gz"
echo "[STEP 0B DONE] WGS INDEL rows=$(zcat "${OUT_ASE}/wgs_indels_10regions.tsv.gz" | wc -l)"

# 3. Create N-masked 33-sequence FASTA (preserving exact lengths & enforcing 100% of CODE3 201,282 sites)
echo "[STEP 0C] Building N-masked Ensembl 12X.52 FASTA..."
python3 "${CODE_DIR}/scripts/make_nmask_fasta.py" \
  --in-fasta "${CODE3_FA}" \
  --out-fasta "${WORK}/vitis_12x_ensembl52_nmask.fa" \
  --qc-json "${OUT_REF}/nmask_qc.json" \
  --code3-ase-gz "${CODE3_ASE}" \
  --snp-pos-files "${WORK}"/wgs_snps_chr*.pos
mv -f "${WORK}/vitis_12x_ensembl52_nmask.fa" "${OUT_REF}/vitis_12x_ensembl52_nmask.fa"
samtools faidx "${OUT_REF}/vitis_12x_ensembl52_nmask.fa"

# 4. Atomic HISAT2 index build on N-masked FASTA
echo "[STEP 0D] Building N-masked HISAT2 index (8 shards)..."
hisat2-build -p "${THREADS}" "${OUT_REF}/vitis_12x_ensembl52_nmask.fa" "${WORK}/vitis12x_ens52_nmask"
for i in 1 2 3 4 5 6 7 8; do
  [ -s "${WORK}/vitis12x_ens52_nmask.${i}.ht2" ] || { echo "ERROR: Missing shard ${i}" >&2; exit 1; }
  mv -f "${WORK}/vitis12x_ens52_nmask.${i}.ht2" "${OUT_REF}/vitis12x_ens52_nmask.${i}.ht2"
done
date -u +%Y-%m-%dT%H:%M:%SZ > "${OUT_REF}/vitis12x_ens52_nmask.BUILD_COMPLETE"

# 5. Direct chr9 WGS copy-number verification (takes ~5s)
echo "[STEP 0E] Computing chr9 per-gene WGS depth from CODE3 WGS BAMs..."
python3 "${CODE_DIR}/scripts/calc_chr9_wgs_depth.py" \
  --manifest-gz "${CODE_DIR}/meta/vitis_12x_dna_gene_manifest.tsv.gz" \
  --code3-depth-qc "${CODE3_DQC}" \
  --tt-bam "${WGS_TT}" \
  --tb-bam "${WGS_TB}" \
  --out-tsv "${OUT_ASE}/wgs_tt_tb_chr9_depth.tsv" \
  --qc-json "${OUT_ASE}/wgs_chr9_depth_qc.json"

echo "[STAGE 0 DONE] N-masked reference, HISAT2 8/8 index, WGS INDELs, and chr9 WGS depth ready."
