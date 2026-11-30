#/usr/bin/env bash
#SBATCH --job-name=c6v100_tc
#SBATCH --account=${SLURM_ACCOUNT:-your_slurm_account}
#SBATCH --partition=ceres
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=02:00:00

set -euo pipefail
source "${RUN_ROOT}/project_code6.env"
source "${CODE_DIR}/scripts/load_tools.sh"

REF_DIR="${CODE5_RUN_ROOT}/ref"
PAR_DIR="${CODE5_RUN_ROOT}/parent_bams"
C5_SNP_DIR="${CODE5_RUN_ROOT}/parent_snps"
OUT_DIR="${RUN_ROOT}/testcross_snps"
mkdir -p "${OUT_DIR}"

REF_FA="${REF_DIR}/pop_tri_v4_ensembl60.fa"
NMASK_FA="${REF_DIR}/pop_tri_v4_nmask.fa"
WGS_DIAG_GZ="${C5_SNP_DIR}/wgs_diag_snps.tsv.gz"

BAM_598="${PAR_DIR}/SO598SL_chr1_19_dedup.bam"
BAM_546="${PAR_DIR}/SO546SL_chr1_19_dedup.bam"
BAM_361="${PAR_DIR}/SO361SL_chr1_19_dedup.bam"

for p in "${REF_FA}" "${NMASK_FA}" "${WGS_DIAG_GZ}" "${BAM_598}" "${BAM_546}" "${BAM_361}"; do
  [ -s "${p}" ] || { echo "ERROR: Missing required CODE5 input: ${p}" >&2; exit 1; }
done

if [ -s "${OUT_DIR}/testcross_snps_qc.json" ] \
   && [ -s "${OUT_DIR}/mat_testcross_snps.tsv.gz" ] \
   && [ -s "${OUT_DIR}/pat_testcross_snps.tsv.gz" ] \
   && [ -s "${OUT_DIR}/wgs_split_beds/grp_4.bed" ]; then
  if python3 -c "import json, sys; q=json.load(open('${OUT_DIR}/testcross_snps_qc.json')); sys.exit(0 if q.get('pass') else 1)"; then
    echo "[SKIP] Stage 0 parental testcross SNP panels already validated."
    exit 0
  fi
fi

THREADS=${SLURM_CPUS_PER_TASK:-16}
WORK="${TMPDIR:-/tmp}/c6_tc_${SLURM_JOB_ID:-local}"
mkdir -p "${WORK}/snps" "${WORK}/indels" "${WORK}/bcfs"
trap 'rm -rf "${WORK}"' EXIT

t0=$(date +%s)
echo "[STAGE 0] Host=$(hostname) CPUs=${THREADS} | Calling 3-parent SNPs + INDELs across chr 1-19 for pseudo-testcross phasing..."

# Sample order strictly fixed: [1]=SO598SL (P. deltoides mother), [2]=SO546SL (alt mother), [3]=SO361SL (P. nigra father)
CALL_CHR="${WORK}/call_chr.sh"
cat > "${CALL_CHR}" <<'CEOF'
#/usr/bin/env bash
set -euo pipefail
CH="$1"; FA="$2"; B598="$3"; B546="$4"; B361="$5"; WORK="$6"
BCF="${WORK}/bcfs/chr${CH}.bcf"
bcftools mpileup -Ou -B --ignore-RG -f "${FA}" -r "${CH}" \
  -q 20 -Q 20 -d 500 --annotate FORMAT/AD,FORMAT/DP \
  "${B598}" "${B546}" "${B361}" 2>"${WORK}/bcfs/chr${CH}.err" \
| bcftools call -mv -Ob -o "${BCF}" 2>>"${WORK}/bcfs/chr${CH}.err"

# High-confidence parental SNPs (QUAL>=30, total ALT reads >= 2)
bcftools view -v snps -i 'QUAL>=30' -Ou "${BCF}" \
| bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL[\t%AD]\n' \
| awk -F'\t' '{
    alt=0;
    for(col=6;col<=8;col++){
      n=split($col,a,",");
      for(i=2;i<=n;i++) alt+=a[i];
    }
    if(alt>=2) print $0;
  }' > "${WORK}/snps/snps_chr${CH}.tsv"

# High-confidence parental INDELs (QUAL>=20) for +/-50 bp exclusion
bcftools view -v indels -i 'QUAL>=20' -Ou "${BCF}" \
| bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\n' > "${WORK}/indels/indels_chr${CH}.tsv"

rm -f "${BCF}"
CEOF
chmod +x "${CALL_CHR}"

PIDS=()
FAIL=0
for CH in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19; do
  "${CALL_CHR}" "${CH}" "${REF_FA}" "${BAM_598}" "${BAM_546}" "${BAM_361}" "${WORK}" &
  PIDS+=($!)
  if [ "${#PIDS[@]}" -ge "${THREADS}" ]; then
    wait "${PIDS[0]}" || FAIL=1
    PIDS=("${PIDS[@]:1}")
  fi
done
for pid in "${PIDS[@]}"; do
  wait "${pid}" || FAIL=1
done
[ "${FAIL}" -eq 0 ] || { echo "ERROR: 3-parent chr variant calling failed!" >&2; head -n 30 "${WORK}"/bcfs/*.err >&2 || true; exit 1; }
echo "[STEP 0-1 DONE] Per-chr parental SNPs & INDELs called in $(( $(date +%s) - t0 ))s"

python3 "${CODE_DIR}/scripts/extract_testcross_snps.py" \
  --unmasked-fasta "${REF_FA}" \
  --nmask-fasta "${NMASK_FA}" \
  --wgs-diag-snps-gz "${WGS_DIAG_GZ}" \
  --snp-tsv-dir "${WORK}/snps" \
  --indel-tsv-dir "${WORK}/indels" \
  --out-dir "${OUT_DIR}" \
  --min-spacing-bp 100 \
  --min-indel-dist 50

echo "[STAGE 0 DONE] Parental pseudo-testcross SNP panels ready in $(( $(date +%s) - t0 ))s"
