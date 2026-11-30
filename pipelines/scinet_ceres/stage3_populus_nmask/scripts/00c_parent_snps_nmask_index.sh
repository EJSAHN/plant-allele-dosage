#/usr/bin/env bash
#SBATCH --job-name=c5v100_snp
#SBATCH --account=${SLURM_ACCOUNT:-your_slurm_account}
#SBATCH --partition=ceres
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=03:00:00

set -euo pipefail
source "${RUN_ROOT}/project_code5.env"
source "${CODE_DIR}/scripts/load_tools.sh"

REF_DIR="${RUN_ROOT}/ref"
PAR_DIR="${RUN_ROOT}/parent_bams"
SNP_DIR="${RUN_ROOT}/parent_snps"
mkdir -p "${SNP_DIR}"

REF_FA="${REF_DIR}/pop_tri_v4_ensembl60.fa"
GTF="${REF_DIR}/Populus_trichocarpa.Pop_tri_v4.60.gtf"
SS="${REF_DIR}/splicesites.txt"
EXON_UNIQ="${REF_DIR}/pop_tri_v4_exons_chr1_19_unique.tsv.gz"

BAM_598="${PAR_DIR}/SO598SL_chr1_19_dedup.bam"
BAM_546="${PAR_DIR}/SO546SL_chr1_19_dedup.bam"
BAM_361="${PAR_DIR}/SO361SL_chr1_19_dedup.bam"

for p in "${REF_FA}" "${GTF}" "${SS}" "${EXON_UNIQ}" "${BAM_598}" "${BAM_546}" "${BAM_361}"; do
  [ -s "${p}" ] || { echo "ERROR: Missing required input: ${p}" >&2; exit 1; }
done

if [ -f "${REF_DIR}/pop_tri_v4_nmask.BUILD_COMPLETE" ] \
   && [ -s "${SNP_DIR}/parent_snps_qc.json" ] \
   && [ -s "${REF_DIR}/strandness_qc.json" ] \
   && [ -s "${REF_DIR}/fc_strand.txt" ]; then
  echo "[SKIP] Stage 0C parental SNPs, N-mask HISAT2 index, and strandness detection already complete."
  exit 0
fi

THREADS=${SLURM_CPUS_PER_TASK:-16}
WORK="${TMPDIR:-/tmp}/c5_snp_${SLURM_JOB_ID:-local}"
mkdir -p "${WORK}/snps" "${WORK}/indels" "${WORK}/bcfs"
trap 'rm -rf "${WORK}"' EXIT

t0=$(date +%s)
echo "[STAGE 0C] Host=$(hostname) CPUs=${THREADS} | Calling 3-parent SNPs + INDELs across chr 1-19..."

# 1. Single-pass bcftools mpileup + call per chromosome (max 16 concurrent, ZERO oversubscription)
#    Sample order strictly fixed: [1]=SO598SL, [2]=SO546SL, [3]=SO361SL (--ignore-RG)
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

# Extract high-confidence SNPs (QUAL>=20, total ALT reads >= 2)
bcftools view -v snps -i 'QUAL>=20' -Ou "${BCF}" \
| bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL[\t%AD]\n' \
| awk -F'\t' '{
    alt=0;
    for(col=6;col<=8;col++){
      n=split($col,a,",");
      for(i=2;i<=n;i++) alt+=a[i];
    }
    if(alt>=2) print $0;
  }' > "${WORK}/snps/snps_chr${CH}.tsv"

# Extract high-confidence INDELs (QUAL>=20)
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
echo "[STEP 0C-1 DONE] Per-chr parental SNPs & INDELs called in $(( $(date +%s) - t0 ))s"

# 2. Extract species-diagnostic SNPs, mother-discriminating SNPs, INDEL distances, and build N-masked FASTA
python3 "${CODE_DIR}/scripts/extract_parent_snps_and_nmask.py" \
  --in-fasta "${REF_FA}" \
  --out-nmask-fasta "${WORK}/pop_tri_v4_nmask.fa" \
  --unique-exons-gz "${EXON_UNIQ}" \
  --snp-tsv-dir "${WORK}/snps" \
  --indel-tsv-dir "${WORK}/indels" \
  --out-dir "${SNP_DIR}"

mv -f "${WORK}/pop_tri_v4_nmask.fa" "${REF_DIR}/pop_tri_v4_nmask.fa"
samtools faidx "${REF_DIR}/pop_tri_v4_nmask.fa"

# 3. Atomic N-masked HISAT2 index build
echo "[STEP 0C-3] Building N-masked HISAT2 index on ${THREADS} CPUs..."
IDX_TMP="${WORK}/ht2_idx"
mkdir -p "${IDX_TMP}"
hisat2-build -p "${THREADS}" "${REF_DIR}/pop_tri_v4_nmask.fa" "${IDX_TMP}/pop_tri_v4_nmask"
for i in 1 2 3 4 5 6 7 8; do
  [ -s "${IDX_TMP}/pop_tri_v4_nmask.${i}.ht2" ] || { echo "ERROR: Missing ht2 shard ${i}" >&2; exit 1; }
  mv -f "${IDX_TMP}/pop_tri_v4_nmask.${i}.ht2" "${REF_DIR}/pop_tri_v4_nmask.${i}.ht2"
done
date -u +%Y-%m-%dT%H:%M:%SZ > "${REF_DIR}/pop_tri_v4_nmask.BUILD_COMPLETE"
echo "[STEP 0C-3 DONE] N-masked HISAT2 index 8/8 ready."

# 4. Empirical strandness auto-detection on first RNA-seq run (1M read subsample -> featureCounts -s 0 / 1 / 2)
echo "[STEP 0C-4] Running empirical strandness detection on first RNA-seq run..."
FIRST_LINE=$(sed -n "2p" "${CODE_DIR}/meta/f1_rna300.tsv")
PROBE_SRR=$(echo "${FIRST_LINE}" | awk -F'\t' '{print $4}')
PROBE_S3=$(echo "${FIRST_LINE}" | awk -F'\t' '{print $8}')
PROBE_ENA=$(echo "${FIRST_LINE}" | awk -F'\t' '{print $9}')

PROBE_FQ="${WORK}/${PROBE_SRR}_probe.fastq"
if curl -fsSL --retry 4 --retry-delay 5 -o "${WORK}/${PROBE_SRR}.sra" "${PROBE_S3}" \
   && fasterq-dump "${WORK}/${PROBE_SRR}.sra" -O "${WORK}" -t "${WORK}" -e 6 --skip-technical \
   && [ -s "${WORK}/${PROBE_SRR}.fastq" ]; then
  head -n 4000000 "${WORK}/${PROBE_SRR}.fastq" > "${PROBE_FQ}"
  rm -f "${WORK}/${PROBE_SRR}.sra" "${WORK}/${PROBE_SRR}.fastq"
else
  rm -f "${WORK}/${PROBE_SRR}.sra" "${WORK}/${PROBE_SRR}.fastq"
  curl -fsSL --retry 5 --retry-delay 5 -o "${WORK}/${PROBE_SRR}.fastq.gz" "${PROBE_ENA}"
  gzip -dc "${WORK}/${PROBE_SRR}.fastq.gz" | head -n 4000000 > "${PROBE_FQ}" || true
  rm -f "${WORK}/${PROBE_SRR}.fastq.gz"
fi

hisat2 -p "${THREADS}" --dta --known-splicesite-infile "${SS}" \
  -x "${REF_DIR}/pop_tri_v4_nmask" -U "${PROBE_FQ}" \
  --summary-file "${WORK}/probe_hisat2.log" \
| samtools sort -@ 4 -m 1G -o "${WORK}/probe.bam" -
rm -f "${PROBE_FQ}"

for SFLAG in 0 1 2; do
  featureCounts -T 8 -s "${SFLAG}" -a "${GTF}" -o "${WORK}/probe_s${SFLAG}.txt" "${WORK}/probe.bam" >/dev/null 2>&1
done

python3 - "${PROBE_SRR}" "${WORK}" "${REF_DIR}/strandness_qc.json" "${REF_DIR}/fc_strand.txt" <<'PYEOF'
import json, sys
from pathlib import Path

srr, work, out_json, out_flag = sys.argv[1:]
work_p = Path(work)
assigned = {}
for sf in (0, 1, 2):
    val = 0
    for ln in (work_p / f"probe_s{sf}.txt.summary").read_text(encoding="utf-8").splitlines():
        p = ln.split("\t")
        if len(p) >= 2 and p[0] == "Assigned":
            val = int(p[1])
            break
    assigned[sf] = val

s0, s1, s2 = assigned[0], assigned[1], assigned[2]
f1 = s1 / s0 if s0 > 0 else 0.0
f2 = s2 / s0 if s0 > 0 else 0.0
if f2 >= 0.85 and f1 <= 0.15:
    chosen, label = 2, "reverse_stranded_s2"
elif f1 >= 0.85 and f2 <= 0.15:
    chosen, label = 1, "forward_stranded_s1"
else:
    chosen, label = 0, "unstranded_s0"

qc = {
    "probe_run": srr,
    "assigned_s0_unstranded": s0,
    "assigned_s1_forward": s1,
    "assigned_s2_reverse": s2,
    "frac_s1_of_s0": round(f1, 4),
    "frac_s2_of_s0": round(f2, 4),
    "chosen_fc_strand": chosen,
    "strandness_label": label,
    "pass": s0 >= 100_000,
}
Path(out_json).write_text(json.dumps(qc, indent=2) + "\n", encoding="utf-8")
Path(out_flag).write_text(f"{chosen}\n", encoding="utf-8")
print("STRANDNESS_QC:", json.dumps(qc))
if not qc["pass"]:
    sys.exit("ERROR: Empirical strandness probe had too few assigned reads!")
PYEOF

echo "[STAGE 0C DONE] Total elapsed=$(( $(date +%s) - t0 ))s"
