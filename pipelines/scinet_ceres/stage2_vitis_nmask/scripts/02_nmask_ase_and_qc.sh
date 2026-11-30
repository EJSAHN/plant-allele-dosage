#/usr/bin/env bash
#SBATCH --job-name=c4v100_ase
#SBATCH --account=${SLURM_ACCOUNT:-your_slurm_account}
#SBATCH --partition=ceres
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=32G
#SBATCH --time=02:00:00

set -euo pipefail
source "${RUN_ROOT}/project_code4.env"
source "${CODE_DIR}/scripts/load_tools.sh"

# CRITICAL: Use ORIGINAL UNMASKED Ensembl FASTA for bcftools mpileup -f so REF base is A/C/G/T (NOT 'N')
UNMASKED_FA="${CODE3_RUN_ROOT}/ref/vitis_12x_ensembl52.fa"
WGS_TT="${CODE3_RUN_ROOT}/wgs_bams/WGS_TT_SRR2895164_chr1259_dedup.bam"
WGS_TB="${CODE3_RUN_ROOT}/wgs_bams/WGS_TB_SRR2895165_chr1259_dedup.bam"
CODE3_ASE="${CODE3_RUN_ROOT}/ase_joint/wgs_anchored_tempranillo_ase_ad.tsv.gz"
OUT_ASE="${RUN_ROOT}/ase_nmask"
mkdir -p "${OUT_ASE}"

MISSING_RNA=$(python3 "${CODE_DIR}/scripts/validate_code4.py" --run-root "${RUN_ROOT}" --code-dir "${CODE_DIR}" --list-missing-rna)
if [ -n "${MISSING_RNA}" ]; then
  echo "ERROR: Missing or invalid N-masked Tempranillo RNA tasks: ${MISSING_RNA}" >&2
  exit 1
fi
echo "[CHECK] All 36/36 N-masked Tempranillo RNA-seq runs passed strict validation."

WORK="${TMPDIR:-/tmp}/c4v100_ase_${SLURM_JOB_ID:-local}"
mkdir -p "${WORK}"
trap 'rm -rf "${WORK}"' EXIT

BAMS=("${WGS_TT}" "${WGS_TB}")
COL_NAMES=("WGS_TT_SRR2895164" "WGS_TB_SRR2895165")
while IFS=$'\t' read -r tid err rest; do
  [ "${tid}" = "task_id" ] && continue
  BAMS+=("${RUN_ROOT}/bams/${err}_chr1259_dedup.bam")
  COL_NAMES+=("${err}")
done < "${CODE_DIR}/meta/tempranillo36_samples.tsv"

printf '%s\n' "${BAMS[@]}" > "${OUT_ASE}/bam_order.txt"
N_BAMS=${#BAMS[@]}
echo "[ASE] Deterministic BAM list ready: ${N_BAMS} BAMs (2 WGS + 36 N-masked Tempranillo RNA)"

# Split exact 201,282 CODE3 primary WGS-anchored sites by the exact 10 regions to preserve exact row order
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

python3 - "${CODE3_ASE}" "${WORK}" <<'PYEOF'
import gzip, sys
from pathlib import Path

ase_gz = Path(sys.argv[1])
work = Path(sys.argv[2])
regs = [
    ("hemi_2A", "2", 13000000, 13740000),
    ("hemi_2B1", "2", 13740001, 15500000),
    ("hemi_2B2", "2", 15500001, 17160000),
    ("hemi_2C", "2", 17160001, 18500000),
    ("hemi_5A", "5", 13380000, 14390000),
    ("hemi_5B", "5", 17120000, 18480000),
    ("hemi_5C", "5", 20830000, 21950000),
    ("ctrl_1", "1", 1000000, 3500000),
    ("ctrl_2", "2", 1000000, 3500000),
    ("ctrl_5", "5", 1000000, 3500000),
]
fhs = {t: (work / f"{t}_sites.tsv").open("w", encoding="utf-8") for t, _, _, _ in regs}
beds = {t: (work / f"{t}_pos.bed").open("w", encoding="utf-8") for t, _, _, _ in regs}
n_in = n_out = 0
with gzip.open(ase_gz, "rt", encoding="utf-8") as fh:
    _ = fh.readline()
    for line in fh:
        n_in += 1
        c = line.rstrip("\n").split("\t")
        ch, pos = c[0], int(c[1])
        for t, rc, s, e in regs:
            if ch == rc and s <= pos <= e:
                fhs[t].write("\t".join(c[:7]) + "\n")
                beds[t].write(f"{ch}\t{pos-1}\t{pos}\n")
                n_out += 1
                break
for f in list(fhs.values()) + list(beds.values()):
    f.close()
assert n_in == n_out == 201282, f"Site partition mismatch: {n_in} vs {n_out}"
print(f"[SPLIT] Partitioned all {n_out} exact CODE3 WGS-anchored sites across 10 regions.")
PYEOF

t0=$(date +%s)
PIDS=()
for item in "${REGIONS[@]}"; do
  TAG="${item%%:*}"
  REG="${item#*:}"
  (
    bcftools mpileup -Ou -B -I --ignore-RG -f "${UNMASKED_FA}" -r "${REG}" -T "${WORK}/${TAG}_pos.bed" \
      -q 30 -Q 20 -d 2000 --annotate FORMAT/AD,FORMAT/DP "${BAMS[@]}" 2>"${WORK}/${TAG}_mp.err" \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n' > "${WORK}/${TAG}_mp38.tsv"

    python3 "${CODE_DIR}/scripts/extract_nmask_anchored_ad.py" \
      "${WORK}/${TAG}_sites.tsv" \
      "${WORK}/${TAG}_mp38.tsv" \
      "${WORK}/${TAG}_nmask_anchored.tsv" \
      "${N_BAMS}"
  ) &
  PIDS+=($!)
done

FAIL=0
for pid in "${PIDS[@]}"; do
  wait "$pid" || FAIL=1
done
if [ "${FAIL}" -ne 0 ]; then
  echo "ERROR: N-masked ASE extraction failed!" >&2
  head -n 20 "${WORK}"/*_mp.err >&2 || true
  exit 1
fi

HDR="chrom\tpos\tref\talt\tqual\tWGS_TT_GT\tWGS_TB_GT"
for cn in "${COL_NAMES[@]}"; do
  HDR="${HDR}\t${cn}"
done
{
  printf "${HDR}\n"
  for item in "${REGIONS[@]}"; do
    TAG="${item%%:*}"
    cat "${WORK}/${TAG}_nmask_anchored.tsv"
  done
} | gzip -c > "${OUT_ASE}/wgs_anchored_tempranillo36_nmask_ad.tsv.gz"

t1=$(date +%s)
echo "[ASE DONE] wgs_anchored_tempranillo36_nmask_ad.tsv.gz finished in $((t1 - t0))s | rows=$(zcat "${OUT_ASE}/wgs_anchored_tempranillo36_nmask_ad.tsv.gz" | wc -l)"

# Immediate diploid REF-bias & TB RNA purity verification
python3 "${CODE_DIR}/scripts/check_nmask_bias.py" \
  --nmask-ase-gz "${OUT_ASE}/wgs_anchored_tempranillo36_nmask_ad.tsv.gz" \
  --meta-tsv "${CODE_DIR}/meta/tempranillo36_samples.tsv" \
  --out-json "${OUT_ASE}/nmask_ref_bias_qc.json"
