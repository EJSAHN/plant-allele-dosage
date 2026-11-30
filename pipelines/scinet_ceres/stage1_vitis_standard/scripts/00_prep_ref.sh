#!/usr/bin/env bash
#SBATCH --job-name=c3v102_ref
#SBATCH --partition=ceres
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00

set -euo pipefail
source "${RUN_ROOT}/project_v1.0.2.env"
source "${CODE_DIR}/scripts/load_tools.sh"

REF_DIR="${RUN_ROOT}/ref"
mkdir -p "${REF_DIR}"

echo "[STAGE 0] Host=$(hostname) RUN_ROOT=${RUN_ROOT} CPUs=${SLURM_CPUS_PER_TASK:-8}"

# 0. Check outbound connectivity independently for AWS S3 AND ENA (pass if >=1 works)
S3_OK=0
ENA_OK=0
curl -fsSI --max-time 20 "https://sra-pub-run-odp.s3.amazonaws.com/sra/ERR11156449/ERR11156449" >/dev/null 2>&1 && S3_OK=1
curl -fsSI --max-time 20 "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR111/049/ERR11156449/ERR11156449_1.fastq.gz" >/dev/null 2>&1 && ENA_OK=1
echo "[CHECK] Connectivity: AWS_S3=${S3_OK}, ENA_HTTPS=${ENA_OK}"
if [ "${S3_OK}" -eq 0 ] && [ "${ENA_OK}" -eq 0 ]; then
  echo "ERROR: Neither AWS S3 nor ENA HTTPS is reachable from compute node $(hostname)!" >&2
  exit 1
fi

# 1. Copy bundled Ensembl Plants release-52 GTF if present, otherwise download directly (SHA-256 verified below)
GTF_GZ="${REF_DIR}/Vitis_vinifera.12X.52.gtf.gz"
if [ -s "${CODE_DIR}/ref_bundle/Vitis_vinifera.12X.52.gtf.gz" ]; then
  cp -f "${CODE_DIR}/ref_bundle/Vitis_vinifera.12X.52.gtf.gz" "${GTF_GZ}"
elif [ ! -s "${GTF_GZ}" ]; then
  echo "[DOWNLOAD] Fetching Ensembl Plants release-52 Vitis_vinifera.12X.52.gtf.gz..."
  if ! curl -fsSL --retry 5 --retry-delay 5 -o "${GTF_GZ}.part" \
      "https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-52/gtf/vitis_vinifera/Vitis_vinifera.12X.52.gtf.gz"; then
    echo "[WARN] Primary EBI HTTPS failed; trying HTTP mirror..."
    curl -fsSL --retry 5 --retry-delay 5 -o "${GTF_GZ}.part" \
      "http://ftp.ensemblgenomes.org/pub/plants/release-52/gtf/vitis_vinifera/Vitis_vinifera.12X.52.gtf.gz"
  fi
  mv -f "${GTF_GZ}.part" "${GTF_GZ}"
fi

# 2. Download matching Ensembl Plants release-52 DNA toplevel FASTA (atomic .part -> final)
FA_GZ="${REF_DIR}/Vitis_vinifera.12X.dna.toplevel.fa.gz"
if [ ! -s "${FA_GZ}" ]; then
  echo "[DOWNLOAD] Fetching Ensembl Plants release-52 Vitis_vinifera.12X.dna.toplevel.fa.gz..."
  if ! curl -fsSL --retry 5 --retry-delay 5 -o "${FA_GZ}.part" \
      "https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-52/fasta/vitis_vinifera/dna/Vitis_vinifera.12X.dna.toplevel.fa.gz"; then
    echo "[WARN] Primary EBI HTTPS failed; trying HTTP mirror..."
    curl -fsSL --retry 5 --retry-delay 5 -o "${FA_GZ}.part" \
      "http://ftp.ensemblgenomes.org/pub/plants/release-52/fasta/vitis_vinifera/dna/Vitis_vinifera.12X.dna.toplevel.fa.gz"
  fi
  mv -f "${FA_GZ}.part" "${FA_GZ}"
fi

# 3. Verify SHA-256, decompress atomically, enforce exact 33/33 seq + 30,661 genes, extract splice sites
python3 "${CODE_DIR}/scripts/prep_vitis12x_ref.py" "${REF_DIR}"

# 4. Atomic HISAT2 index build: verify ALL 8 .ht2 files + BUILD_COMPLETE marker
ALL8_OK=1
for i in 1 2 3 4 5 6 7 8; do
  [ -s "${REF_DIR}/vitis12x_ens52.${i}.ht2" ] || ALL8_OK=0
done

if [ "${ALL8_OK}" -eq 1 ] && [ -f "${REF_DIR}/vitis12x_ens52.BUILD_COMPLETE" ]; then
  echo "[SKIP] Complete 8-file HISAT2 index already verified."
else
  echo "[BUILD] Building HISAT2 index atomically on ${SLURM_CPUS_PER_TASK:-8} threads..."
  rm -f "${REF_DIR}/vitis12x_ens52.BUILD_COMPLETE" "${REF_DIR}/vitis12x_ens52."*.ht2
  IDX_TMP="${REF_DIR}/.tmp_idx_${SLURM_JOB_ID:-local}"
  rm -rf "${IDX_TMP}"
  mkdir -p "${IDX_TMP}"
  trap 'rm -rf "${IDX_TMP}"' EXIT
  if command -v hisat2-build-s >/dev/null 2>&1; then
    hisat2-build-s -p "${SLURM_CPUS_PER_TASK:-8}" "${REF_DIR}/vitis_12x_ensembl52.fa" "${IDX_TMP}/vitis12x_ens52"
  else
    hisat2-build -p "${SLURM_CPUS_PER_TASK:-8}" "${REF_DIR}/vitis_12x_ensembl52.fa" "${IDX_TMP}/vitis12x_ens52"
  fi
  for i in 1 2 3 4 5 6 7 8; do
    if [ ! -s "${IDX_TMP}/vitis12x_ens52.${i}.ht2" ]; then
      echo "ERROR: Missing HISAT2 index shard ${i}.ht2 after build!" >&2
      exit 1
    fi
  done
  mv -f "${IDX_TMP}/vitis12x_ens52."*.ht2 "${REF_DIR}/"
  date -u +"%Y-%m-%dT%H:%M:%SZ" > "${REF_DIR}/vitis12x_ens52.BUILD_COMPLETE"
fi

ls -lh "${REF_DIR}"
echo "[STAGE 0 DONE] Matched Ensembl 12X.52 reference (33/33 seq, 30,661 genes, 8/8 .ht2) ready."
