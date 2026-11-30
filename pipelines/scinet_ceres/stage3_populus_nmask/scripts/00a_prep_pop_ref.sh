#!/usr/bin/env bash
#SBATCH --job-name=c5v100_ref
#SBATCH --partition=ceres
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:30:00

set -euo pipefail
source "${RUN_ROOT}/project_code5.env"
source "${CODE_DIR}/scripts/load_tools.sh"

REF_DIR="${RUN_ROOT}/ref"
mkdir -p "${REF_DIR}"

echo "[STAGE 0A] Host=$(hostname) RUN_ROOT=${RUN_ROOT}"

# Check outbound connectivity (AWS S3 OR ENA HTTPS)
S3_OK=0
ENA_OK=0
curl -fsSI --max-time 20 "https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR12240190/SRR12240190" >/dev/null 2>&1 && S3_OK=1
curl -fsSI --max-time 20 "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR122/090/SRR12240190/SRR12240190.fastq.gz" >/dev/null 2>&1 && ENA_OK=1
echo "[CHECK] Connectivity: AWS_S3=${S3_OK}, ENA_HTTPS=${ENA_OK}"
if [ "${S3_OK}" -eq 0 ] && [ "${ENA_OK}" -eq 0 ]; then
  echo "ERROR: Neither AWS S3 nor ENA HTTPS reachable from $(hostname)!" >&2
  exit 1
fi

if [ -s "${REF_DIR}/ref_concordance_qc.json" ] \
   && [ -s "${REF_DIR}/pop_tri_v4_ensembl60.fa.fai" ] \
   && [ -s "${REF_DIR}/splicesites.txt" ] \
   && [ -s "${REF_DIR}/pop_tri_v4_bins500k.bed" ]; then
  echo "[SKIP] Stage 0A Pop_tri_v4 reference already verified."
  exit 0
fi

# 1. Copy bundled Ensembl Plants release-60 GTF if present, otherwise download directly (SHA-256 verified below)
GTF_GZ="${REF_DIR}/Populus_trichocarpa.Pop_tri_v4.60.gtf.gz"
if [ -s "${CODE_DIR}/ref_bundle/Populus_trichocarpa.Pop_tri_v4.60.gtf.gz" ]; then
  cp -f "${CODE_DIR}/ref_bundle/Populus_trichocarpa.Pop_tri_v4.60.gtf.gz" "${GTF_GZ}"
elif [ ! -s "${GTF_GZ}" ]; then
  echo "[DOWNLOAD] Fetching Ensembl Plants release-60 Populus_trichocarpa.Pop_tri_v4.60.gtf.gz..."
  if ! curl -fsSL --retry 5 --retry-delay 5 -o "${GTF_GZ}.part" \
      "https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-60/gtf/populus_trichocarpa/Populus_trichocarpa.Pop_tri_v4.60.gtf.gz"; then
    echo "[WARN] Primary EBI HTTPS failed; trying HTTP mirror..."
    curl -fsSL --retry 5 --retry-delay 5 -o "${GTF_GZ}.part" \
      "http://ftp.ensemblgenomes.org/pub/plants/release-60/gtf/populus_trichocarpa/Populus_trichocarpa.Pop_tri_v4.60.gtf.gz"
  fi
  mv -f "${GTF_GZ}.part" "${GTF_GZ}"
fi

# 2. Download matching Ensembl Plants release-60 Pop_tri_v4 FASTA (~115 MB)
FA_GZ="${REF_DIR}/Populus_trichocarpa.Pop_tri_v4.dna.toplevel.fa.gz"
if [ ! -s "${FA_GZ}" ]; then
  echo "[DOWNLOAD] Fetching Ensembl Plants release-60 Populus_trichocarpa.Pop_tri_v4.dna.toplevel.fa.gz..."
  if ! curl -fsSL --retry 5 --retry-delay 5 -o "${FA_GZ}.part" \
      "https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-60/fasta/populus_trichocarpa/dna/Populus_trichocarpa.Pop_tri_v4.dna.toplevel.fa.gz"; then
    echo "[WARN] Primary EBI HTTPS failed; trying HTTP mirror..."
    curl -fsSL --retry 5 --retry-delay 5 -o "${FA_GZ}.part" \
      "http://ftp.ensemblgenomes.org/pub/plants/release-60/fasta/populus_trichocarpa/dna/Populus_trichocarpa.Pop_tri_v4.dna.toplevel.fa.gz"
  fi
  mv -f "${FA_GZ}.part" "${FA_GZ}"
fi

# 3. Verify concordance, decompress, faidx, extract splice sites, exons, gene manifest, bins
python3 "${CODE_DIR}/scripts/prep_poplar_ref.py" "${REF_DIR}"

echo "[STAGE 0A DONE] Pop_tri_v4 reference, splice sites, exons, genes, and bins ready."
