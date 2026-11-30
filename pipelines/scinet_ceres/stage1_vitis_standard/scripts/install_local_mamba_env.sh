#!/usr/bin/env bash
# Optional fallback ONLY if any tool or Python >= 3.8 is missing from Ceres modules.
# Per SCINet guidelines, run via compute allocation (salloc -A ${SLURM_ACCOUNT:-your_slurm_account} -p ceres -t 00:30:00 -c 4 --mem=8G).
# Installs isolated micromamba env under ${PROJECT_ROOT}/env/rnaseq_env (zero $HOME usage).
set -euo pipefail

PROJECT_ROOT="${PROJECT_ROOT:-$PWD/work}"
ENV_BASE="${PROJECT_ROOT}/env"
ENV_PREFIX="${ENV_BASE}/rnaseq_env"
BIN_DIR="${ENV_BASE}/bin"
mkdir -p "${ENV_BASE}" "${BIN_DIR}" "${ENV_BASE}/pkgs"

if [ ! -x "${BIN_DIR}/micromamba" ]; then
  echo "[1/2] Downloading static micromamba binary for Linux x86_64..."
  curl -fsSL https://micro.mamba.pm/api/micromamba/linux-64/latest \
    | tar -xj -C "${BIN_DIR}" --strip-components=1 bin/micromamba
fi

export MAMBA_ROOT_PREFIX="${ENV_BASE}/mamba_root"
export CONDA_PKGS_DIRS="${ENV_BASE}/pkgs"

echo "[2/2] Creating isolated env at ${ENV_PREFIX}..."
"${BIN_DIR}/micromamba" create -y -p "${ENV_PREFIX}" \
  -c conda-forge -c bioconda \
  hisat2 samtools subread bcftools minimap2 sra-tools pigz zip unzip python=3.11

echo "DONE: Isolated environment ready at ${ENV_PREFIX} (Python $("${ENV_PREFIX}/bin/python3" --version))"
