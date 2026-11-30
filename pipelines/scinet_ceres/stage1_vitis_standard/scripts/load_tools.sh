#!/usr/bin/env bash
# Resolve bioinformatics tools + Python >= 3.8 on USDA SCINet/Ceres:
#   Priority 1: Isolated project micromamba env (${PROJECT_ROOT}/env/rnaseq_env) if present
#   Priority 2: Official Ceres Lmod modules (python_3, miniconda, hisat2, samtools, subread, bcftools, minimap2, sratoolkit)
CHECK_ONLY=0
if [ "${1:-}" = "--check" ]; then
  CHECK_ONLY=1
fi

if [ -n "${PROJECT_ROOT:-}" ] && [ -d "${PROJECT_ROOT}/env/rnaseq_env/bin" ]; then
  export PATH="${PROJECT_ROOT}/env/rnaseq_env/bin:${PATH}"
fi

_py_ok() {
  command -v python3 >/dev/null 2>&1 && python3 -c 'import sys; sys.exit(0 if sys.version_info >= (3, 8) else 1)' >/dev/null 2>&1
}

_try_load_mod() {
  local bin_name="$1"
  shift
  if command -v "${bin_name}" >/dev/null 2>&1; then
    return 0
  fi
  if type module >/dev/null 2>&1; then
    for mod in "$@"; do
      if module load "${mod}" >/dev/null 2>&1; then
        if command -v "${bin_name}" >/dev/null 2>&1; then
          return 0
        fi
      fi
    done
  fi
  return 1
}

# Ensure Python >= 3.8 (try official Ceres modules python_3 / miniconda if system python3 is < 3.8)
if ! _py_ok; then
  if type module >/dev/null 2>&1; then
    for pymod in python_3 miniconda python3 python miniconda3; do
      module load "${pymod}" >/dev/null 2>&1 || true
      if _py_ok; then
        break
      fi
    done
  fi
fi

_try_load_mod hisat2 hisat2 || true
_try_load_mod samtools samtools || true
_try_load_mod featureCounts subread || true
_try_load_mod bcftools bcftools || true
_try_load_mod minimap2 minimap2 || true
_try_load_mod fasterq-dump sratoolkit sra-tools sra-toolkit || true

REQUIRED_BINS=(hisat2 samtools featureCounts bcftools minimap2 fasterq-dump python3 curl zip unzip)
MISSING=()
for b in "${REQUIRED_BINS[@]}"; do
  if ! command -v "$b" >/dev/null 2>&1; then
    MISSING+=("$b")
  fi
done

PY_VER="MISSING"
PY_VER_OK=0
if command -v python3 >/dev/null 2>&1; then
  PY_VER=$(python3 -c 'import sys; print(".".join(map(str, sys.version_info[:3])))' 2>/dev/null || echo "UNKNOWN")
  if _py_ok; then
    PY_VER_OK=1
  fi
fi

if [ "${CHECK_ONLY}" -eq 1 ]; then
  echo "=== Tool & Python Version Check (Host: $(hostname)) ==="
  for b in "${REQUIRED_BINS[@]}"; do
    if command -v "$b" >/dev/null 2>&1; then
      printf "  [OK]      %-14s -> %s\n" "$b" "$(command -v "$b")"
    else
      printf "  [MISSING] %-14s\n" "$b"
    fi
  done
  printf "  [PYTHON]  version=%s (>=3.8 required: %s)\n" "${PY_VER}" "$( [ "${PY_VER_OK}" -eq 1 ] && echo OK || echo TOO_OLD )"
fi

if [ "${#MISSING[@]}" -gt 0 ] || [ "${PY_VER_OK}" -eq 0 ]; then
  [ "${#MISSING[@]}" -gt 0 ] && echo "ERROR: Missing required tools: ${MISSING[*]}" >&2
  [ "${PY_VER_OK}" -eq 0 ] && echo "ERROR: python3 >= 3.8 required, found: ${PY_VER}" >&2
  echo "Fix (SCINet recommended: run on an interactive compute node via salloc, NOT the login node):" >&2
  echo "  salloc -A ${SLURM_ACCOUNT:-<your_slurm_account>} -p ceres -t 00:30:00 -c 4 --mem=8G bash ${CODE_DIR:-pipelines/scinet_ceres/stage1_vitis_standard}/scripts/install_local_mamba_env.sh" >&2
  return 1 2>/dev/null || exit 1
fi
