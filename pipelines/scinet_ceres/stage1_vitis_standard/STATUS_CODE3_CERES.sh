#!/usr/bin/env bash
set -euo pipefail
PROJECT_ROOT="${PROJECT_ROOT:-$PWD/work}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CODE_DIR="${CODE_DIR:-${SCRIPT_DIR}}"
RUN_ROOT="${PROJECT_ROOT}/runs/CODE3_CERES_v1.0.2"

echo "=== 1. Active Slurm Jobs (user: ${USER}) ==="
squeue -u "${USER}" -o "%.12i %.12j %.8t %.10M %.6D %R" || true

echo ""
echo "=== 2. Recent Slurm Accounting (sacct) ==="
for jf in "${RUN_ROOT}/submitted_smoke_jobs.txt" "${RUN_ROOT}/submitted_full_jobs.txt"; do
  if [ -s "$jf" ]; then
    echo "  From $(basename "$jf"):"
    ids=$(awk -F'[=;]' '/^JOB[0-9]+_/ {print $2}' "$jf" | paste -sd, -)
    [ -n "$ids" ] && sacct -X -j "$ids" -o JobID%22,JobName%18,State%14,ExitCode%10,Elapsed%12 || true
  fi
done

echo ""
echo "=== 3. Output Progress (${RUN_ROOT}) ==="
printf "  Ensembl 33/33 QC : %s\n" "$( [ -s "${RUN_ROOT}/ref/ref_concordance_qc.json" ] && echo PRESENT || echo PENDING )"
printf "  HISAT2 8/8 index : %s\n" "$( [ -f "${RUN_ROOT}/ref/vitis12x_ens52.BUILD_COMPLETE" ] && echo READY || echo PENDING )"
printf "  RNA counts files : %d / 72\n" "$(ls "${RUN_ROOT}/counts/"ERR*_counts.txt 2>/dev/null | wc -l || true)"
printf "  RNA BAM indexes  : %d / 72\n" "$(ls "${RUN_ROOT}/bams/"ERR*_chr1259_dedup.bam.bai 2>/dev/null | wc -l || true)"
printf "  WGS BAM indexes  : %d / 2\n" "$(ls "${RUN_ROOT}/wgs_bams/"WGS_*_chr1259_dedup.bam.bai 2>/dev/null | wc -l || true)"
printf "  WGS depth table  : %s\n" "$( [ -s "${RUN_ROOT}/ase_joint/wgs_tt_tb_gene_depth.tsv" ] && echo READY || echo PENDING )"
printf "  WGS-anchored ASE : %s\n" "$( [ -s "${RUN_ROOT}/ase_joint/wgs_anchored_tempranillo_ase_ad.tsv.gz" ] && echo READY || echo PENDING )"
printf "  Exploratory ASE  : %s\n" "$( [ -s "${RUN_ROOT}/ase_joint/exploratory_joint74_snps_ad.tsv.gz" ] && echo READY || echo PENDING )"

echo ""
echo "=== 4. Collector Summary & Review ZIPs ==="
for sf in "${RUN_ROOT}/STATUS_SUMMARY_smoke.txt" "${RUN_ROOT}/STATUS_SUMMARY_full.txt"; do
  if [ -f "$sf" ]; then
    echo "--- $(basename "$sf") ---"
    cat "$sf"
  fi
done
ls -lh "${RUN_ROOT}/exports/"*.zip 2>/dev/null || true

echo ""
echo "=== 5. Recent Non-Empty .err Logs ==="
find "${RUN_ROOT}/logs/slurm" -name "*.err" -size +0c -printf "%TY-%Tm-%Td %TH:%TM %sB %p\n" 2>/dev/null | sort | tail -n 10 || true
