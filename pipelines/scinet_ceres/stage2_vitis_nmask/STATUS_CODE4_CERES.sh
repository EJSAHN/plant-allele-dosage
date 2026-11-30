#!/usr/bin/env bash
set -euo pipefail
PROJECT_ROOT="${PROJECT_ROOT:-$PWD/work}"
RUN_ROOT="${PROJECT_ROOT}/runs/CODE4_CERES_Nmask_v1.0.0"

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
printf "  N-mask FASTA QC  : %s\n" "$( [ -s "${RUN_ROOT}/ref/nmask_qc.json" ] && echo PRESENT || echo PENDING )"
printf "  N-mask HISAT2 8/8: %s\n" "$( [ -f "${RUN_ROOT}/ref/vitis12x_ens52_nmask.BUILD_COMPLETE" ] && echo READY || echo PENDING )"
printf "  Chr9 WGS depth   : %s\n" "$( [ -s "${RUN_ROOT}/ase_nmask/wgs_chr9_depth_qc.json" ] && echo READY || echo PENDING )"
printf "  WGS INDELs 10reg : %s\n" "$( [ -s "${RUN_ROOT}/ase_nmask/wgs_indels_10regions.tsv.gz" ] && echo READY || echo PENDING )"
printf "  RNA counts files : %d / 36\n" "$(ls "${RUN_ROOT}/counts/"ERR*_counts.txt 2>/dev/null | wc -l || true)"
printf "  RNA BAM indexes  : %d / 36\n" "$(ls "${RUN_ROOT}/bams/"ERR*_chr1259_dedup.bam.bai 2>/dev/null | wc -l || true)"
printf "  N-mask ASE table : %s\n" "$( [ -s "${RUN_ROOT}/ase_nmask/wgs_anchored_tempranillo36_nmask_ad.tsv.gz" ] && echo READY || echo PENDING )"
printf "  Ref-bias QC JSON : %s\n" "$( [ -s "${RUN_ROOT}/ase_nmask/nmask_ref_bias_qc.json" ] && echo READY || echo PENDING )"
[ -s "${RUN_ROOT}/ase_nmask/nmask_ref_bias_qc.json" ] && cat "${RUN_ROOT}/ase_nmask/nmask_ref_bias_qc.json"

echo ""
echo "=== 4. Collector Summary & Review ZIPs ==="
for sf in "${RUN_ROOT}/STATUS_SUMMARY_smoke.txt" "${RUN_ROOT}/STATUS_SUMMARY_full.txt"; do
  if [ -f "$sf" ]; then
    echo "--- $(basename "$sf") ---"
    cat "$sf"
  fi
done
ls -lh "${RUN_ROOT}/exports/"*.zip 2>/dev/null || true
