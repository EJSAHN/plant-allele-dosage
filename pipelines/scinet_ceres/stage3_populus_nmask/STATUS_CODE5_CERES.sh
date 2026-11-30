#!/usr/bin/env bash
set -euo pipefail
PROJECT_ROOT="${PROJECT_ROOT:-$PWD/work}"
RUN_ROOT="${PROJECT_ROOT}/runs/CODE5_CERES_Populus_v1.0.0"

echo "=== 1. Active Slurm Jobs (user: ${USER}) ==="
squeue -u "${USER}" -o "%.12i %.12j %.8t %.10M %.6D %R" || true

echo ""
echo "=== 2. Recent Slurm Accounting (sacct) ==="
for jf in "${RUN_ROOT}/submitted_smoke_jobs.txt" "${RUN_ROOT}/submitted_full_jobs.txt" "${RUN_ROOT}/submitted_resubmit_jobs.txt"; do
  if [ -s "$jf" ]; then
    echo "  From $(basename "$jf"):"
    ids=$(awk -F'[=;]' '/^JOB[0-9A-Z]+_/ && $2 != "NONE" && $2 != "" {print $2}' "$jf" | paste -sd, -)
    [ -n "$ids" ] && sacct -X -j "$ids" -o JobID%22,JobName%14,State%14,ExitCode%10,Elapsed%12 || true
  fi
done

echo ""
echo "=== 3. Output Progress (${RUN_ROOT}) ==="
printf "  Ref Concordance  : %s\n" "$( [ -s "${RUN_ROOT}/ref/ref_concordance_qc.json" ] && echo READY || echo PENDING )"
printf "  Parent WGS BAMs  : %d / 3\n" "$(ls "${RUN_ROOT}/parent_bams/"*_wgs_qc.json 2>/dev/null | wc -l || true)"
printf "  Parent SNPs QC   : %s\n" "$( [ -s "${RUN_ROOT}/parent_snps/parent_snps_qc.json" ] && echo READY || echo PENDING )"
printf "  N-mask HISAT2 8/8: %s\n" "$( [ -f "${RUN_ROOT}/ref/pop_tri_v4_nmask.BUILD_COMPLETE" ] && echo READY || echo PENDING )"
printf "  Strandness Probe : %s\n" "$( [ -s "${RUN_ROOT}/ref/strandness_qc.json" ] && cat "${RUN_ROOT}/ref/fc_strand.txt" | tr -d '\n' | awk '{print "READY (fc -s "$1")"}' || echo PENDING )"
printf "  F1 WGS Done      : %d / 100\n" "$(ls "${RUN_ROOT}/wgs_f1/"*_wgs_qc.json 2>/dev/null | wc -l || true)"
printf "  F1 RNA Counts    : %d / 300\n" "$(ls "${RUN_ROOT}/counts/"*_counts.txt 2>/dev/null | wc -l || true)"
printf "  F1 RNA ASE Done  : %d / 300\n" "$(ls "${RUN_ROOT}/rna_ase/"*_rna_ase_qc.json 2>/dev/null | wc -l || true)"
printf "  Aggregated QC    : %s\n" "$( [ -s "${RUN_ROOT}/aggregated/poplar_code5_summary_qc.json" ] && echo READY || echo PENDING )"
[ -s "${RUN_ROOT}/aggregated/poplar_code5_summary_qc.json" ] && cat "${RUN_ROOT}/aggregated/poplar_code5_summary_qc.json"

echo ""
echo "=== 4. Collector Summary & Review ZIPs ==="
for sf in "${RUN_ROOT}/STATUS_SUMMARY_smoke.txt" "${RUN_ROOT}/STATUS_SUMMARY_full.txt"; do
  if [ -f "$sf" ]; then
    echo "--- $(basename "$sf") ---"
    cat "$sf"
  fi
done
ls -lh "${RUN_ROOT}/exports/"*.zip 2>/dev/null || true
