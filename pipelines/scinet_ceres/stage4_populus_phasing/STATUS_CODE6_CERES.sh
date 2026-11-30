#!/usr/bin/env bash
set -euo pipefail
PROJECT_ROOT="${PROJECT_ROOT:-$PWD/work}"
RUN_ROOT="${PROJECT_ROOT}/runs/CODE6_CERES_Populus_Phasing_v1.0.0"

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
printf "  Stage 0 Testcross SNPs : %s\n" "$( [ -s "${RUN_ROOT}/testcross_snps/testcross_snps_qc.json" ] && echo READY || echo PENDING )"
printf "  Stage 1 F1 N-mask WGS  : %d / 100\n" "$(ls "${RUN_ROOT}/wgs_f1_nmask/"*_wgs_nmask_qc.json 2>/dev/null | wc -l || true)"
printf "  Stage 2A WGS Audit QC  : %s\n" "$( [ -s "${RUN_ROOT}/aggregated/poplar_code6_wgs_audit_qc.json" ] && echo READY || echo PENDING )"
printf "  Stage 2B Phasing QC    : %s\n" "$( [ -s "${RUN_ROOT}/aggregated/poplar_code6_phasing_qc.json" ] && echo READY || echo PENDING )"

if [ -s "${RUN_ROOT}/aggregated/poplar_code6_wgs_audit_qc.json" ]; then
  echo "--- N-Masked WGS Audit QC ---"
  cat "${RUN_ROOT}/aggregated/poplar_code6_wgs_audit_qc.json"
fi

if [ -s "${RUN_ROOT}/aggregated/poplar_code6_phasing_qc.json" ]; then
  echo "--- Full-Sib Phasing QC Summary ---"
  python3 -c "import json; d=json.load(open('${RUN_ROOT}/aggregated/poplar_code6_phasing_qc.json')); print(json.dumps({k:v for k,v in d.items() if k!='per_chromosome_qc'}, indent=2))" 2>/dev/null || true
fi

echo ""
echo "=== 4. Collector Summary & Review ZIPs ==="
for sf in "${RUN_ROOT}/STATUS_SUMMARY_smoke.txt" "${RUN_ROOT}/STATUS_SUMMARY_full.txt"; do
  if [ -f "$sf" ]; then
    echo "--- $(basename "$sf") ---"
    cat "$sf"
  fi
done
ls -lh "${RUN_ROOT}/exports/"*.zip 2>/dev/null || true
