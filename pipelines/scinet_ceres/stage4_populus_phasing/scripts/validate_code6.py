"""Strict manifest-driven validator for CODE6_CERES_Populus_Haplotype_Phasing_v1.0.0."""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path


def load_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def validate_stage0_tc(run_root: Path) -> tuple[bool, dict]:
    tc_dir = run_root / "testcross_snps"
    qcp = tc_dir / "testcross_snps_qc.json"
    qc = json.loads(qcp.read_text(encoding="utf-8")) if qcp.exists() else {}
    req_files = [
        tc_dir / "mat_testcross_snps.tsv.gz",
        tc_dir / "pat_testcross_snps.tsv.gz",
        tc_dir / "wgs_split_beds" / "grp_1.bed",
        tc_dir / "wgs_split_beds" / "grp_2.bed",
        tc_dir / "wgs_split_beds" / "grp_3.bed",
        tc_dir / "wgs_split_beds" / "grp_4.bed",
    ]
    files_ok = all(p.exists() and p.stat().st_size > 0 for p in req_files)
    ok = bool(qc.get("pass")) and files_ok
    return ok, {"pass": ok, "files_ok": files_ok, "qc": qc}


def validate_single_wgs(run_root: Path, geno: str, expected_reads: int | None = None) -> tuple[bool, list[str]]:
    errs = []
    d = run_root / "wgs_f1_nmask"
    for suf in ["_bins100k.tsv.gz", "_bins500k.tsv.gz", "_genes.tsv.gz", "_mat_tc.tsv.gz", "_pat_tc.tsv.gz", "_wgs_nmask_qc.json"]:
        p = d / f"{geno}{suf}"
        if not p.exists() or p.stat().st_size == 0:
            errs.append(f"missing {p.name}")
    qcp = d / f"{geno}_wgs_nmask_qc.json"
    if qcp.exists():
        q = json.loads(qcp.read_text(encoding="utf-8"))
        if not q.get("pass"):
            errs.append(f"wgs_nmask qc pass=false: {q}")
        if expected_reads is not None and q.get("hisat2_reads") != expected_reads:
            errs.append(f"hisat2_reads mismatch: {q.get('hisat2_reads')} vs {expected_reads}")
    return len(errs) == 0, errs


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-root", type=Path, required=True)
    ap.add_argument("--code-dir", type=Path, required=True)
    ap.add_argument("--mode", choices=["smoke", "full"], default="full")
    ap.add_argument("--check-single-wgs", type=str, default=None)
    ap.add_argument("--list-missing-wgs", action="store_true")
    ap.add_argument("--out-json", type=Path, default=None)
    args = ap.parse_args()

    f1_wgs = load_tsv(args.code_dir / "meta" / "f1_wgs100.tsv")

    if args.check_single_wgs:
        row = next((r for r in f1_wgs if r["genotype"] == args.check_single_wgs), None)
        if row is None:
            sys.exit(f"Unknown genotype: {args.check_single_wgs}")
        ok, errs = validate_single_wgs(args.run_root, row["genotype"], int(row["expected_reads"]))
        if not ok:
            print(f"[FAIL] wgs_nmask {args.check_single_wgs}: {errs}", file=sys.stderr)
            sys.exit(2)
        sys.exit(0)

    if args.list_missing_wgs:
        rows = f1_wgs[:2] if args.mode == "smoke" else f1_wgs
        miss = [
            r["task_id"]
            for r in rows
            if not validate_single_wgs(args.run_root, r["genotype"], int(r["expected_reads"]))[0]
        ]
        if miss:
            print(",".join(miss))
        sys.exit(0)

    tc_ok, tc_det = validate_stage0_tc(args.run_root)
    target_wgs = f1_wgs[:2] if args.mode == "smoke" else f1_wgs
    wgs_fail = []
    for r in target_wgs:
        ok, errs = validate_single_wgs(args.run_root, r["genotype"], int(r["expected_reads"]))
        if not ok:
            wgs_fail.append({"task_id": r["task_id"], "genotype": r["genotype"], "errors": errs})

    agg_dir = args.run_root / "aggregated"
    wgs_audit_p = agg_dir / "poplar_code6_wgs_audit_qc.json"
    wgs_audit_qc = json.loads(wgs_audit_p.read_text(encoding="utf-8")) if wgs_audit_p.exists() else {}
    wgs_audit_ok = bool(wgs_audit_qc.get("pass"))

    if args.mode == "full":
        phs_p = agg_dir / "poplar_code6_phasing_qc.json"
        phs_qc = json.loads(phs_p.read_text(encoding="utf-8")) if phs_p.exists() else {}
        phs_files_ok = all(
            (agg_dir / fn).exists() and (agg_dir / fn).stat().st_size > 0
            for fn in [
                "poplar100_wgs_ploidy.tsv",
                "poplar100_bin250kb_hap_posteriors.tsv.gz",
                "poplar100_gene_haplotypes.tsv.gz",
                "poplar100_cn3_paternal_zygosity.tsv",
                "poplar100_code5_events_nmask_wgs_audit.tsv",
                "poplar100_nmask_cnv_calls.tsv",
            ]
        )
        phs_ok = bool(phs_qc.get("pass")) and phs_files_ok
    else:
        phs_qc = {"skipped_in_smoke_mode": True}
        phs_ok = True

    overall = tc_ok and (len(wgs_fail) == 0) and wgs_audit_ok and phs_ok
    rep = {
        "mode": args.mode,
        "run_root": str(args.run_root),
        "stage0_testcross_snps_pass": tc_ok,
        "stage0_detail": tc_det,
        "f1_wgs_nmask_passed": f"{len(target_wgs) - len(wgs_fail)}/{len(target_wgs)}",
        "f1_wgs_nmask_failed_details": wgs_fail[:20],
        "wgs_audit_pass": wgs_audit_ok,
        "wgs_audit_summary": wgs_audit_qc,
        "phasing_pass": phs_ok,
        "phasing_summary": {k: v for k, v in phs_qc.items() if k != "per_chromosome_qc"},
        "overall_pass": overall,
        "status": "COMPLETE" if overall else "INCOMPLETE",
        "exit_code": 0 if overall else 2,
    }
    if args.out_json:
        args.out_json.write_text(json.dumps(rep, indent=2) + "\n", encoding="utf-8")

    print(json.dumps({
        "mode": args.mode,
        "status": rep["status"],
        "exit_code": rep["exit_code"],
        "stage0_testcross_snps_pass": tc_ok,
        "f1_wgs_nmask_passed": rep["f1_wgs_nmask_passed"],
        "wgs_audit_pass": wgs_audit_ok,
        "diploid_nmask_wgs_f_nig": wgs_audit_qc.get("diploid_nmask_wgs_f_nig"),
        "phasing_pass": phs_ok,
        "maternal_split_half_hc": phs_qc.get("maternal_split_half_concordance_hc_p90"),
        "paternal_split_half_hc": phs_qc.get("paternal_split_half_concordance_hc_p90"),
        "paternal_del_negctrl_u_frac": phs_qc.get("paternal_del_negctrl_unique_frac"),
    }, indent=2))
    sys.exit(rep["exit_code"])


if __name__ == "__main__":
    main()
