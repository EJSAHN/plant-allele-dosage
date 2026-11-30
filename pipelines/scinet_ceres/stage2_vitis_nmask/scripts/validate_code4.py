"""Strict manifest-driven validator for CODE4_CERES_Tempranillo36_Nmask_v1.0.0."""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import subprocess
import sys
from pathlib import Path

EXPECTED_GENES = 30661
EXPECTED_ASE_ROWS = 201282
AD3_RE = re.compile(r"^\d+,\d+,\d+$")


def load_manifest_genes(manifest_gz: Path) -> set[str]:
    genes = set()
    with gzip.open(manifest_gz, "rt", encoding="utf-8") as fh:
        _ = fh.readline()
        for line in fh:
            if line.strip():
                genes.add(line.split("\t", 1)[0])
    return genes


def validate_ref(run_root: Path) -> tuple[bool, dict]:
    ref_dir = run_root / "ref"
    qc_p = ref_dir / "nmask_qc.json"
    qc = json.loads(qc_p.read_text(encoding="utf-8")) if qc_p.exists() else {}
    ht2_ok = all((ref_dir / f"vitis12x_ens52_nmask.{i}.ht2").exists() and (ref_dir / f"vitis12x_ens52_nmask.{i}.ht2").stat().st_size > 0 for i in range(1, 9))
    marker_ok = (ref_dir / "vitis12x_ens52_nmask.BUILD_COMPLETE").exists()
    chr9_qc_p = run_root / "ase_nmask" / "wgs_chr9_depth_qc.json"
    chr9_qc = json.loads(chr9_qc_p.read_text(encoding="utf-8")) if chr9_qc_p.exists() else {}
    ok = bool(qc.get("pass")) and ht2_ok and marker_ok and bool(chr9_qc.get("pass"))
    return ok, {"nmask_qc": qc, "all_8_ht2_present": ht2_ok, "build_complete": marker_ok, "chr9_wgs_qc": chr9_qc, "pass": ok}


def validate_single_rna(run_root: Path, err: str, expected_pairs: int, expected_gene_set: set[str]) -> tuple[bool, list[str]]:
    errs: list[str] = []
    log_p = run_root / "logs" / "align" / f"{err}_hisat2.log"
    cnt_p = run_root / "counts" / f"{err}_counts.txt"
    sum_p = run_root / "counts" / f"{err}_counts.txt.summary"
    bam_p = run_root / "bams" / f"{err}_chr1259_dedup.bam"
    bai_p = run_root / "bams" / f"{err}_chr1259_dedup.bam.bai"

    if not log_p.exists():
        errs.append("missing hisat2 log")
    else:
        txt = log_p.read_text(encoding="utf-8", errors="ignore")
        m_pairs = re.search(r"^\s*(\d+)\s+reads;\s+of these:", txt, flags=re.MULTILINE)
        m_rate = re.search(r"([0-9]+\.[0-9]+)%\s+overall alignment rate", txt)
        if not m_pairs or int(m_pairs.group(1)) != expected_pairs:
            errs.append(f"hisat2 pair count mismatch: got {m_pairs.group(1) if m_pairs else 'NA'} vs expected {expected_pairs}")
        if not m_rate or float(m_rate.group(1)) < 75.0:
            errs.append(f"low/missing alignment rate: {m_rate.group(1) if m_rate else 'NA'}")

    assigned_sum = None
    if not sum_p.exists():
        errs.append("missing featureCounts summary")
    else:
        for line in sum_p.read_text(encoding="utf-8").splitlines():
            parts = line.split("\t")
            if len(parts) >= 2 and parts[0] == "Assigned":
                assigned_sum = int(parts[1])
                break
        if assigned_sum is None or assigned_sum < 1_000_000:
            errs.append(f"low/missing Assigned reads: {assigned_sum}")

    if not cnt_p.exists():
        errs.append("missing counts.txt")
    else:
        seen = set()
        tot = 0
        with cnt_p.open("r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("#") or line.startswith("Geneid\t"):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) >= 7:
                    seen.add(p[0])
                    tot += int(p[6])
        if len(seen) != EXPECTED_GENES or seen != expected_gene_set:
            errs.append(f"gene set mismatch: {len(seen)} vs {EXPECTED_GENES}")
        if assigned_sum is not None and tot != assigned_sum:
            errs.append(f"sum(counts)={tot} != Assigned={assigned_sum}")

    if not bam_p.exists() or not bai_p.exists() or bam_p.stat().st_size < 100_000:
        errs.append("missing/tiny BAM or BAI")
    else:
        rc = subprocess.run(["samtools", "quickcheck", str(bam_p)], capture_output=True)
        if rc.returncode != 0:
            errs.append("samtools quickcheck failed")
    return (len(errs) == 0), errs


def validate_ase(run_root: Path, expected_accs: list[str]) -> tuple[bool, dict]:
    ase_p = run_root / "ase_nmask" / "wgs_anchored_tempranillo36_nmask_ad.tsv.gz"
    indel_p = run_root / "ase_nmask" / "wgs_indels_10regions.tsv.gz"
    bias_p = run_root / "ase_nmask" / "nmask_ref_bias_qc.json"
    errs: list[str] = []
    n_rows = 0
    bad_ad = 0

    expected_cols = ["chrom", "pos", "ref", "alt", "qual", "WGS_TT_GT", "WGS_TB_GT", "WGS_TT_SRR2895164", "WGS_TB_SRR2895165"] + expected_accs
    if not ase_p.exists():
        errs.append("missing wgs_anchored_tempranillo36_nmask_ad.tsv.gz")
    else:
        with gzip.open(ase_p, "rt", encoding="utf-8") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            if hdr != expected_cols:
                errs.append(f"header mismatch: {len(hdr)} cols vs expected {len(expected_cols)}")
            for line in fh:
                n_rows += 1
                p = line.rstrip("\n").split("\t")
                if len(p) != len(expected_cols):
                    bad_ad += 1
                    continue
                if n_rows <= 2000 or (n_rows % 200 == 0):
                    for cell in p[7:]:
                        if not AD3_RE.match(cell):
                            bad_ad += 1
                            break
        if n_rows != EXPECTED_ASE_ROWS:
            errs.append(f"row count mismatch: {n_rows} vs expected {EXPECTED_ASE_ROWS}")
        if bad_ad > 0:
            errs.append(f"bad AD rows: {bad_ad}")

    n_indels = 0
    if not indel_p.exists():
        errs.append("missing wgs_indels_10regions.tsv.gz")
    else:
        with gzip.open(indel_p, "rt", encoding="utf-8") as fh:
            _ = fh.readline()
            for _ in fh:
                n_indels += 1
        if n_indels < 1000:
            errs.append(f"unexpectedly few WGS indels: {n_indels}")

    bias_qc = json.loads(bias_p.read_text(encoding="utf-8")) if bias_p.exists() else {}
    if not bias_qc:
        errs.append("missing nmask_ref_bias_qc.json")

    ok = (len(errs) == 0)
    return ok, {"n_rows": n_rows, "bad_ad_rows": bad_ad, "n_wgs_indels": n_indels, "bias_qc": bias_qc, "errors": errs, "pass": ok}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-root", type=Path, required=True)
    ap.add_argument("--code-dir", type=Path, required=True)
    ap.add_argument("--mode", choices=["smoke", "full"], default="full")
    ap.add_argument("--check-single-rna", type=str, default=None)
    ap.add_argument("--list-missing-rna", action="store_true")
    ap.add_argument("--out-json", type=Path, default=None)
    args = ap.parse_args()

    with (args.code_dir / "meta" / "tempranillo36_samples.tsv").open("r", encoding="utf-8") as fh:
        rna_rows = list(csv.DictReader(fh, delimiter="\t"))
    expected_genes = load_manifest_genes(args.code_dir / "meta" / "vitis_12x_dna_gene_manifest.tsv.gz")

    if args.check_single_rna:
        row = next((r for r in rna_rows if r["run_accession"] == args.check_single_rna), None)
        if row is None:
            sys.exit(f"Unknown accession: {args.check_single_rna}")
        ok, errs = validate_single_rna(args.run_root, row["run_accession"], int(row["expected_read_pairs"]), expected_genes)
        if not ok:
            print(f"[FAIL] {args.check_single_rna}: {errs}", file=sys.stderr)
            sys.exit(2)
        sys.exit(0)

    if args.list_missing_rna:
        missing = []
        for r in rna_rows:
            ok, _ = validate_single_rna(args.run_root, r["run_accession"], int(r["expected_read_pairs"]), expected_genes)
            if not ok:
                missing.append(r["task_id"])
        if missing:
            print(",".join(missing))
        sys.exit(0)

    ref_ok, ref_det = validate_ref(args.run_root)
    target_rows = [r for r in rna_rows if r["run_accession"] == "ERR11156449"] if args.mode == "smoke" else rna_rows
    passed = 0
    failed = []
    for r in target_rows:
        ok, errs = validate_single_rna(args.run_root, r["run_accession"], int(r["expected_read_pairs"]), expected_genes)
        if ok:
            passed += 1
        else:
            failed.append({"task_id": r["task_id"], "run_accession": r["run_accession"], "errors": errs})

    if args.mode == "full":
        ase_ok, ase_det = validate_ase(args.run_root, [r["run_accession"] for r in rna_rows])
        overall = ref_ok and (len(failed) == 0) and ase_ok
    else:
        ase_ok, ase_det = True, {"skipped_in_smoke": True}
        overall = ref_ok and (len(failed) == 0)

    rep = {
        "mode": args.mode,
        "run_root": str(args.run_root),
        "ref_pass": ref_ok,
        "ref_detail": ref_det,
        "rna_expected": len(target_rows),
        "rna_passed": passed,
        "rna_failed": len(failed),
        "rna_failed_details": failed,
        "ase_nmask_pass": ase_ok,
        "ase_nmask_detail": ase_det,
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
        "ref_pass": ref_ok,
        "rna_passed": f"{passed}/{len(target_rows)}",
        "ase_nmask_pass": ase_ok,
        "nmask_tt_ref_frac": ase_det.get("bias_qc", {}).get("nmask_diploid_ctrl_tt_ref_frac_median") if isinstance(ase_det, dict) else None,
        "nmask_tb_ref_frac": ase_det.get("bias_qc", {}).get("nmask_diploid_ctrl_tb_ref_frac_median") if isinstance(ase_det, dict) else None,
        "chr9_wgs_med": ref_det.get("chr9_wgs_qc", {}).get("chr9_median_tb_tt_norm_ratio"),
    }, indent=2))
    sys.exit(rep["exit_code"])


if __name__ == "__main__":
    main()
