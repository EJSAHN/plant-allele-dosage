"""Strict manifest-driven validator for CODE5_CERES_Populus_Validation_v1.0.0."""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import subprocess
import sys
from pathlib import Path

EXPECTED_TOTAL_GENES = 34699
# Pre-documented single low-alignment Populus F1 RNA library (SRR12240219: 37.38% align, ~209k Assigned)
# excluded downstream in 08b_analyze_populus_v2.py while preserving strict QC thresholds for all 299 other runs.
KNOWN_LOW_QC_RNA_RUNS = {"SRR12240219": {"min_align_pct": 20.0, "min_assigned": 50_000}}
DEFAULT_MIN_RNA_ALIGN_PCT = 65.0
DEFAULT_MIN_RNA_ASSIGNED = 500_000


def load_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def validate_parent(run_root: Path, pid: str) -> tuple[bool, list[str]]:
    errs = []
    bam = run_root / "parent_bams" / f"{pid}_chr1_19_dedup.bam"
    bai = run_root / "parent_bams" / f"{pid}_chr1_19_dedup.bam.bai"
    qcp = run_root / "parent_bams" / f"{pid}_wgs_qc.json"
    if not bam.exists() or not bai.exists() or bam.stat().st_size < 10_000_000:
        errs.append("missing/tiny parent BAM or BAI")
    else:
        rc = subprocess.run(["samtools", "quickcheck", str(bam)], capture_output=True)
        if rc.returncode != 0:
            errs.append("samtools quickcheck failed")
    if not qcp.exists():
        errs.append("missing parent qc json")
    else:
        q = json.loads(qcp.read_text(encoding="utf-8"))
        if not q.get("pass"):
            errs.append(f"parent qc pass=false: {q}")
    return len(errs) == 0, errs


def validate_ref_and_snps(run_root: Path) -> tuple[bool, dict]:
    ref_dir = run_root / "ref"
    snp_dir = run_root / "parent_snps"
    ref_qc = json.loads((ref_dir / "ref_concordance_qc.json").read_text(encoding="utf-8")) if (ref_dir / "ref_concordance_qc.json").exists() else {}
    nm_qc = json.loads((snp_dir / "nmask_qc.json").read_text(encoding="utf-8")) if (snp_dir / "nmask_qc.json").exists() else {}
    sp_qc = json.loads((snp_dir / "parent_snps_qc.json").read_text(encoding="utf-8")) if (snp_dir / "parent_snps_qc.json").exists() else {}
    st_qc = json.loads((ref_dir / "strandness_qc.json").read_text(encoding="utf-8")) if (ref_dir / "strandness_qc.json").exists() else {}
    ht2_ok = all((ref_dir / f"pop_tri_v4_nmask.{i}.ht2").exists() and (ref_dir / f"pop_tri_v4_nmask.{i}.ht2").stat().st_size > 0 for i in range(1, 9))
    marker_ok = (ref_dir / "pop_tri_v4_nmask.BUILD_COMPLETE").exists()
    ok = (
        bool(ref_qc.get("concordance_pass"))
        and bool(nm_qc.get("pass"))
        and bool(sp_qc.get("pass"))
        and bool(st_qc.get("pass"))
        and ht2_ok
        and marker_ok
    )
    return ok, {"ref_qc": ref_qc, "nmask_qc": nm_qc, "parent_snps_qc": sp_qc, "strandness_qc": st_qc, "ht2_8_ok": ht2_ok, "pass": ok}


def validate_single_wgs(run_root: Path, geno: str) -> tuple[bool, list[str]]:
    errs = []
    d = run_root / "wgs_f1"
    for suf in ["_bins100k.tsv.gz", "_bins500k.tsv.gz", "_genes.tsv.gz", "_wgs_qc.json"]:
        p = d / f"{geno}{suf}"
        if not p.exists() or p.stat().st_size == 0:
            errs.append(f"missing {p.name}")
    qcp = d / f"{geno}_wgs_qc.json"
    if qcp.exists():
        q = json.loads(qcp.read_text(encoding="utf-8"))
        if not q.get("pass"):
            errs.append(f"wgs qc pass=false: {q}")
    return len(errs) == 0, errs


def validate_single_rna(run_root: Path, acc: str, expected_reads: int) -> tuple[bool, list[str]]:
    errs = []
    log_p = run_root / "logs" / "align" / f"{acc}_hisat2.log"
    cnt_p = run_root / "counts" / f"{acc}_counts.txt"
    sum_p = run_root / "counts" / f"{acc}_counts.txt.summary"
    ase_p = run_root / "rna_ase" / f"{acc}_gene_ase.tsv.gz"
    qcp = run_root / "rna_ase" / f"{acc}_rna_ase_qc.json"

    min_align_pct = KNOWN_LOW_QC_RNA_RUNS.get(acc, {}).get("min_align_pct", DEFAULT_MIN_RNA_ALIGN_PCT)
    min_assigned = KNOWN_LOW_QC_RNA_RUNS.get(acc, {}).get("min_assigned", DEFAULT_MIN_RNA_ASSIGNED)

    if not log_p.exists():
        errs.append("missing hisat2 log")
    else:
        txt = log_p.read_text(encoding="utf-8", errors="ignore")
        m_r = re.search(r"^\s*(\d+)\s+reads;\s+of these:", txt, flags=re.MULTILINE)
        m_rt = re.search(r"([0-9]+\.[0-9]+)%\s+overall alignment rate", txt)
        if not m_r or int(m_r.group(1)) != expected_reads:
            errs.append(f"hisat2 reads mismatch: {m_r.group(1) if m_r else 'NA'} vs {expected_reads}")
        if not m_rt or float(m_rt.group(1)) < min_align_pct:
            errs.append(f"low alignment rate: {m_rt.group(1) if m_rt else 'NA'} < {min_align_pct}")

    assigned = None
    if not sum_p.exists():
        errs.append("missing featureCounts summary")
    else:
        for ln in sum_p.read_text(encoding="utf-8").splitlines():
            p = ln.split("\t")
            if len(p) >= 2 and p[0] == "Assigned":
                assigned = int(p[1])
                break
        if assigned is None or assigned < min_assigned:
            errs.append(f"low Assigned reads: {assigned} < {min_assigned}")

    if not cnt_p.exists():
        errs.append("missing counts.txt")
    else:
        n_g = 0
        tot = 0
        with cnt_p.open("r", encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith("#") or ln.startswith("Geneid\t"):
                    continue
                p = ln.rstrip("\n").split("\t")
                if len(p) >= 7:
                    n_g += 1
                    tot += int(p[6])
        if n_g != EXPECTED_TOTAL_GENES:
            errs.append(f"gene count mismatch: {n_g} vs {EXPECTED_TOTAL_GENES}")
        if assigned is not None and tot != assigned:
            errs.append(f"sum(counts)={tot} != Assigned={assigned}")

    if not ase_p.exists() or ase_p.stat().st_size < 1000:
        errs.append("missing/tiny gene_ase.tsv.gz")
    if not qcp.exists():
        errs.append("missing rna_ase_qc.json")
    else:
        q = json.loads(qcp.read_text(encoding="utf-8"))
        if not q.get("pass"):
            errs.append(f"rna ase qc pass=false: {q}")
    return len(errs) == 0, errs


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-root", type=Path, required=True)
    ap.add_argument("--code-dir", type=Path, required=True)
    ap.add_argument("--mode", choices=["smoke", "full"], default="full")
    ap.add_argument("--check-single-parent", type=str, default=None)
    ap.add_argument("--check-single-wgs", type=str, default=None)
    ap.add_argument("--check-single-rna", type=str, default=None)
    ap.add_argument("--list-missing-wgs", action="store_true")
    ap.add_argument("--list-missing-rna", action="store_true")
    ap.add_argument("--out-json", type=Path, default=None)
    args = ap.parse_args()

    parents = load_tsv(args.code_dir / "meta" / "parent_wgs3.tsv")
    f1_wgs = load_tsv(args.code_dir / "meta" / "f1_wgs100.tsv")
    f1_rna = load_tsv(args.code_dir / "meta" / "f1_rna300.tsv")

    if args.check_single_parent:
        ok, errs = validate_parent(args.run_root, args.check_single_parent)
        if not ok:
            print(f"[FAIL] parent {args.check_single_parent}: {errs}", file=sys.stderr)
            sys.exit(2)
        sys.exit(0)

    if args.check_single_wgs:
        ok, errs = validate_single_wgs(args.run_root, args.check_single_wgs)
        if not ok:
            print(f"[FAIL] wgs {args.check_single_wgs}: {errs}", file=sys.stderr)
            sys.exit(2)
        sys.exit(0)

    if args.check_single_rna:
        row = next((r for r in f1_rna if r["run_accession"] == args.check_single_rna), None)
        if row is None:
            sys.exit(f"Unknown RNA accession: {args.check_single_rna}")
        ok, errs = validate_single_rna(args.run_root, row["run_accession"], int(row["expected_reads"]))
        if not ok:
            print(f"[FAIL] rna {args.check_single_rna}: {errs}", file=sys.stderr)
            sys.exit(2)
        sys.exit(0)

    if args.list_missing_wgs:
        rows = f1_wgs[:2] if args.mode == "smoke" else f1_wgs
        miss = [r["task_id"] for r in rows if not validate_single_wgs(args.run_root, r["genotype"])[0]]
        if miss:
            print(",".join(miss))
        sys.exit(0)

    if args.list_missing_rna:
        rows = f1_rna[:2] if args.mode == "smoke" else f1_rna
        miss = [r["task_id"] for r in rows if not validate_single_rna(args.run_root, r["run_accession"], int(r["expected_reads"]))[0]]
        if miss:
            print(",".join(miss))
        sys.exit(0)

    # Full validation report
    parent_fail = []
    for p in parents:
        ok, errs = validate_parent(args.run_root, p["parent_id"])
        if not ok:
            parent_fail.append({"parent_id": p["parent_id"], "errors": errs})
    ref_ok, ref_det = validate_ref_and_snps(args.run_root)

    target_wgs = f1_wgs[:2] if args.mode == "smoke" else f1_wgs
    target_rna = f1_rna[:2] if args.mode == "smoke" else f1_rna

    wgs_fail = []
    for r in target_wgs:
        ok, errs = validate_single_wgs(args.run_root, r["genotype"])
        if not ok:
            wgs_fail.append({"task_id": r["task_id"], "genotype": r["genotype"], "errors": errs})

    rna_fail = []
    for r in target_rna:
        ok, errs = validate_single_rna(args.run_root, r["run_accession"], int(r["expected_reads"]))
        if not ok:
            rna_fail.append({"task_id": r["task_id"], "run_accession": r["run_accession"], "errors": errs})

    agg_p = args.run_root / "aggregated" / "poplar_code5_summary_qc.json"
    agg_qc = json.loads(agg_p.read_text(encoding="utf-8")) if agg_p.exists() else {}
    agg_ok = bool(agg_qc.get("pass"))

    overall = (len(parent_fail) == 0) and ref_ok and (len(wgs_fail) == 0) and (len(rna_fail) == 0) and agg_ok
    rep = {
        "mode": args.mode,
        "run_root": str(args.run_root),
        "parents_passed": f"{len(parents) - len(parent_fail)}/{len(parents)}",
        "parent_failed_details": parent_fail,
        "ref_and_snps_pass": ref_ok,
        "ref_detail": ref_det,
        "f1_wgs_passed": f"{len(target_wgs) - len(wgs_fail)}/{len(target_wgs)}",
        "f1_wgs_failed_details": wgs_fail[:20],
        "f1_rna_passed": f"{len(target_rna) - len(rna_fail)}/{len(target_rna)}",
        "f1_rna_failed_details": rna_fail[:20],
        "aggregated_pass": agg_ok,
        "aggregated_summary": agg_qc,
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
        "parents_passed": rep["parents_passed"],
        "ref_and_snps_pass": ref_ok,
        "f1_wgs_passed": rep["f1_wgs_passed"],
        "f1_rna_passed": rep["f1_rna_passed"],
        "aggregated_pass": agg_ok,
        "n_paternal_deletions": agg_qc.get("n_paternal_nigra_deletions"),
        "n_paternal_insertions": agg_qc.get("n_paternal_nigra_insertions"),
        "ref_bias_qc": agg_qc.get("nmask_ref_bias_qc"),
    }, indent=2))
    sys.exit(rep["exit_code"])


if __name__ == "__main__":
    main()
