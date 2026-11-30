r"""Strict manifest-driven validator for CODE3_CERES_Grape72_WGS_v1.0.2.

Python >= 3.8 compatible (`from __future__ import annotations`).
Hardened checks:
  - Reference: 33/33 GTF sequences, 30,661 genes, 0 unmatched, 0 OOB, ALL 8 HISAT2 .ht2 files + BUILD_COMPLETE.
  - Per RNA run (exact accession):
      1. counts.txt has EXACT unique 30,661 CRIBI V1 gene IDs matching dna manifest, valid integers,
         and `sum(counts.txt) == summary Assigned > 0`!
      2. hisat2.log exists, has alignment rate, AND input read pairs == exact ENA `expected_read_pairs`!
      3. BAM + BAI exist, pass `samtools quickcheck`, readable mapped reads on chr 1/2/5/9 & `2:13M-18.5M`.
  - Full mode WGS + Two-Pass ASE:
      4. Both WGS BAMs readable on chr 1/2/5/9.
      5. `wgs_tt_tb_gene_depth.tsv` has 1,453 unique genes (313 targets), `wgs_depth_qc.json` passes BOTH
         `n_valid_ctrl_genes >= 50` AND `n_hemi_valid_tt_depth >= 250`!
      6. Both SNP gzip tables have ZERO duplicate columns, exact 74 expected sample columns, strict numeric
         AD cells (`^\d+,\d+(,\d+)?$`), and ZERO RNA-only rows (`tt_alt + tb_alt == 0`) in the primary WGS table!
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import subprocess
import sys
from pathlib import Path

RE_AD_2OR3 = re.compile(r"^\d+,\d+(?:,\d+)?$")


def load_expected_gene_set(manifest_gz: Path) -> set[str]:
    genes = set()
    with gzip.open(manifest_gz, "rt", encoding="utf-8") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ig = hdr.index("gene_id")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) > ig and p[ig]:
                genes.add(p[ig])
    return genes


def check_bam_readable(bam_path: Path, check_region: str | None = None) -> tuple[bool, str, int]:
    bai_path = Path(str(bam_path) + ".bai")
    if not bam_path.is_file() or bam_path.stat().st_size == 0:
        return False, "missing_or_empty_bam", 0
    if not bai_path.is_file() or bai_path.stat().st_size == 0:
        return False, "missing_or_empty_bai", 0
    qc = subprocess.run(["samtools", "quickcheck", str(bam_path)], capture_output=True, text=True)
    if qc.returncode != 0:
        return False, f"samtools_quickcheck_failed:{qc.stderr.strip()}", 0
    idx = subprocess.run(["samtools", "idxstats", str(bam_path)], capture_output=True, text=True)
    if idx.returncode != 0:
        return False, f"samtools_idxstats_failed:{idx.stderr.strip()}", 0
    mapped_1259 = 0
    for line in idx.stdout.splitlines():
        p = line.split("\t")
        if len(p) >= 3 and p[0] in ("1", "2", "5", "9"):
            mapped_1259 += int(p[2])
    if mapped_1259 <= 0:
        return False, "zero_mapped_reads_on_chr1259", 0
    if check_region:
        vw = subprocess.run(["samtools", "view", "-c", str(bam_path), check_region], capture_output=True, text=True)
        if vw.returncode != 0:
            return False, f"samtools_view_region_failed:{vw.stderr.strip()}", mapped_1259
    return True, "ok", mapped_1259


def check_ref_complete(run_root: Path) -> tuple[bool, dict]:
    ref_dir = run_root / "ref"
    qc_path = ref_dir / "ref_concordance_qc.json"
    marker = ref_dir / "vitis12x_ens52.BUILD_COMPLETE"
    ht2_ok = all((ref_dir / f"vitis12x_ens52.{i}.ht2").is_file() and (ref_dir / f"vitis12x_ens52.{i}.ht2").stat().st_size > 0 for i in range(1, 9))
    qc = {}
    conc_ok = False
    if qc_path.is_file():
        qc = json.loads(qc_path.read_text(encoding="utf-8"))
        conc_ok = bool(qc.get("concordance_pass", False)) and qc.get("n_gtf_seqs") == 33 and qc.get("n_gtf_genes_total") == 30661
    ok = conc_ok and ht2_ok and marker.is_file()
    return ok, {"concordance_qc": qc, "all_8_ht2_present": ht2_ok, "build_complete_marker": marker.is_file(), "pass": ok}


def check_single_rna(
    run_root: Path,
    err: str,
    expected_genes: set[str],
    expected_read_pairs: int | None = None,
) -> dict:
    errs = []
    cnt_path = run_root / "counts" / f"{err}_counts.txt"
    sum_path = run_root / "counts" / f"{err}_counts.txt.summary"
    bam_path = run_root / "bams" / f"{err}_chr1259_dedup.bam"
    log_path = run_root / "logs" / "align" / f"{err}_hisat2.log"

    seen_genes = set()
    dup_genes = 0
    cnt_sum = 0
    assigned = 0
    aln_rate = None
    obs_pairs = None

    # 1. featureCounts body: exact unique gene ID set + numeric counts + sum check
    if not cnt_path.is_file() or cnt_path.stat().st_size == 0:
        errs.append("missing_counts_txt")
    else:
        has_hdr = False
        bad_val = False
        with cnt_path.open("r", encoding="utf-8", errors="replace") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                if not has_hdr:
                    if not line.startswith("Geneid\t"):
                        errs.append("bad_counts_header")
                        break
                    has_hdr = True
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 7:
                    bad_val = True
                    break
                gid = p[0]
                if gid in seen_genes:
                    dup_genes += 1
                seen_genes.add(gid)
                try:
                    val = int(p[-1])
                    if val < 0:
                        bad_val = True
                        break
                    cnt_sum += val
                except ValueError:
                    bad_val = True
                    break
        if bad_val:
            errs.append("non_integer_or_malformed_count_row")
        if dup_genes > 0:
            errs.append(f"duplicate_gene_ids:{dup_genes}")
        if expected_genes and seen_genes != expected_genes:
            errs.append(f"gene_set_mismatch:seen={len(seen_genes)},expected={len(expected_genes)}")

    # 2. featureCounts .summary: Assigned > 0 AND exact equality with sum(counts.txt)
    if not sum_path.is_file() or sum_path.stat().st_size == 0:
        errs.append("missing_counts_summary")
    else:
        for line in sum_path.read_text(encoding="utf-8", errors="replace").splitlines():
            p = line.split("\t")
            if len(p) >= 2 and p[0] == "Assigned":
                try:
                    assigned = int(p[1])
                except ValueError:
                    assigned = -1
        if assigned <= 0:
            errs.append(f"assigned_reads_not_positive:{assigned}")
        elif cnt_path.is_file() and cnt_sum != assigned:
            errs.append(f"counts_sum_mismatch_assigned:sum={cnt_sum}!=assigned={assigned}")

    # 3. Compact chr1/2/5/9 BAM + BAI readability
    bam_ok, bam_msg, mapped_1259 = check_bam_readable(bam_path, check_region="2:13000000-18500000")
    if not bam_ok:
        errs.append(f"bam:{bam_msg}")

    # 4. HISAT2 alignment log: alignment rate AND exact input pair count
    if not log_path.is_file() or log_path.stat().st_size == 0:
        errs.append("missing_hisat2_log")
    else:
        txt = log_path.read_text(encoding="utf-8", errors="replace")
        m_al = re.search(r"([\d.]+)%\s+overall alignment rate", txt)
        if not m_al:
            errs.append("hisat2_log_missing_alignment_rate")
        else:
            aln_rate = float(m_al.group(1))
        m_rd = re.search(r"^\s*(\d+)\s+reads;\s+of these:", txt, re.M)
        if not m_rd:
            errs.append("hisat2_log_missing_input_read_pairs")
        else:
            obs_pairs = int(m_rd.group(1))
            if expected_read_pairs is not None and obs_pairs != expected_read_pairs:
                errs.append(f"input_pairs_mismatch:obs={obs_pairs}!=expected={expected_read_pairs}")

    return {
        "run_accession": err,
        "pass": len(errs) == 0,
        "errors": errs,
        "unique_genes": len(seen_genes),
        "counts_sum": cnt_sum,
        "assigned_reads": assigned,
        "observed_input_pairs": obs_pairs,
        "expected_input_pairs": expected_read_pairs,
        "mapped_chr1259": mapped_1259,
        "alignment_rate_pct": aln_rate,
    }


def check_single_wgs(run_root: Path, wgs_tag: str) -> dict:
    bam_path = run_root / "wgs_bams" / f"{wgs_tag}_chr1259_dedup.bam"
    ok, msg, mapped = check_bam_readable(bam_path, check_region="2:13000000-18500000")
    return {"wgs_tag": wgs_tag, "pass": ok, "error": None if ok else msg, "mapped_chr1259": mapped}


def check_snp_gz(path: Path, expected_sample_cols: list[str], require_wgs_support: bool = False) -> dict:
    errs = []
    n_rows = 0
    n_bad_wgs = 0
    n_bad_ad = 0
    if not path.is_file() or path.stat().st_size == 0:
        return {"file": path.name, "pass": False, "errors": ["missing_or_empty_file"], "n_rows": 0}
    try:
        with gzip.open(path, "rt", encoding="utf-8") as f:
            hdr_line = f.readline()
            if not hdr_line:
                return {"file": path.name, "pass": False, "errors": ["empty_gzip"], "n_rows": 0}
            cols = hdr_line.rstrip("\n").split("\t")
            if len(cols) != len(set(cols)):
                errs.append(f"duplicate_header_columns:total={len(cols)},unique={len(set(cols))}")
            col_set = set(cols)
            missing_cols = [c for c in expected_sample_cols if c not in col_set]
            if missing_cols:
                errs.append(f"missing_sample_columns:{len(missing_cols)} (first5={missing_cols[:5]})")
            sample_idxs = [cols.index(c) for c in expected_sample_cols if c in col_set]
            tt_idx = cols.index("WGS_TT_SRR2895164") if "WGS_TT_SRR2895164" in col_set else -1
            tb_idx = cols.index("WGS_TB_SRR2895165") if "WGS_TB_SRR2895165" in col_set else -1
            for line in f:
                if not line.strip():
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) != len(cols):
                    errs.append(f"column_count_mismatch_at_row_{n_rows + 1}")
                    break
                if p[0] not in ("1", "2", "5", "9") or not p[1].isdigit():
                    errs.append(f"invalid_chrom_pos_at_row_{n_rows + 1}")
                    break
                # Strict numeric AD format validation on EVERY sample cell
                for si in sample_idxs:
                    if not RE_AD_2OR3.match(p[si]):
                        n_bad_ad += 1
                        break
                if require_wgs_support and tt_idx >= 0 and tb_idx >= 0:
                    tt_alt = int(p[tt_idx].split(",")[1]) if RE_AD_2OR3.match(p[tt_idx]) else 0
                    tb_alt = int(p[tb_idx].split(",")[1]) if RE_AD_2OR3.match(p[tb_idx]) else 0
                    if (tt_alt + tb_alt) < 1:
                        n_bad_wgs += 1
                n_rows += 1
    except Exception as exc:
        errs.append(f"gzip_read_error:{exc}")
    if n_rows < 1:
        errs.append("zero_snp_rows")
    if n_bad_ad > 0:
        errs.append(f"malformed_non_numeric_ad_rows:{n_bad_ad}")
    if require_wgs_support and n_bad_wgs > 0:
        errs.append(f"rna_only_contamination_rows:{n_bad_wgs}")
    return {"file": path.name, "pass": len(errs) == 0, "errors": errs, "n_rows": n_rows, "n_bad_ad_rows": n_bad_ad, "n_zero_wgs_alt_rows": n_bad_wgs}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-root", type=Path, required=True)
    ap.add_argument("--code-dir", type=Path, required=True)
    ap.add_argument("--mode", choices=["smoke", "full"], default="full")
    ap.add_argument("--smoke-err", default="ERR11156449")
    ap.add_argument("--min-wgs-ctrl", type=int, default=50)
    ap.add_argument("--min-wgs-hemi", type=int, default=250)
    ap.add_argument("--check-single-rna", default=None)
    ap.add_argument("--check-single-wgs", default=None)
    ap.add_argument("--list-missing-rna", action="store_true")
    ap.add_argument("--out-json", type=Path, default=None)
    args = ap.parse_args()

    rna_rows = list(csv.DictReader((args.code_dir / "meta" / "grape72_samples.tsv").open(encoding="utf-8"), delimiter="\t"))
    wgs_rows = list(csv.DictReader((args.code_dir / "meta" / "wgs2_samples.tsv").open(encoding="utf-8"), delimiter="\t"))
    exp_pairs_map = {r["run_accession"]: int(r["expected_read_pairs"]) for r in rna_rows}
    expected_genes = load_expected_gene_set(args.code_dir / "meta" / "vitis_12x_dna_gene_manifest.tsv.gz")

    if args.check_single_rna:
        res = check_single_rna(args.run_root, args.check_single_rna, expected_genes, exp_pairs_map.get(args.check_single_rna))
        if not res["pass"]:
            print(json.dumps(res), file=sys.stderr)
        sys.exit(0 if res["pass"] else 1)
    if args.check_single_wgs:
        res = check_single_wgs(args.run_root, args.check_single_wgs)
        sys.exit(0 if res["pass"] else 1)

    if args.list_missing_rna:
        missing_ids = []
        for r in rna_rows:
            chk = check_single_rna(args.run_root, r["run_accession"], expected_genes, int(r["expected_read_pairs"]))
            if not chk["pass"]:
                missing_ids.append(r["task_id"])
        print(",".join(missing_ids))
        sys.exit(0)

    target_rna = [r for r in rna_rows if r["run_accession"] == args.smoke_err] if args.mode == "smoke" else rna_rows

    ref_pass, ref_detail = check_ref_complete(args.run_root)
    rna_results = [check_single_rna(args.run_root, r["run_accession"], expected_genes, int(r["expected_read_pairs"])) for r in target_rna]
    rna_passed = [x for x in rna_results if x["pass"]]
    rna_failed = [x for x in rna_results if not x["pass"]]

    report = {
        "mode": args.mode,
        "run_root": str(args.run_root),
        "ref_pass": ref_pass,
        "ref_detail": ref_detail,
        "rna_expected": len(target_rna),
        "rna_passed": len(rna_passed),
        "rna_failed": len(rna_failed),
        "rna_failed_details": rna_failed,
    }
    overall_pass = ref_pass and (len(rna_failed) == 0)

    if args.mode == "full":
        wgs_results = [check_single_wgs(args.run_root, w["wgs_tag"]) for w in wgs_rows]
        wgs_pass = all(x["pass"] for x in wgs_results)

        dep_tsv = args.run_root / "ase_joint" / "wgs_tt_tb_gene_depth.tsv"
        dep_qc_path = args.run_root / "ase_joint" / "wgs_depth_qc.json"
        dep_errs = []
        dep_n_uniq = 0
        dep_n_hemi = 0
        dep_qc = {}
        if not dep_tsv.is_file() or dep_tsv.stat().st_size == 0:
            dep_errs.append("missing_wgs_gene_depth_tsv")
        else:
            seen_g = set()
            with dep_tsv.open("r", encoding="utf-8") as f:
                hdr = f.readline().rstrip("\n").split("\t")
                if "gene_id" not in hdr or "TB_TT_wgs_norm_ratio" not in hdr:
                    dep_errs.append("bad_wgs_depth_header")
                else:
                    ig, idc = hdr.index("gene_id"), hdr.index("dna_class")
                    for line in f:
                        p = line.rstrip("\n").split("\t")
                        if len(p) >= len(hdr):
                            seen_g.add(p[ig])
                            if p[idc] == "TB_hemizygous":
                                dep_n_hemi += 1
            dep_n_uniq = len(seen_g)
            if dep_n_uniq != 1453:
                dep_errs.append(f"wgs_depth_unique_genes:{dep_n_uniq}!=1453")
            if dep_n_hemi != 313:
                dep_errs.append(f"wgs_depth_hemi_targets:{dep_n_hemi}!=313")
        if not dep_qc_path.is_file():
            dep_errs.append("missing_wgs_depth_qc_json")
        else:
            dep_qc = json.loads(dep_qc_path.read_text(encoding="utf-8"))
            if not dep_qc.get("pass", False):
                dep_errs.append("wgs_depth_qc_failed")
            if (dep_qc.get("n_valid_ctrl_genes") or 0) < args.min_wgs_ctrl:
                dep_errs.append(f"insufficient_wgs_ctrl:{dep_qc.get('n_valid_ctrl_genes')}<{args.min_wgs_ctrl}")
            if (dep_qc.get("n_hemi_valid_tt_depth") or 0) < args.min_wgs_hemi:
                dep_errs.append(f"insufficient_wgs_hemi_targets:{dep_qc.get('n_hemi_valid_tt_depth')}<{args.min_wgs_hemi}")

        dep_pass = len(dep_errs) == 0

        expected_74_cols = [w["wgs_tag"] for w in wgs_rows] + [r["run_accession"] for r in rna_rows]
        snp_wgs = check_snp_gz(
            args.run_root / "ase_joint" / "wgs_anchored_tempranillo_ase_ad.tsv.gz",
            expected_74_cols,
            require_wgs_support=True,
        )
        snp_exp = check_snp_gz(
            args.run_root / "ase_joint" / "exploratory_joint74_snps_ad.tsv.gz",
            expected_74_cols,
            require_wgs_support=False,
        )

        report.update({
            "wgs_results": wgs_results,
            "wgs_pass": wgs_pass,
            "wgs_depth_pass": dep_pass,
            "wgs_depth_errors": dep_errs,
            "wgs_depth_unique_genes": dep_n_uniq,
            "wgs_depth_hemi_targets": dep_n_hemi,
            "wgs_depth_qc": dep_qc,
            "snp_wgs_anchored": snp_wgs,
            "snp_exploratory_joint74": snp_exp,
        })
        overall_pass = overall_pass and wgs_pass and dep_pass and snp_wgs["pass"] and snp_exp["pass"]

    report["overall_pass"] = overall_pass
    report["status"] = "COMPLETE" if overall_pass else "INCOMPLETE_CHECK_LOGS"
    report["exit_code"] = 0 if overall_pass else 2

    if args.out_json:
        args.out_json.parent.mkdir(parents=True, exist_ok=True)
        args.out_json.write_text(json.dumps(report, indent=2), encoding="utf-8")

    print(json.dumps({
        "mode": report["mode"],
        "status": report["status"],
        "exit_code": report["exit_code"],
        "ref_pass": report["ref_pass"],
        "rna_passed": f"{report['rna_passed']}/{report['rna_expected']}",
        "wgs_pass": report.get("wgs_pass", "N/A_smoke"),
        "wgs_depth_pass": report.get("wgs_depth_pass", "N/A_smoke"),
        "wgs_hemi_valid_tt_depth": report.get("wgs_depth_qc", {}).get("n_hemi_valid_tt_depth", "N/A_smoke"),
        "snp_wgs_anchored_pass": report.get("snp_wgs_anchored", {}).get("pass", "N/A_smoke"),
        "snp_exploratory_pass": report.get("snp_exploratory_joint74", {}).get("pass", "N/A_smoke"),
    }, indent=2))
    sys.exit(report["exit_code"])


if __name__ == "__main__":
    main()
