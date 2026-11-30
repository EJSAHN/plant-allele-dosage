"""Compute per-gene WGS read depth (TT vs TB) across all 313 DNA-hemizygous genes + diploid controls.

FAIL-SAFE:
  - Exits non-zero if fewer than --min-ctrl diploid control genes (default 50) OR fewer than
    --min-hemi hemizygous target genes (default 250 of 313) meet --min-depth (default 5.0x in TT WGS).
  - Never silently emits norm_factor=1.0000 or passes 0/313 target coverage!
"""
from __future__ import annotations

import argparse
import gzip
import json
import statistics
import subprocess
import sys
from pathlib import Path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest_gz", type=Path)
    ap.add_argument("tt_bam", type=Path)
    ap.add_argument("tb_bam", type=Path)
    ap.add_argument("out_tsv", type=Path)
    ap.add_argument("--qc-json", type=Path, default=None)
    ap.add_argument("--min-ctrl", type=int, default=50)
    ap.add_argument("--min-hemi", type=int, default=250)
    ap.add_argument("--min-depth", type=float, default=5.0)
    args = ap.parse_args()

    qc_json = args.qc_json or args.out_tsv.parent / "wgs_depth_qc.json"

    bed_lines = []
    meta = []
    seen = set()
    with gzip.open(args.manifest_gz, "rt", encoding="utf-8") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        for line in f:
            c = line.rstrip("\n").split("\t")
            ch = c[ix["chr"]]
            bio = c[ix["biotype"]]
            dcls = c[ix["dna_class"]]
            if bio != "protein_coding":
                continue
            if dcls == "TB_hemizygous" or (ch in ("1", "2", "5") and int(c[ix["start"]]) <= 3_500_000):
                gid = c[ix["gene_id"]]
                if gid in seen:
                    continue
                seen.add(gid)
                s0 = max(0, int(c[ix["start"]]) - 1)
                e1 = int(c[ix["end"]])
                seg = c[ix["hemi_segment"]]
                bed_lines.append(f"{ch}\t{s0}\t{e1}\t{gid}\n")
                meta.append((gid, ch, int(c[ix["start"]]), e1, dcls, seg))

    tmp_bed = args.out_tsv.with_suffix(".tmp.bed")
    tmp_bed.write_text("".join(bed_lines), encoding="utf-8")
    try:
        res = subprocess.run(
            ["samtools", "bedcov", "-Q", "30", str(tmp_bed), str(args.tt_bam), str(args.tb_bam)],
            check=True, capture_output=True, text=True,
        )
    finally:
        tmp_bed.unlink(missing_ok=True)

    rows = []
    ctrl_ratios = []
    n_hemi_total = 0
    n_hemi_valid = 0
    for m, line in zip(meta, res.stdout.splitlines()):
        parts = line.split("\t")
        gid, ch, s1, e1, dcls, seg = m
        span = max(1, e1 - s1 + 1)
        tt_cov = float(parts[4]) / span
        tb_cov = float(parts[5]) / span
        raw_ratio = (tb_cov / tt_cov) if tt_cov >= args.min_depth else float("nan")
        if dcls == "TB_hemizygous":
            n_hemi_total += 1
            if tt_cov >= args.min_depth:
                n_hemi_valid += 1
        elif tt_cov >= args.min_depth and tb_cov >= args.min_depth and raw_ratio == raw_ratio:
            ctrl_ratios.append(raw_ratio)
        rows.append((gid, ch, s1, e1, span, dcls, seg, tt_cov, tb_cov, raw_ratio))

    n_valid_ctrl = len(ctrl_ratios)
    norm_factor = statistics.median(ctrl_ratios) if n_valid_ctrl >= args.min_ctrl else None

    ctrl_ok = (norm_factor is not None and norm_factor > 0)
    hemi_ok = (n_hemi_valid >= args.min_hemi)
    qc = {
        "n_unique_genes": len(rows),
        "n_hemi_targets": n_hemi_total,
        "n_hemi_valid_tt_depth": n_hemi_valid,
        "min_hemi_required": args.min_hemi,
        "n_valid_ctrl_genes": n_valid_ctrl,
        "min_ctrl_required": args.min_ctrl,
        "min_depth_threshold": args.min_depth,
        "diploid_ctrl_norm_factor": round(norm_factor, 5) if norm_factor is not None else None,
        "ctrl_pass": ctrl_ok,
        "hemi_pass": hemi_ok,
        "pass": (ctrl_ok and hemi_ok),
    }

    if not qc["pass"]:
        qc_json.write_text(json.dumps(qc, indent=2), encoding="utf-8")
        sys.exit(
            f"ERROR: WGS depth QC FAILED (valid_ctrl={n_valid_ctrl}/{args.min_ctrl}, "
            f"valid_hemi_targets={n_hemi_valid}/{args.min_hemi} of {n_hemi_total})."
        )

    hemi_norms = []
    with args.out_tsv.open("w", encoding="utf-8") as fout:
        fout.write("gene_id\tchr\tstart\tend\tspan_bp\tdna_class\themi_segment\tTT_wgs_depth\tTB_wgs_depth\tTB_TT_wgs_raw_ratio\tTB_TT_wgs_norm_ratio\n")
        for gid, ch, s1, e1, span, dcls, seg, tt_cov, tb_cov, rr in rows:
            nr = (rr / norm_factor) if (rr == rr) else float("nan")
            if dcls == "TB_hemizygous" and nr == nr:
                hemi_norms.append(nr)
            rr_s = f"{rr:.4f}" if rr == rr else "NA"
            nr_s = f"{nr:.4f}" if nr == nr else "NA"
            fout.write(f"{gid}\t{ch}\t{s1}\t{e1}\t{span}\t{dcls}\t{seg}\t{tt_cov:.2f}\t{tb_cov:.2f}\t{rr_s}\t{nr_s}\n")

    qc["median_hemi_wgs_norm_ratio"] = round(statistics.median(hemi_norms), 4) if hemi_norms else None
    qc_json.write_text(json.dumps(qc, indent=2), encoding="utf-8")
    print("WGS_DEPTH_QC:", json.dumps(qc))


if __name__ == "__main__":
    main()
