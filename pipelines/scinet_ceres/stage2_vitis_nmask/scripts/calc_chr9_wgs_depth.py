"""Compute per-gene WGS read depth on chr9 protein-coding genes using CODE3 WGS BAMs + diploid norm factor."""
from __future__ import annotations

import argparse
import gzip
import json
import statistics
import subprocess
from pathlib import Path


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest-gz", type=Path, required=True)
    ap.add_argument("--code3-depth-qc", type=Path, required=True)
    ap.add_argument("--tt-bam", type=Path, required=True)
    ap.add_argument("--tb-bam", type=Path, required=True)
    ap.add_argument("--out-tsv", type=Path, required=True)
    ap.add_argument("--qc-json", type=Path, required=True)
    args = ap.parse_args()

    c3_qc = json.loads(args.code3_depth_qc.read_text(encoding="utf-8"))
    norm_factor = float(c3_qc["diploid_ctrl_norm_factor"])
    assert norm_factor > 0.5 and norm_factor < 2.0, f"Invalid diploid norm factor: {norm_factor}"

    bed_lines = []
    meta = []
    seen = set()
    with gzip.open(args.manifest_gz, "rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if c[ix["chr"]] == "9" and c[ix["biotype"]] == "protein_coding":
                gid = c[ix["gene_id"]]
                if gid in seen:
                    continue
                seen.add(gid)
                s1 = int(c[ix["start"]])
                e1 = int(c[ix["end"]])
                bed_lines.append(f"9\t{max(0, s1 - 1)}\t{e1}\t{gid}\n")
                meta.append((gid, s1, e1))

    tmp_bed = args.out_tsv.with_suffix(".tmp.bed")
    tmp_bed.write_text("".join(bed_lines), encoding="utf-8")
    try:
        res = subprocess.run(
            ["samtools", "bedcov", "-Q", "30", str(tmp_bed), str(args.tt_bam), str(args.tb_bam)],
            check=True, capture_output=True, text=True,
        )
    finally:
        tmp_bed.unlink(missing_ok=True)

    ratios = []
    n_valid = 0
    with args.out_tsv.open("w", encoding="utf-8") as fout:
        fout.write("gene_id\tchr\tstart\tend\tspan_bp\tTT_wgs_depth\tTB_wgs_depth\tTB_TT_wgs_raw_ratio\tTB_TT_wgs_norm_ratio\n")
        for (gid, s1, e1), line in zip(meta, res.stdout.splitlines()):
            parts = line.split("\t")
            span = max(1, e1 - s1 + 1)
            tt_d = float(parts[4]) / span
            tb_d = float(parts[5]) / span
            if tt_d >= 5.0:
                rr = tb_d / tt_d
                nr = rr / norm_factor
                ratios.append(nr)
                n_valid += 1
                fout.write(f"{gid}\t9\t{s1}\t{e1}\t{span}\t{tt_d:.2f}\t{tb_d:.2f}\t{rr:.4f}\t{nr:.4f}\n")
            else:
                fout.write(f"{gid}\t9\t{s1}\t{e1}\t{span}\t{tt_d:.2f}\t{tb_d:.2f}\tNA\tNA\n")

    med = statistics.median(ratios) if ratios else None
    n_hemi_like = sum(1 for r in ratios if r < 0.70)
    qc = {
        "n_chr9_genes": len(meta),
        "n_valid_tt_depth_ge5": n_valid,
        "diploid_ctrl_norm_factor_from_code3": norm_factor,
        "chr9_median_tb_tt_norm_ratio": round(med, 4) if med is not None else None,
        "chr9_n_genes_below_0.70": n_hemi_like,
        "pass": (n_valid >= 500 and med is not None and 0.90 <= med <= 1.10),
    }
    args.qc_json.write_text(json.dumps(qc, indent=2) + "\n", encoding="utf-8")
    print("CHR9_WGS_QC:", json.dumps(qc))


if __name__ == "__main__":
    main()
