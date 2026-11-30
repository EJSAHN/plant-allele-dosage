"""Quantify N-masked F1 Populus WGS from HISAT2 (--no-spliced-alignment) BAM + streamed bcftools pileup:
1) Exact N-masked 100-kb & 500-kb bin read counts across chr 1-19
2) Per-gene N-masked WGS read counts across all 34,488 chr 1-19 genes
3) Unbiased species-diagnostic allele counts per 500-kb bin (plus REF=delt vs REF=nig ref-bias QC!)
4) Sparse per-SNP read counts (unique, shared) at maternal & paternal pseudo-testcross SNPs
"""
from __future__ import annotations

import argparse
import bisect
import gzip
import json
import os
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

MAIN_CHRS = [str(i) for i in range(1, 20)]
MAIN_CHR_SET = set(MAIN_CHRS)


def load_bins(bed_path: Path) -> list[tuple[str, int, int, str]]:
    bins = []
    with bed_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue
            ch, s0, e0, bid = line.rstrip("\n").split("\t")
            bins.append((ch, int(s0), int(e0), bid))
    return bins


def load_genes(genes_gz: Path) -> tuple[list[str], dict[str, tuple[list[int], list[int], list[int], int]]]:
    gids: list[str] = []
    by_chr_raw: dict[str, list[tuple[int, int, int]]] = defaultdict(list)
    with gzip.open(genes_gz, "rt", encoding="utf-8") as fh:
        _ = fh.readline()
        for line in fh:
            if not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            gid, ch, s1, e1 = c[0], c[1], int(c[2]), int(c[3])
            if ch not in MAIN_CHR_SET:
                continue
            idx = len(gids)
            gids.append(gid)
            by_chr_raw[ch].append((s1, e1, idx))
    by_chr = {}
    for ch, lst in by_chr_raw.items():
        lst.sort()
        by_chr[ch] = (
            [x[0] for x in lst],
            [x[1] for x in lst],
            [x[2] for x in lst],
            max((e - s for s, e, _ in lst), default=0),
        )
    return gids, by_chr


def load_wgs_diag_snps(path_gz: Path) -> dict[str, dict[int, tuple[str, str, str, str]]]:
    by_chr: dict[str, dict[int, tuple[str, str, str, str]]] = defaultdict(dict)
    with gzip.open(path_gz, "rt", encoding="utf-8") as fh:
        _ = fh.readline()
        for line in fh:
            if not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            by_chr[c[0]][int(c[1])] = (c[2], c[3], c[4], c[5])  # ref, delt_base, nig_base, ref_match
    return by_chr


def load_tc_snps(path_gz: Path) -> dict[str, dict[int, tuple[int, str, str, str, str]]]:
    by_chr: dict[str, dict[int, tuple[int, str, str, str, str]]] = defaultdict(dict)
    with gzip.open(path_gz, "rt", encoding="utf-8") as fh:
        _ = fh.readline()
        for line in fh:
            if not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            by_chr[c[1]][int(c[2])] = (int(c[0]), c[3], c[4], c[5], c[6])  # idx, ref, uniq, shared, rm
    return by_chr


def parse_hisat2_log(log_path: Path) -> tuple[int | None, float | None]:
    txt = log_path.read_text(encoding="utf-8", errors="ignore")
    m_r = re.search(r"^\s*(\d+)\s+reads;\s+of these:", txt, flags=re.MULTILINE)
    m_rt = re.search(r"([0-9]+\.[0-9]+)%\s+overall alignment rate", txt)
    return (int(m_r.group(1)) if m_r else None), (float(m_rt.group(1)) if m_rt else None)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genotype", required=True)
    ap.add_argument("--expected-reads", type=int, required=True)
    ap.add_argument("--hisat2-log", type=Path, required=True)
    ap.add_argument("--bam", type=Path, required=True)
    ap.add_argument("--genes-gz", type=Path, required=True)
    ap.add_argument("--bins100k-bed", type=Path, required=True)
    ap.add_argument("--bins500k-bed", type=Path, required=True)
    ap.add_argument("--wgs-diag-snps-gz", type=Path, required=True)
    ap.add_argument("--mat-tc-snps-gz", type=Path, required=True)
    ap.add_argument("--pat-tc-snps-gz", type=Path, required=True)
    ap.add_argument("--out-prefix", type=Path, required=True)
    args = ap.parse_args()

    ht2_reads, ht2_rate = parse_hisat2_log(args.hisat2_log)

    bins100k = load_bins(args.bins100k_bed)
    bins500k = load_bins(args.bins500k_bed)
    gids, genes_by_chr = load_genes(args.genes_gz)

    cnt100k: dict[tuple[str, int], int] = defaultdict(int)
    cnt500k: dict[tuple[str, int], int] = defaultdict(int)
    gene_cnt = [0] * len(gids)
    total_reads_chr1_19 = 0

    # 1. Single pass over BAM for unbiased N-masked 100k/500k bins & per-gene WGS depth
    p_view = subprocess.Popen(
        ["samtools", "view", "-F", "2308", "-q", "30", str(args.bam)] + MAIN_CHRS,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    assert p_view.stdout is not None
    for line in p_view.stdout:
        c = line.split("\t", 5)
        ch = c[2]
        pos1 = int(c[3])
        total_reads_chr1_19 += 1
        cnt100k[(ch, (pos1 - 1) // 100_000)] += 1
        cnt500k[(ch, (pos1 - 1) // 500_000)] += 1
        gtup = genes_by_chr.get(ch)
        if gtup is not None:
            starts, ends, idxs, max_len = gtup
            i = bisect.bisect_right(starts, pos1) - 1
            j = i
            while j >= 0 and pos1 - starts[j] <= max_len:
                if starts[j] <= pos1 <= ends[j]:
                    gene_cnt[idxs[j]] += 1
                j -= 1
    _, err_v = p_view.communicate()
    if p_view.returncode != 0:
        sys.exit(f"ERROR: samtools view failed: {err_v}")

    # 2. Stream pre-computed parallel bcftools mpileup output from stdin
    wgs_diag = load_wgs_diag_snps(args.wgs_diag_snps_gz)
    mat_tc = load_tc_snps(args.mat_tc_snps_gz)
    pat_tc = load_tc_snps(args.pat_tc_snps_gz)

    bin500_delt: dict[tuple[str, int], int] = defaultdict(int)
    bin500_nig: dict[tuple[str, int], int] = defaultdict(int)
    bin500_nsnp: dict[tuple[str, int], int] = defaultdict(int)
    rb_d_refD = rb_n_refD = rb_d_refN = rb_n_refN = 0
    total_diag_reads = 0

    mat_obs: list[tuple[int, int, int]] = []  # (snp_idx, u_cnt, s_cnt)
    pat_obs: list[tuple[int, int, int]] = []
    mat_u_tot = mat_s_tot = pat_u_tot = pat_s_tot = 0
    mat_rb = [0, 0, 0, 0]  # u_refU, s_refU, u_refS, s_refS
    pat_rb = [0, 0, 0, 0]

    for line in sys.stdin:
        if not line.strip():
            continue
        c = line.rstrip("\n").split("\t")
        if len(c) < 5:
            continue
        ch = c[0]
        pos1 = int(c[1])
        mp_ref = c[2].upper()
        ad_str = c[4]
        if not ad_str or ad_str == ".":
            continue

        d_info = wgs_diag.get(ch, {}).get(pos1)
        m_info = mat_tc.get(ch, {}).get(pos1)
        p_info = pat_tc.get(ch, {}).get(pos1)
        if d_info is None and m_info is None and p_info is None:
            continue

        alleles = [mp_ref] + [a.upper() for a in c[3].split(",") if a and a != "."]
        vals = [int(v) if v.isdigit() else 0 for v in ad_str.split(",")]
        ac: dict[str, int] = {}
        for a, v in zip(alleles, vals):
            if v > 0:
                ac[a] = ac.get(a, 0) + v

        if d_info is not None:
            exp_ref, d_base, n_base, rm = d_info
            if mp_ref != exp_ref:
                sys.exit(f"ERROR: REF mismatch at diag SNP {ch}:{pos1}: {mp_ref} vs {exp_ref}")
            dc = ac.get(d_base, 0)
            nc = ac.get(n_base, 0)
            if dc + nc > 0:
                bkey = (ch, (pos1 - 1) // 500_000)
                bin500_delt[bkey] += dc
                bin500_nig[bkey] += nc
                bin500_nsnp[bkey] += 1
                total_diag_reads += dc + nc
                if rm == "D":
                    rb_d_refD += dc
                    rb_n_refD += nc
                elif rm == "N":
                    rb_d_refN += dc
                    rb_n_refN += nc

        if m_info is not None:
            sidx, exp_ref, u_base, s_base, rm = m_info
            if mp_ref != exp_ref:
                sys.exit(f"ERROR: REF mismatch at mat TC SNP {ch}:{pos1}: {mp_ref} vs {exp_ref}")
            uc = ac.get(u_base, 0)
            sc = ac.get(s_base, 0)
            if uc + sc > 0:
                mat_obs.append((sidx, uc, sc))
                mat_u_tot += uc
                mat_s_tot += sc
                if rm == "U":
                    mat_rb[0] += uc
                    mat_rb[1] += sc
                elif rm == "S":
                    mat_rb[2] += uc
                    mat_rb[3] += sc

        if p_info is not None:
            sidx, exp_ref, u_base, s_base, rm = p_info
            if mp_ref != exp_ref:
                sys.exit(f"ERROR: REF mismatch at pat TC SNP {ch}:{pos1}: {mp_ref} vs {exp_ref}")
            uc = ac.get(u_base, 0)
            sc = ac.get(s_base, 0)
            if uc + sc > 0:
                pat_obs.append((sidx, uc, sc))
                pat_u_tot += uc
                pat_s_tot += sc
                if rm == "U":
                    pat_rb[0] += uc
                    pat_rb[1] += sc
                elif rm == "S":
                    pat_rb[2] += uc
                    pat_rb[3] += sc

    mat_obs.sort(key=lambda x: x[0])
    pat_obs.sort(key=lambda x: x[0])

    # 3. Write compact outputs
    args.out_prefix.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(str(args.out_prefix) + "_bins100k.tsv.gz", "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("bin_id\tchrom\tstart0\tend0\treads\n")
        for ch, s0, e0, bid in bins100k:
            bidx = int(bid.split(":")[1])
            fh.write(f"{bid}\t{ch}\t{s0}\t{e0}\t{cnt100k[(ch, bidx)]}\n")

    with gzip.open(str(args.out_prefix) + "_bins500k.tsv.gz", "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("bin_id\tchrom\tstart0\tend0\treads\tdelt_reads\tnig_reads\tn_diag_snps\n")
        for ch, s0, e0, bid in bins500k:
            bidx = int(bid.split(":")[1])
            fh.write(
                f"{bid}\t{ch}\t{s0}\t{e0}\t{cnt500k[(ch, bidx)]}\t"
                f"{bin500_delt[(ch, bidx)]}\t{bin500_nig[(ch, bidx)]}\t{bin500_nsnp[(ch, bidx)]}\n"
            )

    with gzip.open(str(args.out_prefix) + "_genes.tsv.gz", "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("gene_id\twgs_reads\n")
        for gid, cnt in zip(gids, gene_cnt):
            fh.write(f"{gid}\t{cnt}\n")

    with gzip.open(str(args.out_prefix) + "_mat_tc.tsv.gz", "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("snp_idx\tu\ts\n")
        for sidx, uc, sc in mat_obs:
            fh.write(f"{sidx}\t{uc}\t{sc}\n")

    with gzip.open(str(args.out_prefix) + "_pat_tc.tsv.gz", "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("snp_idx\tu\ts\n")
        for sidx, uc, sc in pat_obs:
            fh.write(f"{sidx}\t{uc}\t{sc}\n")

    tot_d = sum(bin500_delt.values())
    tot_n = sum(bin500_nig.values())
    f_d_refD = rb_d_refD / (rb_d_refD + rb_n_refD) if (rb_d_refD + rb_n_refD) > 0 else None
    f_d_refN = rb_d_refN / (rb_d_refN + rb_n_refN) if (rb_d_refN + rb_n_refN) > 0 else None
    delta_rb = (f_d_refD - f_d_refN) if (f_d_refD is not None and f_d_refN is not None) else None

    qc_pass = (
        ht2_reads == args.expected_reads
        and ht2_rate is not None
        and ht2_rate >= 25.0
        and total_reads_chr1_19 >= 30_000
        and total_diag_reads >= 500
        and len(mat_obs) >= 1_000
        and len(pat_obs) >= 1_000
    )
    qc = {
        "genotype": args.genotype,
        "expected_reads": args.expected_reads,
        "hisat2_reads": ht2_reads,
        "hisat2_overall_align_pct": ht2_rate,
        "total_mapped_q30_reads_chr1_19": total_reads_chr1_19,
        "total_diag_snp_reads": total_diag_reads,
        "genome_f_nig_wgs": round(tot_n / (tot_d + tot_n), 5) if (tot_d + tot_n) > 0 else None,
        "diag_refbias_f_delt_refD": round(f_d_refD, 5) if f_d_refD is not None else None,
        "diag_refbias_f_delt_refN": round(f_d_refN, 5) if f_d_refN is not None else None,
        "diag_refbias_delta_refD_minus_refN": round(delta_rb, 5) if delta_rb is not None else None,
        "diag_refbias_counts": [rb_d_refD, rb_n_refD, rb_d_refN, rb_n_refN],
        "mat_tc_covered_sites": len(mat_obs),
        "mat_tc_unique_reads": mat_u_tot,
        "mat_tc_shared_reads": mat_s_tot,
        "mat_tc_unique_frac": round(mat_u_tot / (mat_u_tot + mat_s_tot), 5) if (mat_u_tot + mat_s_tot) > 0 else None,
        "mat_tc_refbias_counts": mat_rb,
        "pat_tc_covered_sites": len(pat_obs),
        "pat_tc_unique_reads": pat_u_tot,
        "pat_tc_shared_reads": pat_s_tot,
        "pat_tc_unique_frac": round(pat_u_tot / (pat_u_tot + pat_s_tot), 5) if (pat_u_tot + pat_s_tot) > 0 else None,
        "pat_tc_refbias_counts": pat_rb,
        "pass": qc_pass,
    }
    qcp = Path(str(args.out_prefix) + "_wgs_nmask_qc.json")
    tmp = qcp.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(qc, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp, qcp)
    print("C6_F1_WGS_QC:", json.dumps(qc))
    if not qc_pass:
        sys.exit(f"ERROR: CODE6 N-masked F1 WGS QC failed for {args.genotype}")


if __name__ == "__main__":
    main()
