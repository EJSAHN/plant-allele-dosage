"""Quantify low-pass F1 Populus WGS:
1) Exact 100-kb & 500-kb bin read counts across chr 1-19
2) Per-gene WGS read counts across all 34,488 chr 1-19 genes
3) Species-diagnostic parental allele counts (delt vs nig) per 500-kb bin via bcftools mpileup
"""
from __future__ import annotations

import argparse
import bisect
import gzip
import json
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
        starts = [x[0] for x in lst]
        ends = [x[1] for x in lst]
        idxs = [x[2] for x in lst]
        max_len = max((e - s for s, e, _ in lst), default=0)
        by_chr[ch] = (starts, ends, idxs, max_len)
    return gids, by_chr


def load_wgs_diag_snps(path_gz: Path) -> dict[tuple[str, int], tuple[str, str, str]]:
    snps = {}
    with gzip.open(path_gz, "rt", encoding="utf-8") as fh:
        _ = fh.readline()
        for line in fh:
            if not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            snps[(c[0], int(c[1]))] = (c[2], c[3], c[4])  # ref, delt_base, nig_base
    return snps


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genotype", required=True)
    ap.add_argument("--bam", type=Path, required=True)
    ap.add_argument("--unmasked-fa", type=Path, required=True)
    ap.add_argument("--genes-gz", type=Path, required=True)
    ap.add_argument("--bins100k-bed", type=Path, required=True)
    ap.add_argument("--bins500k-bed", type=Path, required=True)
    ap.add_argument("--wgs-diag-snps-gz", type=Path, required=True)
    ap.add_argument("--wgs-diag-snps-bed", type=Path, required=True)
    ap.add_argument("--out-prefix", type=Path, required=True)
    args = ap.parse_args()

    bins100k = load_bins(args.bins100k_bed)
    bins500k = load_bins(args.bins500k_bed)
    gids, genes_by_chr = load_genes(args.genes_gz)

    cnt100k: dict[tuple[str, int], int] = defaultdict(int)
    cnt500k: dict[tuple[str, int], int] = defaultdict(int)
    gene_cnt = [0] * len(gids)
    total_reads_chr1_19 = 0

    # 1. Single fast pass over BAM for bin + per-gene WGS read counts
    p_view = subprocess.Popen(
        ["samtools", "view", "-F", "2308", "-q", "20", str(args.bam)] + MAIN_CHRS,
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

    # 2. Parental allele counts per 500-kb bin at species-diagnostic SNPs
    wgs_snps = load_wgs_diag_snps(args.wgs_diag_snps_gz)
    bin500_delt: dict[tuple[str, int], int] = defaultdict(int)
    bin500_nig: dict[tuple[str, int], int] = defaultdict(int)
    bin500_nsnp: dict[tuple[str, int], int] = defaultdict(int)
    total_diag_reads = 0

    p_mp = subprocess.Popen(
        [
            "bcftools", "mpileup", "-Ou", "-B", "-I", "--ignore-RG",
            "-f", str(args.unmasked_fa),
            "-T", str(args.wgs_diag_snps_bed),
            "-q", "20", "-Q", "20", "-d", "200",
            "--annotate", "FORMAT/AD",
            str(args.bam),
        ],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    p_q = subprocess.Popen(
        ["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%AD]\n"],
        stdin=p_mp.stdout,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    assert p_mp.stdout is not None and p_q.stdout is not None
    p_mp.stdout.close()
    for line in p_q.stdout:
        c = line.rstrip("\n").split("\t")
        if len(c) < 5:
            continue
        key = (c[0], int(c[1]))
        info = wgs_snps.get(key)
        if info is None:
            continue
        exp_ref, d_base, n_base = info
        mp_ref = c[2].upper()
        if mp_ref != exp_ref:
            sys.exit(f"ERROR: REF mismatch at {key}: {mp_ref} vs {exp_ref}")
        alleles = [mp_ref] + [a.upper() for a in c[3].split(",") if a and a != "."]
        ad_str = c[4]
        if not ad_str or ad_str == ".":
            continue
        vals = [int(v) if v.isdigit() else 0 for v in ad_str.split(",")]
        d_c = 0
        n_c = 0
        for a, v in zip(alleles, vals):
            if a == d_base:
                d_c += v
            elif a == n_base:
                n_c += v
        if d_c + n_c > 0:
            bkey = (c[0], (key[1] - 1) // 500_000)
            bin500_delt[bkey] += d_c
            bin500_nig[bkey] += n_c
            bin500_nsnp[bkey] += 1
            total_diag_reads += d_c + n_c

    _, err_q = p_q.communicate()
    _, err_mp = p_mp.communicate()
    if p_q.returncode != 0 or p_mp.returncode != 0:
        sys.exit(f"ERROR: bcftools WGS allele pileup failed: mp={p_mp.returncode}, q={p_q.returncode}\n{err_mp.decode(errors='ignore')}\n{err_q}")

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
            fh.write(f"{bid}\t{ch}\t{s0}\t{e0}\t{cnt500k[(ch, bidx)]}\t{bin500_delt[(ch, bidx)]}\t{bin500_nig[(ch, bidx)]}\t{bin500_nsnp[(ch, bidx)]}\n")

    with gzip.open(str(args.out_prefix) + "_genes.tsv.gz", "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("gene_id\twgs_reads\n")
        for gid, cnt in zip(gids, gene_cnt):
            fh.write(f"{gid}\t{cnt}\n")

    tot_d = sum(bin500_delt.values())
    tot_n = sum(bin500_nig.values())
    qc = {
        "genotype": args.genotype,
        "total_mapped_q20_reads_chr1_19": total_reads_chr1_19,
        "total_diag_snp_reads": total_diag_reads,
        "genome_f_nig_wgs": round(tot_n / (tot_d + tot_n), 5) if (tot_d + tot_n) > 0 else None,
        "n_bins100k": len(bins100k),
        "n_bins500k": len(bins500k),
        "n_genes": len(gids),
        "pass": total_reads_chr1_19 >= 30_000 and total_diag_reads >= 500,
    }
    Path(str(args.out_prefix) + "_wgs_qc.json").write_text(json.dumps(qc, indent=2) + "\n", encoding="utf-8")
    print("F1_WGS_QC:", json.dumps(qc))
    if not qc["pass"]:
        sys.exit(f"ERROR: F1 WGS QC failed for {args.genotype}")


if __name__ == "__main__":
    main()
