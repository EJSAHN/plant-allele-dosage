"""Call species-diagnostic fixed SNPs (maternal-invariant P. deltoides SO598SL & SO546SL vs
paternal P. nigra SO361SL), mother-discriminating SNPs, INDEL proximity distances, and build
the comprehensive N-masked Pop_tri_v4 FASTA across chr 1-19.
"""
from __future__ import annotations

import argparse
import bisect
import gzip
import hashlib
import json
import os
import sys
from collections import defaultdict
from pathlib import Path

BASES = {"A", "C", "G", "T"}


def parse_ad_major(ref: str, alt_str: str, ad_str: str) -> tuple[str | None, int, float]:
    """Return (major_base, total_acgt_dp, purity) from a bcftools REF, ALT, AD triplet."""
    if not ad_str or ad_str == ".":
        return None, 0, 0.0
    alleles = [ref.upper()]
    if alt_str and alt_str != ".":
        alleles.extend(a.upper() for a in alt_str.split(","))
    counts = [int(v) if v.isdigit() else 0 for v in ad_str.split(",")]
    base_dp: dict[str, int] = {}
    tot = 0
    for a, c in zip(alleles, counts):
        if a in BASES and c > 0:
            base_dp[a] = base_dp.get(a, 0) + c
            tot += c
    if tot == 0:
        return None, 0, 0.0
    maj_b, maj_c = max(base_dp.items(), key=lambda kv: kv[1])
    return maj_b, tot, maj_c / tot


def load_unique_exons(path_gz: Path) -> dict[str, tuple[list[int], list[int], list[str]]]:
    by_chr: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    with gzip.open(path_gz, "rt", encoding="utf-8") as fh:
        _ = fh.readline()
        for line in fh:
            if not line.strip():
                continue
            ch, s0, e0, gid = line.rstrip("\n").split("\t")
            by_chr[ch].append((int(s0), int(e0), gid))
    out = {}
    for ch, ivs in by_chr.items():
        ivs.sort()
        out[ch] = ([x[0] for x in ivs], [x[1] for x in ivs], [x[2] for x in ivs])
    return out


def lookup_gene(exon_idx: dict[str, tuple[list[int], list[int], list[str]]], ch: str, pos1: int) -> str | None:
    tup = exon_idx.get(ch)
    if tup is None:
        return None
    starts, ends, gids = tup
    p0 = pos1 - 1
    i = bisect.bisect_right(starts, p0) - 1
    if i >= 0 and starts[i] <= p0 < ends[i]:
        return gids[i]
    return None


def nearest_dist(sorted_pos: list[int], pos1: int) -> int:
    if not sorted_pos:
        return 9999
    i = bisect.bisect_left(sorted_pos, pos1)
    best = 9999
    if i < len(sorted_pos):
        best = min(best, abs(sorted_pos[i] - pos1))
    if i > 0:
        best = min(best, abs(pos1 - sorted_pos[i - 1]))
    return best


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--in-fasta", type=Path, required=True)
    ap.add_argument("--out-nmask-fasta", type=Path, required=True)
    ap.add_argument("--unique-exons-gz", type=Path, required=True)
    ap.add_argument("--snp-tsv-dir", type=Path, required=True)
    ap.add_argument("--indel-tsv-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--wgs-thin-bp", type=int, default=250)
    ap.add_argument("--min-dp-598", type=int, default=10)
    ap.add_argument("--min-dp-546", type=int, default=6)
    ap.add_argument("--min-dp-361", type=int, default=10)
    ap.add_argument("--min-purity", type=float, default=0.95)
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    exon_idx = load_unique_exons(args.unique_exons_gz)

    # 1. Load parental INDEL positions per chromosome
    indel_pos: dict[str, list[int]] = defaultdict(list)
    n_indels_total = 0
    for ch_i in range(1, 20):
        ch = str(ch_i)
        p = args.indel_tsv_dir / f"indels_chr{ch}.tsv"
        if not p.exists():
            continue
        with p.open("r", encoding="utf-8") as fh:
            for line in fh:
                if not line.strip():
                    continue
                c = line.rstrip("\n").split("\t")
                pos1 = int(c[1])
                ref_len = len(c[2])
                indel_pos[ch].append(pos1)
                if ref_len > 1:
                    indel_pos[ch].append(pos1 + ref_len - 1)
                n_indels_total += 1
        indel_pos[ch].sort()

    # 2. Scan all 19 parental SNP query files:
    #    format: chrom pos ref alt qual ad_598 ad_546 ad_361
    mask_pos: dict[str, set[int]] = defaultdict(set)
    exonic_diag_rows: list[tuple] = []
    wgs_diag_rows: list[tuple] = []
    mother_diag_rows: list[tuple] = []

    n_all_snps = 0
    n_species_diag_all = 0
    ref_match_counts = {"D": 0, "N": 0, "O": 0}
    exonic_genes_covered: set[str] = set()

    for ch_i in range(1, 20):
        ch = str(ch_i)
        p = args.snp_tsv_dir / f"snps_chr{ch}.tsv"
        if not p.exists():
            continue
        last_wgs_pos = -10**9
        ch_indels = indel_pos.get(ch, [])
        with p.open("r", encoding="utf-8") as fh:
            for line in fh:
                if not line.strip():
                    continue
                c = line.rstrip("\n").split("\t")
                if len(c) < 8:
                    continue
                pos1 = int(c[1])
                ref = c[2].upper()
                alt = c[3].upper()
                if len(ref) != 1 or ref not in BASES:
                    continue

                # Mask ANY parental SNP site (already QUAL>=20 & any ALT>=2 filtered by caller)
                mask_pos[ch].add(pos1)
                n_all_snps += 1

                b598, dp598, pur598 = parse_ad_major(ref, alt, c[5])
                b546, dp546, pur546 = parse_ad_major(ref, alt, c[6])
                b361, dp361, pur361 = parse_ad_major(ref, alt, c[7])
                if b598 is None or b546 is None or b361 is None:
                    continue

                gid = lookup_gene(exon_idx, ch, pos1)

                # Species-diagnostic fixed SNP (maternal-invariant: SO598SL == SO546SL = SO361SL)
                if (
                    dp598 >= args.min_dp_598 and pur598 >= args.min_purity
                    and dp546 >= args.min_dp_546 and pur546 >= args.min_purity
                    and dp361 >= args.min_dp_361 and pur361 >= args.min_purity
                    and b598 == b546 and b598 != b361
                ):
                    n_species_diag_all += 1
                    rm = "D" if ref == b598 else ("N" if ref == b361 else "O")
                    idist = nearest_dist(ch_indels, pos1)
                    if gid is not None:
                        exonic_diag_rows.append((ch, pos1, ref, b598, b361, rm, gid, idist))
                        ref_match_counts[rm] += 1
                        exonic_genes_covered.add(gid)
                    if idist >= 50 and (pos1 - last_wgs_pos >= args.wgs_thin_bp):
                        wgs_diag_rows.append((ch, pos1, ref, b598, b361, rm))
                        last_wgs_pos = pos1

                # Mother-discriminating exonic SNP (SO598SL = SO546SL, at least one = SO361SL)
                elif (
                    gid is not None
                    and dp598 >= args.min_dp_598 and pur598 >= args.min_purity
                    and dp546 >= max(args.min_dp_546, 8) and pur546 >= args.min_purity
                    and dp361 >= args.min_dp_361 and pur361 >= args.min_purity
                    and b598 != b546
                ):
                    idist = nearest_dist(ch_indels, pos1)
                    if idist >= 50:
                        mother_diag_rows.append((ch, pos1, ref, b598, b546, b361, gid))

    # 3. Write diagnostic SNP tables & BED files
    def write_diag_tsv_bed(rows, header, tsv_gz: Path, bed_p: Path):
        with gzip.open(tsv_gz, "wt", encoding="utf-8", newline="\n") as ft, bed_p.open("w", encoding="utf-8", newline="\n") as fb:
            ft.write(header + "\n")
            for r in rows:
                ft.write("\t".join(map(str, r)) + "\n")
                fb.write(f"{r[0]}\t{r[1] - 1}\t{r[1]}\n")

    write_diag_tsv_bed(
        exonic_diag_rows,
        "chrom\tpos\tref\tdelt_base\tnig_base\tref_match\tgene_id\tmin_indel_dist",
        args.out_dir / "exonic_diag_snps.tsv.gz",
        args.out_dir / "exonic_diag_snps.bed",
    )
    # Compact per-gene diagnostic SNP counts (enables divergence-density vs dosage-dispersion test)
    g_snp_stats: dict[str, list[int]] = defaultdict(lambda: [0, 0, 0, 0, 0])  # total, ifree50, ifree100, refD, refN
    for _, _, _, _, _, rm, gid, idist in exonic_diag_rows:
        st = g_snp_stats[gid]
        st[0] += 1
        if idist >= 50:
            st[1] += 1
        if idist >= 100:
            st[2] += 1
        if rm == "D":
            st[3] += 1
        elif rm == "N":
            st[4] += 1
    with gzip.open(args.out_dir / "exonic_diag_snps_gene_summary.tsv.gz", "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("gene_id\tn_diag_snps\tn_diag_snps_ifree50\tn_diag_snps_ifree100\tn_diag_snps_refD\tn_diag_snps_refN\n")
        for gid in sorted(g_snp_stats):
            st = g_snp_stats[gid]
            fh.write(f"{gid}\t{st[0]}\t{st[1]}\t{st[2]}\t{st[3]}\t{st[4]}\n")
    write_diag_tsv_bed(
        wgs_diag_rows,
        "chrom\tpos\tref\tdelt_base\tnig_base\tref_match",
        args.out_dir / "wgs_diag_snps.tsv.gz",
        args.out_dir / "wgs_diag_snps.bed",
    )
    write_diag_tsv_bed(
        mother_diag_rows,
        "chrom\tpos\tref\tso598_base\tso546_base\tso361_base\tgene_id",
        args.out_dir / "mother_diag_snps.tsv.gz",
        args.out_dir / "mother_diag_snps.bed",
    )

    # Combined sorted unique BED for single-pass RNA mpileup (exonic_diag U mother_diag)
    # Plus 6 balanced chromosome-group BEDs for 6-way parallel bcftools mpileup in Stage 2
    union_sites = sorted(
        {(r[0], r[1]) for r in exonic_diag_rows} | {(r[0], r[1]) for r in mother_diag_rows},
        key=lambda x: (int(x[0]), x[1]),
    )
    chr_groups = {
        "1": {"1", "19"},
        "2": {"2", "17", "18"},
        "3": {"3", "14", "15", "16"},
        "4": {"4", "5", "13"},
        "5": {"6", "11", "12"},
        "6": {"7", "8", "9", "10"},
    }
    split_dir = args.out_dir / "split_beds"
    split_dir.mkdir(exist_ok=True)
    grp_fhs = {g: (split_dir / f"grp_{g}.bed").open("w", encoding="utf-8", newline="\n") for g in chr_groups}
    with (args.out_dir / "rna_target_snps.bed").open("w", encoding="utf-8", newline="\n") as fb:
        for ch, pos1 in union_sites:
            bed_ln = f"{ch}\t{pos1 - 1}\t{pos1}\n"
            fb.write(bed_ln)
            for g, cset in chr_groups.items():
                if ch in cset:
                    grp_fhs[g].write(bed_ln)
                    break
    for fh in grp_fhs.values():
        fh.close()

    # 4. Build N-masked FASTA preserving exact sequence count & lengths
    seq_lens_in: dict[str, int] = {}
    seq_lens_out: dict[str, int] = {}
    masked_per_chr: dict[str, int] = defaultdict(int)
    oob = 0
    sha = hashlib.sha256()

    def flush(fout, name: str, hdr: str, chunks: list[str]) -> None:
        nonlocal oob
        seq = "".join(chunks)
        seq_lens_in[name] = len(seq)
        arr = bytearray(seq.encode("ascii"))
        pset = mask_pos.get(name)
        if pset:
            L = len(arr)
            nm = 0
            for p1 in pset:
                idx = p1 - 1
                if 0 <= idx < L:
                    if arr[idx] != 78 and arr[idx] != 110:
                        arr[idx] = 78
                    nm += 1
                else:
                    oob += 1
            masked_per_chr[name] = nm
        seq_lens_out[name] = len(arr)
        hb = (hdr + "\n").encode("ascii")
        fout.write(hb)
        sha.update(hb)
        for i in range(0, len(arr), 60):
            ln = bytes(arr[i:i + 60]) + b"\n"
            fout.write(ln)
            sha.update(ln)

    tmp_fa = args.out_nmask_fasta.with_suffix(".fa.tmp")
    cur_name: str | None = None
    cur_hdr = ""
    chunks: list[str] = []
    with args.in_fasta.open("r", encoding="utf-8") as fin, tmp_fa.open("wb") as fout:
        for raw in fin:
            line = raw.rstrip("\r\n")
            if line.startswith(">"):
                if cur_name is not None:
                    flush(fout, cur_name, cur_hdr, chunks)
                cur_hdr = line
                cur_name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
        if cur_name is not None:
            flush(fout, cur_name, cur_hdr, chunks)
    os.replace(tmp_fa, args.out_nmask_fasta)

    lengths_identical = (seq_lens_in == seq_lens_out)
    nmask_ok = lengths_identical and oob == 0 and sum(masked_per_chr.values()) > 0
    nmask_qc = {
        "n_seqs": len(seq_lens_out),
        "lengths_identical": lengths_identical,
        "out_of_bounds": oob,
        "total_masked_positions": sum(masked_per_chr.values()),
        "masked_per_chr": dict(sorted(masked_per_chr.items(), key=lambda kv: int(kv[0]) if kv[0].isdigit() else 999)),
        "nmask_fasta_sha256": sha.hexdigest(),
        "pass": nmask_ok,
    }
    (args.out_dir / "nmask_qc.json").write_text(json.dumps(nmask_qc, indent=2) + "\n", encoding="utf-8")

    snps_qc = {
        "n_parent_snps_masked": n_all_snps,
        "n_parent_indels_called": n_indels_total,
        "n_species_diag_snps_all_chr1_19": n_species_diag_all,
        "n_exonic_diag_snps": len(exonic_diag_rows),
        "n_exonic_diag_snps_indelfree50": sum(1 for r in exonic_diag_rows if r[7] >= 50),
        "n_exonic_diag_genes": len(exonic_genes_covered),
        "exonic_ref_match_counts": ref_match_counts,
        "n_wgs_thinned_diag_snps": len(wgs_diag_rows),
        "n_mother_discriminating_exonic_snps": len(mother_diag_rows),
        "n_rna_union_target_snps": len(union_sites),
        "pass": nmask_ok and len(exonic_diag_rows) > 0 and len(wgs_diag_rows) > 0,
    }
    (args.out_dir / "parent_snps_qc.json").write_text(json.dumps(snps_qc, indent=2) + "\n", encoding="utf-8")
    print("PARENT_SNPS_QC:", json.dumps(snps_qc))
    if not snps_qc["pass"]:
        sys.exit("ERROR: Parental SNP discovery or N-mask build failed QC!")


if __name__ == "__main__":
    main()
