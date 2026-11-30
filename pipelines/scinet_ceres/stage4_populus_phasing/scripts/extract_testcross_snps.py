"""Extract strictly filtered, N-mask-verified, read-independent maternal (SO598SL het / SO361SL hom)
and paternal (SO361SL het / SO598SL hom) pseudo-testcross SNP panels across Pop_tri_v4 chr 1-19.

Design safeguards:
1) Depth caps calibrated to empirical parental WGS depths (SO598SL mean 15.6x -> [10, 45];
   SO361SL mean 11.4x -> [8/10, 35]) to eliminate collapsed paralogs and repetitive loci.
2) Strict biallelic ACGT purity (>=0.98), heterozygote allele balance [0.25, 0.75] with >=4 minor reads,
   and homozygote purity >=0.98 in the opposite parent.
3) Exclusion of all sites within +/-50 bp of any parental INDEL (across all 3 parents).
4) Hard verification against CODE5 pop_tri_v4_nmask.fa: only sites literally masked to 'N' are retained
   for phasing, guaranteeing zero reference-allele mapping bias at every testcross SNP.
5) Minimum spacing >=100 bp between consecutive SNPs within each panel, ensuring read-level statistical
   independence across 50-100 bp SE F1 WGS reads (including strict independence in 50/50 split-half QC).
"""
from __future__ import annotations

import argparse
import bisect
import gzip
import json
import os
import sys
from collections import defaultdict
from pathlib import Path

BASES = {"A", "C", "G", "T"}
MAIN_CHRS = [str(i) for i in range(1, 20)]

# 4 balanced chromosome groups (~97-98 Mb each) for parallel bcftools mpileup in Stage 1
CHR_GROUPS = {
    "1": ["1", "14", "15", "19"],
    "2": ["2", "6", "16", "18"],
    "3": ["3", "5", "10", "12", "17"],
    "4": ["4", "7", "8", "9", "11", "13"],
}


def load_fasta_chr_seqs(fasta_path: Path, target_chrs: set[str]) -> dict[str, str]:
    seqs: dict[str, str] = {}
    cur_name: str | None = None
    chunks: list[str] = []
    with fasta_path.open("r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if line.startswith(">"):
                if cur_name in target_chrs:
                    seqs[cur_name] = "".join(chunks).upper()
                cur_name = line[1:].split()[0]
                chunks = []
            elif cur_name in target_chrs:
                chunks.append(line)
        if cur_name in target_chrs:
            seqs[cur_name] = "".join(chunks).upper()
    return seqs


def parse_ad_counts(ref: str, alt_str: str, ad_str: str) -> tuple[list[tuple[str, int]], int]:
    """Return (sorted_acgt_counts_desc, total_all_allele_dp)."""
    if not ad_str or ad_str == ".":
        return [], 0
    alleles = [ref.upper()]
    if alt_str and alt_str != ".":
        alleles.extend(a.upper() for a in alt_str.split(","))
    counts = [int(v) if v.isdigit() else 0 for v in ad_str.split(",")]
    base_dp: dict[str, int] = {}
    tot_all = 0
    for a, c in zip(alleles, counts):
        tot_all += c
        if a in BASES and c > 0:
            base_dp[a] = base_dp.get(a, 0) + c
    ranked = sorted(base_dp.items(), key=lambda kv: (-kv[1], kv[0]))
    return ranked, tot_all


def is_clean_het(
    ranked: list[tuple[str, int]],
    tot_dp: int,
    min_dp: int,
    max_dp: int,
    min_minor: int,
    min_ab: float,
) -> tuple[str, str] | None:
    if tot_dp < min_dp or tot_dp > max_dp or len(ranked) < 2:
        return None
    (b1, c1), (b2, c2) = ranked[0], ranked[1]
    if (c1 + c2) / tot_dp < 0.98:
        return None
    if c2 < min_minor:
        return None
    ab = c2 / (c1 + c2)
    if ab < min_ab:
        return None
    return b1, b2


def is_clean_hom(
    ranked: list[tuple[str, int]],
    tot_dp: int,
    min_dp: int,
    max_dp: int,
    min_purity: float = 0.98,
) -> str | None:
    if tot_dp < min_dp or tot_dp > max_dp or not ranked:
        return None
    b1, c1 = ranked[0]
    if c1 / tot_dp < min_purity:
        return None
    return b1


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
    ap.add_argument("--unmasked-fasta", type=Path, required=True)
    ap.add_argument("--nmask-fasta", type=Path, required=True)
    ap.add_argument("--wgs-diag-snps-gz", type=Path, required=True)
    ap.add_argument("--snp-tsv-dir", type=Path, required=True)
    ap.add_argument("--indel-tsv-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--min-spacing-bp", type=int, default=100)
    ap.add_argument("--min-indel-dist", type=int, default=50)
    # Calibrated to CODE5 parental WGS mean depths: SO598SL=15.6x, SO361SL=11.38x
    ap.add_argument("--dp598-het-min", type=int, default=10)
    ap.add_argument("--dp598-het-max", type=int, default=45)
    ap.add_argument("--dp598-hom-min", type=int, default=10)
    ap.add_argument("--dp598-hom-max", type=int, default=45)
    ap.add_argument("--dp361-het-min", type=int, default=10)
    ap.add_argument("--dp361-het-max", type=int, default=35)
    ap.add_argument("--dp361-hom-min", type=int, default=8)
    ap.add_argument("--dp361-hom-max", type=int, default=35)
    ap.add_argument("--min-minor-reads", type=int, default=4)
    ap.add_argument("--min-allele-balance", type=float, default=0.25)
    args = ap.parse_args()

    # Sanity-check chromosome group partition
    all_grp_chrs = [c for lst in CHR_GROUPS.values() for c in lst]
    assert sorted(all_grp_chrs, key=int) == MAIN_CHRS and len(all_grp_chrs) == 19

    args.out_dir.mkdir(parents=True, exist_ok=True)
    main_set = set(MAIN_CHRS)

    # 1. Load unmasked & N-masked chr 1-19 sequences to verify REF & N-mask status
    unmask_seqs = load_fasta_chr_seqs(args.unmasked_fasta, main_set)
    nmask_seqs = load_fasta_chr_seqs(args.nmask_fasta, main_set)
    for ch in MAIN_CHRS:
        if ch not in unmask_seqs or ch not in nmask_seqs:
            sys.exit(f"ERROR: Missing chromosome {ch} in reference FASTA.")
        if len(unmask_seqs[ch]) != len(nmask_seqs[ch]):
            sys.exit(f"ERROR: Length mismatch between unmasked and N-masked FASTA on chr {ch}.")

    # 2. Load parental INDEL coordinates per chromosome
    indel_pos: dict[str, list[int]] = defaultdict(list)
    n_indels_total = 0
    for ch in MAIN_CHRS:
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

    # 3. Extract maternal & paternal pseudo-testcross SNPs
    mat_rows: list[tuple] = []
    pat_rows: list[tuple] = []
    mat_per_chr: dict[str, int] = {}
    pat_per_chr: dict[str, int] = {}
    mat_ref_match = {"U": 0, "S": 0, "O": 0}
    pat_ref_match = {"U": 0, "S": 0, "O": 0}

    stats = {
        "n_raw_parent_snps_scanned": 0,
        "mat_candidates_pre_nmask_spacing": 0,
        "mat_dropped_not_nmasked": 0,
        "mat_dropped_spacing": 0,
        "pat_candidates_pre_nmask_spacing": 0,
        "pat_dropped_not_nmasked": 0,
        "pat_dropped_spacing": 0,
        "ref_base_mismatches": 0,
    }

    for ch in MAIN_CHRS:
        p = args.snp_tsv_dir / f"snps_chr{ch}.tsv"
        if not p.exists():
            sys.exit(f"ERROR: Missing SNP file {p}")
        ch_indels = indel_pos.get(ch, [])
        u_seq = unmask_seqs[ch]
        n_seq = nmask_seqs[ch]
        last_mat = -10**9
        last_pat = -10**9
        m_cnt = 0
        p_cnt = 0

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
                stats["n_raw_parent_snps_scanned"] += 1

                if pos1 < 1 or pos1 > len(u_seq):
                    continue
                if u_seq[pos1 - 1] != ref:
                    stats["ref_base_mismatches"] += 1
                    continue

                r598, dp598 = parse_ad_counts(ref, alt, c[5])
                r361, dp361 = parse_ad_counts(ref, alt, c[7])

                # Check Maternal Testcross: SO598SL = HET, SO361SL = HOM
                het598 = is_clean_het(
                    r598, dp598,
                    args.dp598_het_min, args.dp598_het_max,
                    args.min_minor_reads, args.min_allele_balance,
                )
                if het598 is not None:
                    hom361 = is_clean_hom(r361, dp361, args.dp361_hom_min, args.dp361_hom_max)
                    if hom361 is not None and hom361 in het598:
                        if nearest_dist(ch_indels, pos1) >= args.min_indel_dist:
                            stats["mat_candidates_pre_nmask_spacing"] += 1
                            if n_seq[pos1 - 1] != "N":
                                stats["mat_dropped_not_nmasked"] += 1
                            elif pos1 - last_mat < args.min_spacing_bp:
                                stats["mat_dropped_spacing"] += 1
                            else:
                                shared_b = hom361
                                uniq_b = het598[1] if het598[0] == shared_b else het598[0]
                                rm = "U" if ref == uniq_b else ("S" if ref == shared_b else "O")
                                mat_ref_match[rm] += 1
                                mat_rows.append((len(mat_rows), ch, pos1, ref, uniq_b, shared_b, rm, dp598, dp361))
                                last_mat = pos1
                                m_cnt += 1
                    continue

                # Check Paternal Testcross: SO361SL = HET, SO598SL = HOM
                het361 = is_clean_het(
                    r361, dp361,
                    args.dp361_het_min, args.dp361_het_max,
                    args.min_minor_reads, args.min_allele_balance,
                )
                if het361 is not None:
                    hom598 = is_clean_hom(r598, dp598, args.dp598_hom_min, args.dp598_hom_max)
                    if hom598 is not None and hom598 in het361:
                        if nearest_dist(ch_indels, pos1) >= args.min_indel_dist:
                            stats["pat_candidates_pre_nmask_spacing"] += 1
                            if n_seq[pos1 - 1] != "N":
                                stats["pat_dropped_not_nmasked"] += 1
                            elif pos1 - last_pat < args.min_spacing_bp:
                                stats["pat_dropped_spacing"] += 1
                            else:
                                shared_b = hom598
                                uniq_b = het361[1] if het361[0] == shared_b else het361[0]
                                rm = "U" if ref == uniq_b else ("S" if ref == shared_b else "O")
                                pat_ref_match[rm] += 1
                                pat_rows.append((len(pat_rows), ch, pos1, ref, uniq_b, shared_b, rm, dp598, dp361))
                                last_pat = pos1
                                p_cnt += 1

        mat_per_chr[ch] = m_cnt
        pat_per_chr[ch] = p_cnt

    # 4. Write maternal & paternal testcross tables atomically
    def write_tc(rows: list[tuple], out_gz: Path) -> None:
        tmp = out_gz.with_suffix(".gz.tmp")
        with gzip.open(tmp, "wt", encoding="utf-8", newline="\n") as fh:
            fh.write("snp_idx\tchrom\tpos\tref\tunique_base\tshared_base\tref_match\tdp_598\tdp_361\n")
            for r in rows:
                fh.write("\t".join(map(str, r)) + "\n")
        os.replace(tmp, out_gz)

    write_tc(mat_rows, args.out_dir / "mat_testcross_snps.tsv.gz")
    write_tc(pat_rows, args.out_dir / "pat_testcross_snps.tsv.gz")

    # 5. Load CODE5 species-diagnostic WGS SNPs and build 4 balanced union BEDs for single-pass Stage 1 mpileup
    union_by_chr: dict[str, set[int]] = defaultdict(set)
    n_wgs_diag_loaded = 0
    n_wgs_diag_nmasked = 0
    with gzip.open(args.wgs_diag_snps_gz, "rt", encoding="utf-8") as fh:
        _ = fh.readline()
        for line in fh:
            if not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            ch, pos1 = c[0], int(c[1])
            if ch in main_set:
                union_by_chr[ch].add(pos1)
                n_wgs_diag_loaded += 1
                if nmask_seqs[ch][pos1 - 1] == "N":
                    n_wgs_diag_nmasked += 1

    for r in mat_rows:
        union_by_chr[r[1]].add(r[2])
    for r in pat_rows:
        union_by_chr[r[1]].add(r[2])

    split_dir = args.out_dir / "wgs_split_beds"
    split_dir.mkdir(exist_ok=True)
    n_union_total = 0
    grp_counts: dict[str, int] = {}
    for gid, ch_list in CHR_GROUPS.items():
        bed_p = split_dir / f"grp_{gid}.bed"
        tmp_b = bed_p.with_suffix(".bed.tmp")
        cnt = 0
        with tmp_b.open("w", encoding="utf-8", newline="\n") as fb:
            for ch in sorted(ch_list, key=int):
                for pos1 in sorted(union_by_chr.get(ch, ())):
                    fb.write(f"{ch}\t{pos1 - 1}\t{pos1}\n")
                    cnt += 1
        os.replace(tmp_b, bed_p)
        grp_counts[f"grp_{gid}"] = cnt
        n_union_total += cnt

    min_mat_chr = min(mat_per_chr.values()) if mat_per_chr else 0
    min_pat_chr = min(pat_per_chr.values()) if pat_per_chr else 0
    qc_pass = (
        stats["ref_base_mismatches"] == 0
        and len(mat_rows) >= 100_000
        and len(pat_rows) >= 100_000
        and min_mat_chr >= 2_000
        and min_pat_chr >= 2_000
        and n_wgs_diag_loaded > 0
        and (n_wgs_diag_nmasked / n_wgs_diag_loaded) >= 0.999
    )

    qc = {
        "n_parent_indels_called": n_indels_total,
        "min_spacing_bp": args.min_spacing_bp,
        "min_indel_dist": args.min_indel_dist,
        "n_mat_testcross_snps": len(mat_rows),
        "n_pat_testcross_snps": len(pat_rows),
        "mat_ref_match_counts": mat_ref_match,
        "pat_ref_match_counts": pat_ref_match,
        "mat_per_chr": mat_per_chr,
        "pat_per_chr": pat_per_chr,
        "n_wgs_diag_snps_loaded": n_wgs_diag_loaded,
        "n_wgs_diag_snps_verified_nmasked": n_wgs_diag_nmasked,
        "n_union_wgs_target_sites": n_union_total,
        "split_bed_counts": grp_counts,
        "filter_stats": stats,
        "pass": qc_pass,
    }
    qc_tmp = args.out_dir / "testcross_snps_qc.json.tmp"
    qc_tmp.write_text(json.dumps(qc, indent=2) + "\n", encoding="utf-8")
    os.replace(qc_tmp, args.out_dir / "testcross_snps_qc.json")
    print("TESTCROSS_SNPS_QC:", json.dumps(qc))
    if not qc_pass:
        sys.exit("ERROR: Testcross SNP extraction failed strict QC thresholds!")


if __name__ == "__main__":
    main()
