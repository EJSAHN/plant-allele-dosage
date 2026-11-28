"""Aggregate N-masked F1 Populus WGS (100 genotypes) with strict 2-pass diploid-only normalization,
unbiased genome-wide & per-event core WGS DNA copy-number + allele ratios, and explicit N-mask ref-bias QC.

Computes diploid-calibrated N-masked WGS copy-number bins and de novo CNV calls:
- Uses HISAT2 (--no-spliced-alignment) alignments against the 15.18M-SNP N-masked Pop_tri_v4 genome.
- Performs 2-pass diploid-only normalization (Pass 1 flags tentative non-diploid bins; Pass 2 normalizes
  each tree strictly by its diploid bins and each genomic bin strictly by diploid siblings at that bin).
- Computes both full-segment and strictly core-trimmed (+/-500 kb excluded) 100-kb DNA CN and unbiased
  species-diagnostic DNA allele ratios (f_nig_wgs and r_dna = nig/delt) for every CODE5 CNV event.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import os
import statistics
import sys
from collections import defaultdict
from pathlib import Path

MAIN_CHRS = [str(i) for i in range(1, 20)]


def load_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def median_safe(vals: list[float]) -> float | None:
    return statistics.median(vals) if vals else None


def call_segments_for_geno(
    geno: str,
    bins: list[tuple[str, str, int, int]],
    rel_cn: list[float],
    d_reads: list[int],
    n_reads: list[int],
) -> list[dict]:
    """Call contiguous CN=1 deletions (rel_cn < 0.72) and CN=3 insertions (rel_cn > 1.28) spanning >=3 500-kb bins."""
    by_chr: dict[str, list[int]] = defaultdict(list)
    for i, (_, ch, _, _) in enumerate(bins):
        by_chr[ch].append(i)

    calls = []
    for ch in MAIN_CHRS:
        idxs = by_chr.get(ch, [])
        states = []
        for k, idx in enumerate(idxs):
            win = [rel_cn[idxs[j]] for j in range(max(0, k - 1), min(len(idxs), k + 2)) if rel_cn[idxs[j]] >= 0]
            sm = statistics.median(win) if win else 1.0
            if sm < 0.72:
                states.append("DEL")
            elif sm > 1.28:
                states.append("INS")
            else:
                states.append("DIP")

        k = 0
        while k < len(idxs):
            st = states[k]
            if st == "DIP":
                k += 1
                continue
            k2 = k
            while k2 < len(idxs) and states[k2] == st:
                k2 += 1
            seg_idxs = idxs[k:k2]
            if len(seg_idxs) >= 3:
                s0 = bins[seg_idxs[0]][2]
                e0 = bins[seg_idxs[-1]][3]
                cns = [rel_cn[i] for i in seg_idxs if rel_cn[i] >= 0]
                td = sum(d_reads[i] for i in seg_idxs)
                tn = sum(n_reads[i] for i in seg_idxs)
                fnig = tn / (td + tn) if (td + tn) > 0 else None
                if st == "DEL":
                    if fnig is not None and fnig < 0.15:
                        origin = "paternal_nigra_del"
                    elif fnig is not None and fnig > 0.85:
                        origin = "maternal_deltoides_del"
                    else:
                        origin = "del_unconfirmed_allele"
                else:
                    if fnig is not None and fnig > 0.57:
                        origin = "paternal_nigra_ins"
                    elif fnig is not None and fnig < 0.43:
                        origin = "maternal_deltoides_ins"
                    else:
                        origin = "ins_unconfirmed_allele"
                calls.append({
                    "genotype": geno,
                    "chrom": ch,
                    "start0": s0,
                    "end0": e0,
                    "size_mb": round((e0 - s0) / 1e6, 2),
                    "n_bins_500k": len(seg_idxs),
                    "call_type": st,
                    "median_rel_cn": round(statistics.median(cns), 4) if cns else "NA",
                    "wgs_delt_reads": td,
                    "wgs_nig_reads": tn,
                    "wgs_f_nig": round(fnig, 4) if fnig is not None else "NA",
                    "wgs_r_dna": round(tn / td, 4) if td > 0 else "NA",
                    "parental_origin": origin,
                })
            k = k2
    return calls


def _log2_modal_scale(vals: list[float]) -> float:
    """Find the diploid modal scale of positive bin ratios via shortest-half / sliding-window log2 density.
    Robust even when up to 45% of a tree's genome carries CN=1 deletions or CN=3 insertions!
    """
    pos = sorted(v for v in vals if v > 0.0)
    n = len(pos)
    if n == 0:
        return 1.0
    if n < 20:
        return statistics.median(pos)
    lvals = [math.log2(v) for v in pos]
    # Find the 0.30-wide log2 window (+/-11% around mode) containing the most bins
    half_w = 0.15
    best_cnt = -1
    best_lo = 0
    best_hi = 0
    j = 0
    for i in range(n):
        hi_val = lvals[i] + 2.0 * half_w
        while j < n and lvals[j] <= hi_val:
            j += 1
        cnt = j - i
        if cnt > best_cnt:
            best_cnt = cnt
            best_lo = i
            best_hi = j
    return statistics.median(pos[best_lo:best_hi])


def classify_wgs_ploidy(mat_tc_u: float | None, pat_tc_u: float | None) -> str:
    """Classify whole-genome ploidy strictly from WGS pseudo-testcross unique-allele fractions.
    Expected theoretical values:
      - 2n (1M+1P): mat_tc_u ~ 0.250, pat_tc_u ~ 0.250
      - 3n_1M2P (1M+2P paternal triploid): mat_tc_u ~ 0.167, pat_tc_u ~ 0.333
      - 3n_2M1P (2M+1P maternal triploid): mat_tc_u ~ 0.333, pat_tc_u ~ 0.167
    """
    if mat_tc_u is None or pat_tc_u is None:
        return "UNKNOWN"
    if mat_tc_u < 0.21 and pat_tc_u > 0.30:
        return "3n_1M2P"
    if mat_tc_u > 0.30 and pat_tc_u < 0.21:
        return "3n_2M1P"
    if 0.21 <= mat_tc_u <= 0.30 and 0.21 <= pat_tc_u <= 0.30:
        return "2n"
    return "OTHER_PLOIDY"


def normalize_2pass_diploid(
    genos: list[str],
    bins_meta: list[tuple[str, str, int, int]],
    raw_counts: dict[str, list[int]],
    dip_mask_override: dict[str, list[bool]] | None = None,
    ref_genos: list[str] | None = None,
) -> tuple[dict[str, list[float]], dict[str, list[bool]]]:
    """Exact iterative diploid-only multiplicative normalization: R_{g,i} = d_g * b_i * CN_{g,i}.

    Divides out bin mappability b_i BEFORE estimating each tree's diploid scale d_g (using log2
    highest-density mode followed by diploid-only median), and estimates b_i strictly across
    2n diploid reference siblings (ref_genos) at bin i. Eliminates multi-CNV tree bias,
    recurrent-CNV bin bias, and whole-genome 3n triploid contamination.
    """
    n_bins = len(bins_meta)
    by_chr: dict[str, list[int]] = defaultdict(list)
    for i, (_, ch, _, _) in enumerate(bins_meta):
        by_chr[ch].append(i)

    bin_ref = ref_genos if (ref_genos and len(ref_genos) >= max(2, min(10, len(genos) // 2))) else genos

    # Initial rough sample & bin scales
    d_g: dict[str, float] = {}
    for g in genos:
        nz = [float(v) for v in raw_counts[g] if v > 0]
        d_g[g] = statistics.median(nz) if nz else 1.0

    b_i: list[float] = []
    for i in range(n_bins):
        bm = statistics.median([raw_counts[g][i] / d_g[g] for g in bin_ref])
        b_i.append(bm if bm > 0.1 else -1.0)

    dip_mask: dict[str, list[bool]] = (
        dip_mask_override
        if dip_mask_override is not None
        else {g: [b_i[i] > 0 for i in range(n_bins)] for g in genos}
    )

    n_iters = 1 if dip_mask_override is not None else 3
    for it in range(n_iters):
        # Step 1: Estimate each tree's exact diploid scale d_g on bin-bias-corrected ratios R_{g,i} / b_i
        for g in genos:
            if it == 0 and dip_mask_override is None:
                ratios = [raw_counts[g][i] / b_i[i] for i in range(n_bins) if b_i[i] > 0 and raw_counts[g][i] > 0]
                d_g[g] = _log2_modal_scale(ratios)
            else:
                ratios = [
                    raw_counts[g][i] / b_i[i]
                    for i in range(n_bins)
                    if b_i[i] > 0 and dip_mask[g][i] and raw_counts[g][i] > 0
                ]
                if len(ratios) < max(20, n_bins // 5):
                    ratios = [raw_counts[g][i] / b_i[i] for i in range(n_bins) if b_i[i] > 0 and raw_counts[g][i] > 0]
                    d_g[g] = _log2_modal_scale(ratios)
                else:
                    d_g[g] = statistics.median(ratios)

        # Step 2: Update diploid mask (3-bin median smoothed) when learning mask internally
        if dip_mask_override is None:
            for g in genos:
                dg = d_g[g]
                rcn = [(raw_counts[g][i] / (dg * b_i[i])) if (b_i[i] > 0 and dg > 0) else -1.0 for i in range(n_bins)]
                mask = [True] * n_bins
                for ch in MAIN_CHRS:
                    idxs = by_chr.get(ch, [])
                    for k, idx in enumerate(idxs):
                        win = [rcn[idxs[j]] for j in range(max(0, k - 1), min(len(idxs), k + 2)) if rcn[idxs[j]] >= 0]
                        sm = statistics.median(win) if win else 1.0
                        if sm < 0.78 or sm > 1.22 or rcn[idx] < 0:
                            mask[idx] = False
                dip_mask[g] = mask

        # Step 3: Re-estimate bin mappability b_i strictly from 2n diploid reference siblings at bin i
        for i in range(n_bins):
            dip_vals = [raw_counts[g][i] / d_g[g] for g in bin_ref if dip_mask[g][i] and d_g[g] > 0]
            if len(dip_vals) < max(2, min(10, len(bin_ref) // 2)):
                dip_vals = [raw_counts[g][i] / d_g[g] for g in bin_ref if d_g[g] > 0]
            bm = statistics.median(dip_vals) if dip_vals else -1.0
            b_i[i] = bm if bm > 0.1 else -1.0

    # Final exact tree diploid scale pass after final b_i update
    for g in genos:
        ratios = [
            raw_counts[g][i] / b_i[i]
            for i in range(n_bins)
            if b_i[i] > 0 and dip_mask[g][i] and raw_counts[g][i] > 0
        ]
        if ratios:
            d_g[g] = statistics.median(ratios)

    rel_cn: dict[str, list[float]] = {}
    for g in genos:
        dg = d_g[g]
        rel_cn[g] = [
            round(raw_counts[g][i] / (dg * b_i[i]), 4) if (b_i[i] > 0 and dg > 0) else -1.0
            for i in range(n_bins)
        ]
    return rel_cn, dip_mask


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-root", type=Path, required=True)
    ap.add_argument("--code-dir", type=Path, required=True)
    ap.add_argument("--code5-run-root", type=Path, required=True)
    ap.add_argument("--mode", choices=["smoke", "full"], default="full")
    args = ap.parse_args()

    out_dir = args.run_root / "aggregated"
    out_dir.mkdir(parents=True, exist_ok=True)
    wgs_dir = args.run_root / "wgs_f1_nmask"

    wgs_meta = load_tsv(args.code_dir / "meta" / "f1_wgs100.tsv")
    if args.mode == "smoke":
        wgs_meta = wgs_meta[:2]
    genos = [r["genotype"] for r in wgs_meta]

    # 0. Classify whole-genome ploidy strictly from WGS pseudo-testcross unique-allele fractions
    wgs_qcs: dict[str, dict] = {}
    ploidy_by_geno: dict[str, str] = {}
    ploidy_counts: dict[str, int] = defaultdict(int)
    pl_tmp = out_dir / "poplar100_wgs_ploidy.tsv.tmp"
    with pl_tmp.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("genotype\tmat_tc_u_frac\tpat_tc_u_frac\tgenome_f_nig_wgs\tinferred_wgs_ploidy\texclude_from_2n_learning\n")
        for g in genos:
            q = json.loads((wgs_dir / f"{g}_wgs_nmask_qc.json").read_text(encoding="utf-8"))
            wgs_qcs[g] = q
            pl = classify_wgs_ploidy(q.get("mat_tc_unique_frac"), q.get("pat_tc_unique_frac"))
            ploidy_by_geno[g] = pl
            ploidy_counts[pl] += 1
            excl = 0 if pl == "2n" else 1
            fh.write(
                f"{g}\t{q.get('mat_tc_unique_frac', 'NA')}\t{q.get('pat_tc_unique_frac', 'NA')}\t"
                f"{q.get('genome_f_nig_wgs', 'NA')}\t{pl}\t{excl}\n"
            )
    os.replace(pl_tmp, out_dir / "poplar100_wgs_ploidy.tsv")
    genos_2n = [g for g in genos if ploidy_by_geno[g] == "2n"]

    # 1. Load 500-kb & 100-kb N-masked WGS bin tables
    bins500_meta: list[tuple[str, str, int, int]] = []
    raw500: dict[str, list[int]] = {}
    d500: dict[str, list[int]] = {}
    n500: dict[str, list[int]] = {}
    for g in genos:
        p = wgs_dir / f"{g}_bins500k.tsv.gz"
        r_list, d_list, n_list, cur_meta = [], [], [], []
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            _ = fh.readline()
            for line in fh:
                bid, ch, s0, e0, rds, dr, nr, _ = line.rstrip("\n").split("\t")
                cur_meta.append((bid, ch, int(s0), int(e0)))
                r_list.append(int(rds))
                d_list.append(int(dr))
                n_list.append(int(nr))
        if not bins500_meta:
            bins500_meta = cur_meta
        raw500[g] = r_list
        d500[g] = d_list
        n500[g] = n_list

    rel_cn500, dip_mask500 = normalize_2pass_diploid(genos, bins500_meta, raw500, ref_genos=genos_2n)

    # Map 500-kb diploid mask to 100-kb bins so 100-kb normalization uses the exact same diploid mask
    dip500_lookup: dict[str, dict[tuple[str, int], bool]] = {}
    for g in genos:
        dip500_lookup[g] = {
            (ch, s0 // 500_000): dip_mask500[g][i]
            for i, (_, ch, s0, _) in enumerate(bins500_meta)
        }

    bins100_meta: list[tuple[str, str, int, int]] = []
    raw100: dict[str, list[int]] = {}
    for g in genos:
        p = wgs_dir / f"{g}_bins100k.tsv.gz"
        r_list, cur_meta = [], []
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            _ = fh.readline()
            for line in fh:
                bid, ch, s0, e0, rds = line.rstrip("\n").split("\t")
                cur_meta.append((bid, ch, int(s0), int(e0)))
                r_list.append(int(rds))
        if not bins100_meta:
            bins100_meta = cur_meta
        raw100[g] = r_list

    dip_mask100 = {
        g: [dip500_lookup[g].get((ch, s0 // 500_000), True) for _, ch, s0, _ in bins100_meta]
        for g in genos
    }
    rel_cn100, _ = normalize_2pass_diploid(genos, bins100_meta, raw100, dip_mask_override=dip_mask100, ref_genos=genos_2n)

    # 2. Write 500-kb & 100-kb N-masked dosage + allele matrices atomically
    def write_gz_matrix(out_p: Path, header: str, rows_iter) -> None:
        tmp = out_p.with_suffix(".gz.tmp")
        with gzip.open(tmp, "wt", encoding="utf-8", newline="\n") as fh:
            fh.write(header + "\n")
            for ln in rows_iter:
                fh.write(ln + "\n")
        os.replace(tmp, out_p)

    write_gz_matrix(
        out_dir / "poplar100_nmask_wgs_bin500kb_relcn.tsv.gz",
        "bin_id\tchrom\tstart0\tend0\t" + "\t".join(genos),
        (f"{bid}\t{ch}\t{s0}\t{e0}\t" + "\t".join(f"{rel_cn500[g][i]:.4f}" for g in genos)
         for i, (bid, ch, s0, e0) in enumerate(bins500_meta)),
    )
    write_gz_matrix(
        out_dir / "poplar100_nmask_wgs_bin500kb_alleles.tsv.gz",
        "bin_id\tchrom\tstart0\tend0\t" + "\t".join(genos),
        (f"{bid}\t{ch}\t{s0}\t{e0}\t" + "\t".join(f"{d500[g][i]},{n500[g][i]}" for g in genos)
         for i, (bid, ch, s0, e0) in enumerate(bins500_meta)),
    )
    write_gz_matrix(
        out_dir / "poplar100_nmask_wgs_bin100kb_relcn.tsv.gz",
        "bin_id\tchrom\tstart0\tend0\t" + "\t".join(genos),
        (f"{bid}\t{ch}\t{s0}\t{e0}\t" + "\t".join(f"{rel_cn100[g][i]:.4f}" for g in genos)
         for i, (bid, ch, s0, e0) in enumerate(bins100_meta)),
    )

    # 3. Aggregate per-gene N-masked WGS read counts
    wgs_gids: list[str] = []
    wgs_gmat: dict[str, list[int]] = {}
    for g in genos:
        ids, cnts = [], []
        with gzip.open(wgs_dir / f"{g}_genes.tsv.gz", "rt", encoding="utf-8") as fh:
            _ = fh.readline()
            for line in fh:
                gid, c = line.rstrip("\n").split("\t")
                ids.append(gid)
                cnts.append(int(c))
        if not wgs_gids:
            wgs_gids = ids
        wgs_gmat[g] = cnts
    write_gz_matrix(
        out_dir / "poplar100_nmask_wgs_gene_counts.tsv.gz",
        "gene_id\t" + "\t".join(genos),
        (gid + "\t" + "\t".join(str(wgs_gmat[g][i]) for g in genos) for i, gid in enumerate(wgs_gids)),
    )

    # 4. De novo CNV calls on N-masked WGS
    nmask_calls: list[dict] = []
    for g in genos:
        nmask_calls.extend(call_segments_for_geno(g, bins500_meta, rel_cn500[g], d500[g], n500[g]))
    cnv_cols = [
        "genotype", "chrom", "start0", "end0", "size_mb", "n_bins_500k", "call_type",
        "median_rel_cn", "wgs_delt_reads", "wgs_nig_reads", "wgs_f_nig", "wgs_r_dna", "parental_origin",
    ]
    cnv_tmp = out_dir / "poplar100_nmask_cnv_calls.tsv.tmp"
    with cnv_tmp.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(cnv_cols) + "\n")
        for rec in nmask_calls:
            fh.write("\t".join(str(rec[c]) for c in cnv_cols) + "\n")
    os.replace(cnv_tmp, out_dir / "poplar100_nmask_cnv_calls.tsv")

    # 5. Exact 1-to-1 N-masked WGS core DNA audit of ALL CODE5 CNV calls
    c5_cnv_path = args.code5_run_root / "aggregated" / "poplar100_cnv_calls.tsv"
    c5_calls = load_tsv(c5_cnv_path) if c5_cnv_path.exists() else []
    geno_set = set(genos)

    bins500_by_chr: dict[str, list[tuple[int, int, int]]] = defaultdict(list)
    for i, (_, ch, s0, e0) in enumerate(bins500_meta):
        bins500_by_chr[ch].append((s0, e0, i))
    bins100_by_chr: dict[str, list[tuple[int, int, int]]] = defaultdict(list)
    for i, (_, ch, s0, e0) in enumerate(bins100_meta):
        bins100_by_chr[ch].append((s0, e0, i))

    audit_rows: list[dict] = []
    pat_del_core_cns, pat_del_core_fnigs = [], []
    pat_ins_core_cns, pat_ins_core_fnigs = [], []
    pat_del_2n_cns, pat_ins_2n_cns = [], []

    for rec in c5_calls:
        g = rec["genotype"]
        if g not in geno_set:
            continue
        ch = rec["chrom"]
        s0 = int(rec["start0"])
        e0 = int(rec["end0"])
        core_s0 = s0 + 500_000
        core_e0 = e0 - 500_000
        has_core = core_e0 > core_s0

        full500 = [i for bs, be, i in bins500_by_chr[ch] if bs >= s0 and be <= e0]
        core500 = [i for bs, be, i in bins500_by_chr[ch] if bs >= core_s0 and be <= core_e0] if has_core else full500
        full100 = [i for bs, be, i in bins100_by_chr[ch] if bs >= s0 and be <= e0]
        core100 = [i for bs, be, i in bins100_by_chr[ch] if bs >= core_s0 and be <= core_e0] if has_core else full100

        f_cn500 = median_safe([rel_cn500[g][i] for i in full500 if rel_cn500[g][i] >= 0])
        c_cn100 = median_safe([rel_cn100[g][i] for i in core100 if rel_cn100[g][i] >= 0])
        f_cn100 = median_safe([rel_cn100[g][i] for i in full100 if rel_cn100[g][i] >= 0])

        fd = sum(d500[g][i] for i in full500)
        fn = sum(n500[g][i] for i in full500)
        cd = sum(d500[g][i] for i in core500)
        cn = sum(n500[g][i] for i in core500)

        f_fnig = fn / (fd + fn) if (fd + fn) > 0 else None
        c_fnig = cn / (cd + cn) if (cd + cn) > 0 else None
        c_rdna = cn / cd if cd > 0 else None

        if rec["parental_origin"] == "paternal_nigra_del" and c_cn100 is not None:
            pat_del_core_cns.append(c_cn100)
            if ploidy_by_geno[g] == "2n":
                pat_del_2n_cns.append(c_cn100)
            if c_fnig is not None and (cd + cn) >= 20:
                pat_del_core_fnigs.append(c_fnig)
        elif rec["parental_origin"] == "paternal_nigra_ins" and c_cn100 is not None:
            pat_ins_core_cns.append(c_cn100)
            if ploidy_by_geno[g] == "2n":
                pat_ins_2n_cns.append(c_cn100)
            if c_fnig is not None and (cd + cn) >= 20:
                pat_ins_core_fnigs.append(c_fnig)

        audit_rows.append({
            "genotype": g,
            "tree_wgs_ploidy": ploidy_by_geno[g],
            "chrom": ch,
            "start0": s0,
            "end0": e0,
            "size_mb": rec["size_mb"],
            "code5_call_type": rec["call_type"],
            "code5_parental_origin": rec["parental_origin"],
            "code5_med_relcn": rec["median_rel_cn"],
            "code5_wgs_fnig": rec["wgs_f_nig"],
            "nmask_full_relcn_500k": round(f_cn500, 4) if f_cn500 is not None else "NA",
            "nmask_full_relcn_100k": round(f_cn100, 4) if f_cn100 is not None else "NA",
            "nmask_core_relcn_100k": round(c_cn100, 4) if c_cn100 is not None else "NA",
            "n_core_bins_100k": len(core100),
            "used_500kb_trim": int(has_core),
            "nmask_full_delt": fd,
            "nmask_full_nig": fn,
            "nmask_full_fnig": round(f_fnig, 4) if f_fnig is not None else "NA",
            "nmask_core_delt": cd,
            "nmask_core_nig": cn,
            "nmask_core_fnig": round(c_fnig, 4) if c_fnig is not None else "NA",
            "nmask_core_r_dna": round(c_rdna, 4) if c_rdna is not None else "NA",
        })

    audit_cols = [
        "genotype", "tree_wgs_ploidy", "chrom", "start0", "end0", "size_mb", "code5_call_type",
        "code5_parental_origin", "code5_med_relcn", "code5_wgs_fnig", "nmask_full_relcn_500k",
        "nmask_full_relcn_100k", "nmask_core_relcn_100k", "n_core_bins_100k", "used_500kb_trim",
        "nmask_full_delt", "nmask_full_nig", "nmask_full_fnig", "nmask_core_delt", "nmask_core_nig",
        "nmask_core_fnig", "nmask_core_r_dna",
    ]
    aud_tmp = out_dir / "poplar100_code5_events_nmask_wgs_audit.tsv.tmp"
    with aud_tmp.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(audit_cols) + "\n")
        for r in audit_rows:
            fh.write("\t".join(str(r[c]) for c in audit_cols) + "\n")
    os.replace(aud_tmp, out_dir / "poplar100_code5_events_nmask_wgs_audit.tsv")

    # 6. Strictly 2n diploid genome-wide N-masked WGS allele-balance & ref-bias QC
    #    Report both bin-level median (robust to collapsed repeat spikes like Chr13:15.5Mb) and pooled sum.
    ref_2n = genos_2n if genos_2n else genos
    dip_d_tot = dip_n_tot = 0
    bin_dip_fnigs: list[float] = []
    for i in range(len(bins500_meta)):
        bd = bn = 0
        for g in ref_2n:
            if dip_mask500[g][i]:
                bd += d500[g][i]
                bn += n500[g][i]
        dip_d_tot += bd
        dip_n_tot += bn
        if bd + bn >= 20:
            bin_dip_fnigs.append(bn / (bd + bn))
    dip_fnig_pooled = dip_n_tot / (dip_d_tot + dip_n_tot) if (dip_d_tot + dip_n_tot) > 0 else None
    dip_fnig_bin_med = median_safe(bin_dip_fnigs)

    # Pool per-tree ref-bias QC & mapping stats (restrict ref-bias tallies to 2n trees!)
    rb_d_rD = rb_n_rD = rb_d_rN = rb_n_rN = 0
    mat_rb_tot = [0, 0, 0, 0]
    pat_rb_tot = [0, 0, 0, 0]
    mapped_reads_list = []
    align_pcts = []
    mat_cov_list = []
    pat_cov_list = []
    for g in genos:
        q = wgs_qcs[g]
        mapped_reads_list.append(int(q["total_mapped_q30_reads_chr1_19"]))
        align_pcts.append(float(q["hisat2_overall_align_pct"]))
        mat_cov_list.append(int(q["mat_tc_covered_sites"]))
        pat_cov_list.append(int(q["pat_tc_covered_sites"]))
        if g in ref_2n:
            c = q["diag_refbias_counts"]
            rb_d_rD += c[0]
            rb_n_rD += c[1]
            rb_d_rN += c[2]
            rb_n_rN += c[3]
            for k in range(4):
                mat_rb_tot[k] += q["mat_tc_refbias_counts"][k]
                pat_rb_tot[k] += q["pat_tc_refbias_counts"][k]

    f_d_rD = rb_d_rD / (rb_d_rD + rb_n_rD) if (rb_d_rD + rb_n_rD) > 0 else None
    f_d_rN = rb_d_rN / (rb_d_rN + rb_n_rN) if (rb_d_rN + rb_n_rN) > 0 else None
    delta_rb = (f_d_rD - f_d_rN) if (f_d_rD is not None and f_d_rN is not None) else None

    def tc_rb_delta(arr: list[int]) -> float | None:
        if (arr[0] + arr[1]) == 0 or (arr[2] + arr[3]) == 0:
            return None
        return round((arr[0] / (arr[0] + arr[1])) - (arr[2] / (arr[2] + arr[3])), 5)

    mat_tc_rb = tc_rb_delta(mat_rb_tot)
    pat_tc_rb = tc_rb_delta(pat_rb_tot)
    n_pat_del = sum(1 for c in nmask_calls if c["parental_origin"] == "paternal_nigra_del")
    n_pat_ins = sum(1 for c in nmask_calls if c["parental_origin"] == "paternal_nigra_ins")

    # Strict QC gate on 2n diploid bin-median f_nig & within-species testcross N-mask ref-bias
    dip_bias_ok = (dip_fnig_bin_med is not None and 0.45 <= dip_fnig_bin_med <= 0.55)
    rb_ok = (mat_tc_rb is not None and abs(mat_tc_rb) <= 0.03 and pat_tc_rb is not None and abs(pat_tc_rb) <= 0.03)
    cnv_ok = True if args.mode == "smoke" else (n_pat_del >= 40 and n_pat_ins >= 25)
    summary_pass = dip_bias_ok and rb_ok and cnv_ok

    summary = {
        "mode": args.mode,
        "n_genotypes": len(genos),
        "wgs_ploidy_counts": dict(ploidy_counts),
        "median_hisat2_align_pct": round(median_safe(align_pcts), 2) if align_pcts else None,
        "median_q30_chr1_19_reads": int(median_safe(mapped_reads_list)) if mapped_reads_list else None,
        "min_q30_chr1_19_reads": min(mapped_reads_list) if mapped_reads_list else None,
        "median_mat_tc_covered_sites": int(median_safe(mat_cov_list)) if mat_cov_list else None,
        "median_pat_tc_covered_sites": int(median_safe(pat_cov_list)) if pat_cov_list else None,
        "diploid_nmask_wgs_delt_reads": dip_d_tot,
        "diploid_nmask_wgs_nig_reads": dip_n_tot,
        "diploid_nmask_wgs_f_nig": round(dip_fnig_bin_med, 5) if dip_fnig_bin_med is not None else None,
        "diploid_nmask_wgs_f_nig_pooled": round(dip_fnig_pooled, 5) if dip_fnig_pooled is not None else None,
        "nmask_wgs_refbias_qc": {
            "f_delt_when_ref_is_delt": round(f_d_rD, 5) if f_d_rD is not None else None,
            "f_delt_when_ref_is_nig": round(f_d_rN, 5) if f_d_rN is not None else None,
            "delta_refD_minus_refN_interspecific_pooled": round(delta_rb, 5) if delta_rb is not None else None,
            "mat_tc_delta_refU_minus_refS": mat_tc_rb,
            "pat_tc_delta_refU_minus_refS": pat_tc_rb,
        },
        "nmask_denovo_cnv_calls": {
            "total": len(nmask_calls),
            "paternal_nigra_del": n_pat_del,
            "paternal_nigra_ins": n_pat_ins,
        },
        "code5_events_nmask_core_audit": {
            "n_events_audited": len(audit_rows),
            "pat_del_median_core_relcn_100k_all": round(median_safe(pat_del_core_cns), 4) if pat_del_core_cns else None,
            "pat_del_median_core_relcn_100k_2n_only": round(median_safe(pat_del_2n_cns), 4) if pat_del_2n_cns else None,
            "pat_del_median_core_fnig": round(median_safe(pat_del_core_fnigs), 4) if pat_del_core_fnigs else None,
            "pat_ins_median_core_relcn_100k_all": round(median_safe(pat_ins_core_cns), 4) if pat_ins_core_cns else None,
            "pat_ins_median_core_relcn_100k_2n_only": round(median_safe(pat_ins_2n_cns), 4) if pat_ins_2n_cns else None,
            "pat_ins_median_core_fnig": round(median_safe(pat_ins_core_fnigs), 4) if pat_ins_core_fnigs else None,
        },
        "pass": summary_pass,
    }
    stmp = out_dir / "poplar_code6_wgs_audit_qc.json.tmp"
    stmp.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    os.replace(stmp, out_dir / "poplar_code6_wgs_audit_qc.json")
    print("CODE6_WGS_AUDIT_QC:", json.dumps(summary, indent=2))
    if not summary_pass:
        sys.exit("ERROR: CODE6 N-masked WGS aggregation & bias audit failed QC!")


if __name__ == "__main__":
    main()
