"""Extract exact (REF, WGS_ALT, OTHER) allele depths across all N BAMs STRICTLY at WGS-discovered SNP sites.

Cell format per sample: `<ref_ad>,<alt_ad>,<other_ad>`
  - `0,0,0`  = genuinely 0 covering reads (unobserved in RNA)
  - `0,0,24` = 24 covering reads supporting non-REF/non-WGS_ALT bases (distinct from uncovered!)
  - `45,0,0` = observed homozygous REF (true zero ALT expression)
"""
from __future__ import annotations

import sys
from pathlib import Path


def main():
    wgs_sites_tsv = Path(sys.argv[1])      # chrom pos ref alt qual tt_gt tb_gt tt_ad tb_ad
    mpileup_query_tsv = Path(sys.argv[2])  # chrom pos ref alt_list ad_1 ... ad_N
    out_tsv = Path(sys.argv[3])
    n_samples = int(sys.argv[4])

    sites = {}
    site_order = []
    with wgs_sites_tsv.open("r", encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            ch, pos, ref, alt, qual, tt_gt, tb_gt, tt_ad, tb_ad = c[:9]
            tt_parts = [int(x) if x.isdigit() else 0 for x in tt_ad.split(",")]
            tb_parts = [int(x) if x.isdigit() else 0 for x in tb_ad.split(",")]
            tt_alt = tt_parts[1] if len(tt_parts) > 1 else 0
            tb_alt = tb_parts[1] if len(tb_parts) > 1 else 0
            if (tt_alt + tb_alt) < 1:
                continue
            key = (ch, pos)
            sites[key] = (ref.upper(), alt.upper(), qual, tt_gt, tb_gt)
            site_order.append(key)

    mp_ads = {}
    with mpileup_query_tsv.open("r", encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            key = (c[0], c[1])
            if key not in sites:
                continue
            wgs_ref, wgs_alt = sites[key][0], sites[key][1]
            mp_alts = [a.upper() for a in c[3].split(",")]
            alt_idx = (1 + mp_alts.index(wgs_alt)) if wgs_alt in mp_alts else -1
            sample_ads = []
            for raw_ad in c[4:4 + n_samples]:
                if not raw_ad or raw_ad == ".":
                    sample_ads.append("0,0,0")
                    continue
                vals = [int(v) if v.isdigit() else 0 for v in raw_ad.split(",")]
                r_cnt = vals[0] if len(vals) > 0 else 0
                a_cnt = vals[alt_idx] if (alt_idx > 0 and alt_idx < len(vals)) else 0
                other_cnt = sum(vals) - r_cnt - a_cnt
                sample_ads.append(f"{r_cnt},{a_cnt},{max(0, other_cnt)}")
            while len(sample_ads) < n_samples:
                sample_ads.append("0,0,0")
            mp_ads[key] = sample_ads

    zero_row = ["0,0,0"] * n_samples
    with out_tsv.open("w", encoding="utf-8") as fout:
        for key in site_order:
            ch, pos = key
            ref, alt, qual, tt_gt, tb_gt = sites[key]
            ads = mp_ads.get(key, zero_row)
            fout.write("\t".join([ch, pos, ref, alt, qual, tt_gt, tb_gt] + ads) + "\n")


if __name__ == "__main__":
    main()
