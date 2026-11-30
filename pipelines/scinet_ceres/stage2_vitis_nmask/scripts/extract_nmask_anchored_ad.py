"""Extract exact (REF, WGS_ALT, OTHER) AD triplets for 2 WGS + 36 N-masked RNA BAMs at exact CODE3 201,282 sites."""
from __future__ import annotations

import gzip
import sys
from pathlib import Path


def main() -> None:
    code3_sites_tsv = Path(sys.argv[1])  # chrom pos ref alt qual tt_gt tb_gt (exact order from CODE3 for this region)
    mpileup_tsv = Path(sys.argv[2])      # chrom pos ref alt_list ad_1 ... ad_N (from unmasked REF + N-masked BAMs!)
    out_tsv = Path(sys.argv[3])
    n_samples = int(sys.argv[4])

    sites = {}
    order = []
    with code3_sites_tsv.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            key = (c[0], c[1])
            sites[key] = (c[2].upper(), c[3].upper(), c[4], c[5], c[6])
            order.append(key)

    mp_ads = {}
    with mpileup_tsv.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            key = (c[0], c[1])
            if key not in sites:
                continue
            wgs_ref, wgs_alt = sites[key][0], sites[key][1]
            # Verify mpileup REF matches CODE3 unmasked REF (guards against accidental N-masked FASTA in mpileup)
            mp_ref = c[2].upper()
            if mp_ref != wgs_ref:
                raise ValueError(f"REF mismatch at {key}: mpileup REF={mp_ref} vs CODE3 REF={wgs_ref} (must use unmasked FASTA for mpileup!)")
            mp_alts = [a.upper() for a in c[3].split(",")]
            alt_idx = (1 + mp_alts.index(wgs_alt)) if wgs_alt in mp_alts else -1
            row_ads = []
            for raw_ad in c[4:4 + n_samples]:
                if not raw_ad or raw_ad == ".":
                    row_ads.append("0,0,0")
                    continue
                vals = [int(v) if v.isdigit() else 0 for v in raw_ad.split(",")]
                r_cnt = vals[0] if len(vals) > 0 else 0
                a_cnt = vals[alt_idx] if (alt_idx > 0 and alt_idx < len(vals)) else 0
                o_cnt = sum(vals) - r_cnt - a_cnt
                row_ads.append(f"{r_cnt},{a_cnt},{max(0, o_cnt)}")
            while len(row_ads) < n_samples:
                row_ads.append("0,0,0")
            mp_ads[key] = row_ads

    zero_row = ["0,0,0"] * n_samples
    with out_tsv.open("w", encoding="utf-8") as fout:
        for key in order:
            ch, pos = key
            ref, alt, qual, tt_gt, tb_gt = sites[key]
            ads = mp_ads.get(key, zero_row)
            fout.write("\t".join([ch, pos, ref, alt, qual, tt_gt, tb_gt] + ads) + "\n")


if __name__ == "__main__":
    main()
