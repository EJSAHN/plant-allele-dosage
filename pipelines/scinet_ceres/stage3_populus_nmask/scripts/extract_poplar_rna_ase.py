"""Extract per-gene N-masked allelic counts (P. deltoides maternal vs P. nigra paternal)
plus ref-match stratification, INDEL-proximity stratification, single-max-SNP counts, and
maternal-parent verification (SO598SL vs SO546SL) from a single-BAM bcftools mpileup stream.
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-accession", required=True)
    ap.add_argument("--genotype", required=True)
    ap.add_argument("--exonic-diag-snps-gz", type=Path, required=True)
    ap.add_argument("--mother-diag-snps-gz", type=Path, required=True)
    ap.add_argument("--out-gene-ase-gz", type=Path, required=True)
    ap.add_argument("--out-qc-json", type=Path, required=True)
    args = ap.parse_args()

    # Load exonic species-diagnostic SNPs
    exonic: dict[tuple[str, int], tuple[str, str, str, str, str, int]] = {}
    with gzip.open(args.exonic_diag_snps_gz, "rt", encoding="utf-8") as fh:
        _ = fh.readline()
        for line in fh:
            if not line.strip():
                continue
            ch, pos, ref, db, nb, rm, gid, idist = line.rstrip("\n").split("\t")
            exonic[(ch, int(pos))] = (ref, db, nb, rm, gid, int(idist))

    # Load mother-discriminating exonic SNPs
    mother: dict[tuple[str, int], tuple[str, str, str, str]] = {}
    with gzip.open(args.mother_diag_snps_gz, "rt", encoding="utf-8") as fh:
        _ = fh.readline()
        for line in fh:
            if not line.strip():
                continue
            ch, pos, ref, b598, b546, b361, _ = line.rstrip("\n").split("\t")
            mother[(ch, int(pos))] = (ref, b598, b546, b361)

    # Per-gene accumulators:
    # [n_snps_cov, delt, nig, other, delt_refD, nig_refD, delt_refN, nig_refN,
    #  delt_if50, nig_if50, delt_if100, nig_if100, max_dp, max_delt, max_nig]
    g_acc: dict[str, list[int]] = {}

    so598_uniq_reads = 0
    so546_uniq_reads = 0
    so598_sites_hit = 0
    so546_sites_hit = 0
    n_snps_seen = 0

    for line in sys.stdin:
        if not line.strip():
            continue
        c = line.rstrip("\n").split("\t")
        if len(c) < 5:
            continue
        key = (c[0], int(c[1]))
        mp_ref = c[2].upper()
        alleles = [mp_ref] + [a.upper() for a in c[3].split(",") if a and a != "."]
        ad_str = c[4]
        if not ad_str or ad_str == ".":
            continue
        vals = [int(v) if v.isdigit() else 0 for v in ad_str.split(",")]
        base_cnt: dict[str, int] = {}
        tot_dp = 0
        for a, v in zip(alleles, vals):
            if v > 0 and a in ("A", "C", "G", "T"):
                base_cnt[a] = base_cnt.get(a, 0) + v
                tot_dp += v
        if tot_dp == 0:
            continue

        einfo = exonic.get(key)
        if einfo is not None:
            exp_ref, db, nb, rm, gid, idist = einfo
            if mp_ref != exp_ref:
                sys.exit(f"ERROR: REF mismatch at {key}: mpileup={mp_ref} vs expected={exp_ref} (must use unmasked FASTA!)")
            dc = base_cnt.get(db, 0)
            nc = base_cnt.get(nb, 0)
            oc = tot_dp - dc - nc
            if dc + nc > 0:
                n_snps_seen += 1
                arr = g_acc.get(gid)
                if arr is None:
                    arr = [0] * 15
                    g_acc[gid] = arr
                arr[0] += 1
                arr[1] += dc
                arr[2] += nc
                arr[3] += oc
                if rm == "D":
                    arr[4] += dc
                    arr[5] += nc
                elif rm == "N":
                    arr[6] += dc
                    arr[7] += nc
                if idist >= 50:
                    arr[8] += dc
                    arr[9] += nc
                if idist >= 100:
                    arr[10] += dc
                    arr[11] += nc
                if (dc + nc) > arr[12]:
                    arr[12] = dc + nc
                    arr[13] = dc
                    arr[14] = nc

        minfo = mother.get(key)
        if minfo is not None:
            exp_ref, b598, b546, b361 = minfo
            if mp_ref != exp_ref:
                sys.exit(f"ERROR: REF mismatch at mother site {key}: {mp_ref} vs {exp_ref}")
            if b598 != b361:
                v598 = base_cnt.get(b598, 0)
                if v598 > 0:
                    so598_uniq_reads += v598
                    so598_sites_hit += 1
            if b546 != b361:
                v546 = base_cnt.get(b546, 0)
                if v546 > 0:
                    so546_uniq_reads += v546
                    so546_sites_hit += 1

    args.out_gene_ase_gz.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(args.out_gene_ase_gz, "wt", encoding="utf-8", newline="\n") as fout:
        fout.write(
            "gene_id\tn_snps_cov\tdelt_reads\tnig_reads\tother_reads\t"
            "delt_refD\tnig_refD\tdelt_refN\tnig_refN\t"
            "delt_ifree50\tnig_ifree50\tdelt_ifree100\tnig_ifree100\t"
            "max_snp_delt\tmax_snp_nig\n"
        )
        for gid in sorted(g_acc):
            a = g_acc[gid]
            fout.write(
                f"{gid}\t{a[0]}\t{a[1]}\t{a[2]}\t{a[3]}\t"
                f"{a[4]}\t{a[5]}\t{a[6]}\t{a[7]}\t"
                f"{a[8]}\t{a[9]}\t{a[10]}\t{a[11]}\t"
                f"{a[13]}\t{a[14]}\n"
            )

    tot_d = sum(a[1] for a in g_acc.values())
    tot_n = sum(a[2] for a in g_acc.values())
    tot_d_rD = sum(a[4] for a in g_acc.values())
    tot_n_rD = sum(a[5] for a in g_acc.values())
    tot_d_rN = sum(a[6] for a in g_acc.values())
    tot_n_rN = sum(a[7] for a in g_acc.values())
    m_tot = so598_uniq_reads + so546_uniq_reads

    qc = {
        "run_accession": args.run_accession,
        "genotype": args.genotype,
        "n_genes_with_ase": len(g_acc),
        "n_exonic_snps_covered": n_snps_seen,
        "total_delt_reads": tot_d,
        "total_nig_reads": tot_n,
        "f_delt_overall": round(tot_d / (tot_d + tot_n), 5) if (tot_d + tot_n) > 0 else None,
        "f_delt_when_ref_is_delt": round(tot_d_rD / (tot_d_rD + tot_n_rD), 5) if (tot_d_rD + tot_n_rD) > 0 else None,
        "f_delt_when_ref_is_nig": round(tot_d_rN / (tot_d_rN + tot_n_rN), 5) if (tot_d_rN + tot_n_rN) > 0 else None,
        "so598_unique_reads": so598_uniq_reads,
        "so546_unique_reads": so546_uniq_reads,
        "so598_sites_hit": so598_sites_hit,
        "so546_sites_hit": so546_sites_hit,
        "inferred_mother": ("SO598SL" if so598_uniq_reads > so546_uniq_reads else "SO546SL") if m_tot >= 20 else "AMBIGUOUS",
        "so598_frac": round(so598_uniq_reads / m_tot, 4) if m_tot > 0 else None,
        "pass": len(g_acc) >= 1000 and (tot_d + tot_n) >= 20_000,
    }
    args.out_qc_json.write_text(json.dumps(qc, indent=2) + "\n", encoding="utf-8")
    print("RNA_ASE_QC:", json.dumps(qc))
    if not qc["pass"]:
        sys.exit(f"ERROR: RNA ASE QC failed for {args.run_accession}")


if __name__ == "__main__":
    main()
