"""Aggregate all 100 F1 Populus WGS & 300 F1 RNA-seq runs into compact review-ZIP tables:
1) Normalized 500-kb & 100-kb WGS relative dosage matrices + WGS parental allele fractions
2) Automated high-confidence CN=1 deletion & CN=3 insertion segment calls
3) Per-gene WGS depth matrix (100 genotypes)
4) Per-gene RNA expression matrix (300 libraries) & per-gene N-masked ASE matrix (300 libraries)
5) Empirical maternity assignment (SO598SL vs SO546SL) & N-mask ref-bias QC
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import statistics
import sys
from collections import defaultdict
from pathlib import Path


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
    for ch in [str(c) for c in range(1, 20)]:
        idxs = by_chr.get(ch, [])
        # Classify each bin with simple 3-bin median smoothing to avoid single-bin mappability blips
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
                cns = [rel_cn[i] for i in seg_idxs]
                td = sum(d_reads[i] for i in seg_idxs)
                tn = sum(n_reads[i] for i in seg_idxs)
                fnig = tn / (td + tn) if (td + tn) > 0 else None
                # Confirm parental origin via WGS diagnostic SNPs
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
                    "median_rel_cn": round(statistics.median(cns), 4),
                    "wgs_delt_reads": td,
                    "wgs_nig_reads": tn,
                    "wgs_f_nig": round(fnig, 4) if fnig is not None else "NA",
                    "parental_origin": origin,
                })
            k = k2
    return calls


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-root", type=Path, required=True)
    ap.add_argument("--code-dir", type=Path, required=True)
    ap.add_argument("--mode", choices=["smoke", "full"], default="full")
    args = ap.parse_args()

    out_dir = args.run_root / "aggregated"
    out_dir.mkdir(parents=True, exist_ok=True)

    wgs_meta = load_tsv(args.code_dir / "meta" / "f1_wgs100.tsv")
    rna_meta = load_tsv(args.code_dir / "meta" / "f1_rna300.tsv")
    if args.mode == "smoke":
        wgs_meta = wgs_meta[:2]
        smoke_genos = {r["genotype"] for r in wgs_meta}
        rna_meta = [r for r in rna_meta if r["genotype"] in smoke_genos][:2]

    genos = [r["genotype"] for r in wgs_meta]
    rna_runs = [r["run_accession"] for r in rna_meta]

    # 1. Aggregate 500-kb & 100-kb WGS bins and compute normalized relative CN
    bins500_meta: list[tuple[str, str, int, int]] = []
    raw500: dict[str, list[int]] = {}
    d500: dict[str, list[int]] = {}
    n500: dict[str, list[int]] = {}
    for g in genos:
        p = args.run_root / "wgs_f1" / f"{g}_bins500k.tsv.gz"
        r_list, d_list, n_list = [], [], []
        cur_meta = []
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

    # Normalize each sample by its genome-wide median 500-kb bin count, then normalize each bin by across-line median
    n_bins500 = len(bins500_meta)
    samp_norm500: dict[str, list[float]] = {}
    for g in genos:
        nz = [v for v in raw500[g] if v > 0]
        med = statistics.median(nz) if nz else 1.0
        samp_norm500[g] = [v / med for v in raw500[g]]

    bin_med500 = []
    for i in range(n_bins500):
        vals = [samp_norm500[g][i] for g in genos]
        bm = statistics.median(vals)
        bin_med500.append(bm if bm > 0.1 else -1.0)

    rel_cn500: dict[str, list[float]] = {}
    for g in genos:
        rel_cn500[g] = [
            round(samp_norm500[g][i] / bin_med500[i], 4) if bin_med500[i] > 0 else -1.0
            for i in range(n_bins500)
        ]

    # Write compact 500-kb dosage + f_nig table (long format or wide: wide is super compact)
    with gzip.open(out_dir / "poplar100_wgs_bin500kb_relcn.tsv.gz", "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("bin_id\tchrom\tstart0\tend0\t" + "\t".join(genos) + "\n")
        for i, (bid, ch, s0, e0) in enumerate(bins500_meta):
            fh.write(f"{bid}\t{ch}\t{s0}\t{e0}\t" + "\t".join(f"{rel_cn500[g][i]:.4f}" for g in genos) + "\n")

    with gzip.open(out_dir / "poplar100_wgs_bin500kb_alleles.tsv.gz", "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("bin_id\tchrom\tstart0\tend0\t" + "\t".join(genos) + "\n")
        for i, (bid, ch, s0, e0) in enumerate(bins500_meta):
            cells = [f"{d500[g][i]},{n500[g][i]}" for g in genos]
            fh.write(f"{bid}\t{ch}\t{s0}\t{e0}\t" + "\t".join(cells) + "\n")

    # Call CN=1 deletions & CN=3 insertions
    all_calls: list[dict] = []
    for g in genos:
        all_calls.extend(call_segments_for_geno(g, bins500_meta, rel_cn500[g], d500[g], n500[g]))
    with (out_dir / "poplar100_cnv_calls.tsv").open("w", encoding="utf-8", newline="\n") as fh:
        cols = ["genotype", "chrom", "start0", "end0", "size_mb", "n_bins_500k", "call_type",
                "median_rel_cn", "wgs_delt_reads", "wgs_nig_reads", "wgs_f_nig", "parental_origin"]
        fh.write("\t".join(cols) + "\n")
        for rec in all_calls:
            fh.write("\t".join(str(rec[c]) for c in cols) + "\n")

    # Also aggregate 100-kb WGS bin relCN (for fine breakpoint resolution)
    bins100_meta: list[tuple[str, str, int, int]] = []
    raw100: dict[str, list[int]] = {}
    for g in genos:
        p = args.run_root / "wgs_f1" / f"{g}_bins100k.tsv.gz"
        r_list = []
        cur_meta = []
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            _ = fh.readline()
            for line in fh:
                bid, ch, s0, e0, rds = line.rstrip("\n").split("\t")
                cur_meta.append((bid, ch, int(s0), int(e0)))
                r_list.append(int(rds))
        if not bins100_meta:
            bins100_meta = cur_meta
        raw100[g] = r_list
    samp_norm100 = {g: [v / (statistics.median([x for x in raw100[g] if x > 0]) or 1.0) for v in raw100[g]] for g in genos}
    with gzip.open(out_dir / "poplar100_wgs_bin100kb_relcn.tsv.gz", "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("bin_id\tchrom\tstart0\tend0\t" + "\t".join(genos) + "\n")
        for i, (bid, ch, s0, e0) in enumerate(bins100_meta):
            bm = statistics.median([samp_norm100[g][i] for g in genos])
            vals = [f"{samp_norm100[g][i] / bm:.4f}" if bm > 0.1 else "-1.0000" for g in genos]
            fh.write(f"{bid}\t{ch}\t{s0}\t{e0}\t" + "\t".join(vals) + "\n")

    # 2. Aggregate per-gene WGS read counts (100 genotypes)
    wgs_gids: list[str] = []
    wgs_gmat: dict[str, list[int]] = {}
    for g in genos:
        p = args.run_root / "wgs_f1" / f"{g}_genes.tsv.gz"
        ids, cnts = [], []
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            _ = fh.readline()
            for line in fh:
                gid, c = line.rstrip("\n").split("\t")
                ids.append(gid)
                cnts.append(int(c))
        if not wgs_gids:
            wgs_gids = ids
        wgs_gmat[g] = cnts
    with gzip.open(out_dir / "poplar100_wgs_gene_counts.tsv.gz", "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("gene_id\t" + "\t".join(genos) + "\n")
        for i, gid in enumerate(wgs_gids):
            fh.write(gid + "\t" + "\t".join(str(wgs_gmat[g][i]) for g in genos) + "\n")

    # 3. Aggregate 300 RNA-seq featureCounts into single compact gene count matrix
    rna_gids: list[str] = []
    rna_gmat: dict[str, list[str]] = {}
    for acc in rna_runs:
        p = args.run_root / "counts" / f"{acc}_counts.txt"
        ids, cnts = [], []
        with p.open("r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("#") or line.startswith("Geneid\t"):
                    continue
                c = line.rstrip("\n").split("\t")
                ids.append(c[0])
                cnts.append(c[6])
        if not rna_gids:
            rna_gids = ids
        rna_gmat[acc] = cnts
    with gzip.open(out_dir / "poplar300_gene_counts.tsv.gz", "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("gene_id\t" + "\t".join(rna_runs) + "\n")
        for i, gid in enumerate(rna_gids):
            fh.write(gid + "\t" + "\t".join(rna_gmat[acc][i] for acc in rna_runs) + "\n")

    # 4. Aggregate 300 RNA-seq per-gene N-masked ASE counts + maternity QC + ref-bias QC
    #    Store compactly as two matrices:
    #      poplar300_gene_ase_all.tsv.gz    (cell = "delt,nig" for all exonic diag SNPs)
    #      poplar300_gene_ase_ifree50.tsv.gz (cell = "delt,nig" for INDEL-free >=50bp SNPs)
    #      poplar300_gene_ase_maxsnp.tsv.gz  (cell = "delt,nig" for single highest-depth SNP)
    #      poplar_gene_refbias_summary.tsv.gz (pooled across runs per gene: delt_refD, nig_refD, delt_refN, nig_refN)
    all_ase_genes: set[str] = set()
    per_run_all: dict[str, dict[str, str]] = {}
    per_run_if50: dict[str, dict[str, str]] = {}
    per_run_max: dict[str, dict[str, str]] = {}
    refbias_gene = defaultdict(lambda: [0, 0, 0, 0])  # d_rD, n_rD, d_rN, n_rN
    mother_by_geno = defaultdict(lambda: [0, 0, 0])   # so598, so546, n_runs
    run_f_rD, run_f_rN, run_f_all = [], [], []

    for r in rna_meta:
        acc = r["run_accession"]
        g = r["genotype"]
        p = args.run_root / "rna_ase" / f"{acc}_gene_ase.tsv.gz"
        d_all, d_if50, d_max = {}, {}, {}
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            _ = fh.readline()
            for line in fh:
                c = line.rstrip("\n").split("\t")
                gid = c[0]
                all_ase_genes.add(gid)
                d_all[gid] = f"{c[2]},{c[3]}"
                if c[9] != "0" or c[10] != "0":
                    d_if50[gid] = f"{c[9]},{c[10]}"
                if c[13] != "0" or c[14] != "0":
                    d_max[gid] = f"{c[13]},{c[14]}"
                rb = refbias_gene[gid]
                rb[0] += int(c[5])
                rb[1] += int(c[6])
                rb[2] += int(c[7])
                rb[3] += int(c[8])
        per_run_all[acc] = d_all
        per_run_if50[acc] = d_if50
        per_run_max[acc] = d_max

        qcp = args.run_root / "rna_ase" / f"{acc}_rna_ase_qc.json"
        if qcp.exists():
            q = json.loads(qcp.read_text(encoding="utf-8"))
            mother_by_geno[g][0] += int(q.get("so598_unique_reads", 0))
            mother_by_geno[g][1] += int(q.get("so546_unique_reads", 0))
            mother_by_geno[g][2] += 1
            if q.get("f_delt_when_ref_is_delt") is not None:
                run_f_rD.append(float(q["f_delt_when_ref_is_delt"]))
            if q.get("f_delt_when_ref_is_nig") is not None:
                run_f_rN.append(float(q["f_delt_when_ref_is_nig"]))
            if q.get("f_delt_overall") is not None:
                run_f_all.append(float(q["f_delt_overall"]))

    sorted_ase_genes = sorted(all_ase_genes)
    for fname, store in [
        ("poplar300_gene_ase_all.tsv.gz", per_run_all),
        ("poplar300_gene_ase_ifree50.tsv.gz", per_run_if50),
        ("poplar300_gene_ase_maxsnp.tsv.gz", per_run_max),
    ]:
        with gzip.open(out_dir / fname, "wt", encoding="utf-8", newline="\n") as fh:
            fh.write("gene_id\t" + "\t".join(rna_runs) + "\n")
            for gid in sorted_ase_genes:
                fh.write(gid + "\t" + "\t".join(store[acc].get(gid, "0,0") for acc in rna_runs) + "\n")

    with gzip.open(out_dir / "poplar_gene_refbias_summary.tsv.gz", "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("gene_id\tdelt_refD\tnig_refD\tdelt_refN\tnig_refN\n")
        for gid in sorted_ase_genes:
            rb = refbias_gene[gid]
            fh.write(f"{gid}\t{rb[0]}\t{rb[1]}\t{rb[2]}\t{rb[3]}\n")

    # 5. Maternity QC table
    m_counts = defaultdict(int)
    with (out_dir / "poplar100_maternity_qc.tsv").open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("genotype\tn_rna_runs\tso598_unique_reads\tso546_unique_reads\tso598_frac\tinferred_mother\n")
        for g in genos:
            r598, r546, nr = mother_by_geno[g]
            tot = r598 + r546
            frac = r598 / tot if tot > 0 else 0.5
            inf = "SO598SL" if (tot >= 50 and frac >= 0.80) else ("SO546SL" if (tot >= 50 and frac <= 0.20) else "AMBIGUOUS")
            m_counts[inf] += 1
            fh.write(f"{g}\t{nr}\t{r598}\t{r546}\t{frac:.4f}\t{inf}\n")

    # 6. Summary & N-mask reference-bias QC JSON
    n_del = sum(1 for c in all_calls if c["call_type"] == "DEL")
    n_ins = sum(1 for c in all_calls if c["call_type"] == "INS")
    n_pat_del = sum(1 for c in all_calls if c["parental_origin"] == "paternal_nigra_del")
    n_pat_ins = sum(1 for c in all_calls if c["parental_origin"] == "paternal_nigra_ins")
    del_chrs = sorted({c["chrom"] for c in all_calls if c["call_type"] == "DEL"}, key=int)
    ins_chrs = sorted({c["chrom"] for c in all_calls if c["call_type"] == "INS"}, key=int)

    summary = {
        "mode": args.mode,
        "n_genotypes_wgs": len(genos),
        "n_rna_libraries": len(rna_runs),
        "n_genes_counts": len(rna_gids),
        "n_genes_ase": len(sorted_ase_genes),
        "maternity_assignment": dict(m_counts),
        "n_cnv_calls_total": len(all_calls),
        "n_deletions": n_del,
        "n_paternal_nigra_deletions": n_pat_del,
        "n_insertions": n_ins,
        "n_paternal_nigra_insertions": n_pat_ins,
        "deletion_chromosomes": del_chrs,
        "insertion_chromosomes": ins_chrs,
        "nmask_ref_bias_qc": {
            "median_f_delt_overall": round(median_safe(run_f_all), 5) if run_f_all else None,
            "median_f_delt_when_ref_is_delt": round(median_safe(run_f_rD), 5) if run_f_rD else None,
            "median_f_delt_when_ref_is_nig": round(median_safe(run_f_rN), 5) if run_f_rN else None,
            "delta_refD_minus_refN": round(median_safe(run_f_rD) - median_safe(run_f_rN), 5) if (run_f_rD and run_f_rN) else None,
        },
        "pass": len(rna_gids) == 34699 and len(sorted_ase_genes) > 5000 and (args.mode == "smoke" or (n_pat_del >= 10 and n_pat_ins >= 5)),
    }
    (out_dir / "poplar_code5_summary_qc.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print("CODE5_SUMMARY_QC:", json.dumps(summary, indent=2))
    if not summary["pass"]:
        sys.exit("ERROR: CODE5 aggregated summary failed QC!")


if __name__ == "__main__":
    main()
