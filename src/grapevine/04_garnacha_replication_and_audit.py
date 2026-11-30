"""Garnacha Chromosome 2 LOH fine-mapping (250-kb bins) and diploid dosage comparator (GB vs. GT).

Distinguishes hemizygous deletion (GB/GT RNA ~ 0.50) from copy-neutral LOH (GB/GT RNA ~ 1.00)
across chr2 13.0-18.5 Mb, using chr5 (intact diploid in Garnacha, deleted only in TB!) and chr1 as
built-in negative controls, and compares verified-only (23 runs: PV+V) vs full empirically resolved (36 runs).
"""
from __future__ import annotations

import gzip
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

PROJ = Path(os.environ.get("PLANT_ALLELE_DOSAGE_DIR", str(Path(__file__).resolve().parents[2])))
DATA = PROJ / "data" / "ceres_v1.0.2"
RES = PROJ / "results"


def bootstrap_median_ci(vals: np.ndarray, n_boot: int = 2000, seed: int = 20261126) -> tuple[float, float, float]:
    vals = vals[np.isfinite(vals)]
    if len(vals) == 0:
        return np.nan, np.nan, np.nan
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(vals), size=(n_boot, len(vals)))
    meds = np.median(vals[idx], axis=1)
    return float(np.median(vals)), float(np.percentile(meds, 2.5)), float(np.percentile(meds, 97.5))


def main() -> None:
    diag = pd.read_csv(RES / "sample_qc_and_garnacha_diagnostics.csv")
    norm = pd.read_csv(RES / "counts_diploid_norm_72samples.tsv.gz", sep="\t", index_col=0)
    manifest = pd.read_csv((DATA / "pkg_ref" / "vitis_12x_dna_gene_manifest.tsv.gz" if (DATA / "pkg_ref" / "vitis_12x_dna_gene_manifest.tsv.gz").exists() else Path(__file__).resolve().parents[2] / "pipelines" / "scinet_ceres" / "stage1_vitis_standard" / "meta" / "vitis_12x_dna_gene_manifest.tsv.gz"), sep="\t")
    temp_dos = pd.read_csv(RES / "tempranillo_gene_dosage_table.csv")

    g = diag[diag["cultivar"] == "Garnacha"].copy()
    # Empirical genotype resolution rule strictly from chr2 14-15 Mb heterozygosity (independent of metadata)
    # Verified GB max = 0.093, Verified GT min = 0.202 -> midpoint 0.145 gives 100% clean separation
    g["geno_empirical_chr2"] = np.where(g["het_rate_chr2_14_15.0Mb"] < 0.145, "GB", "GT")
    # Check concordance of empirical chr2 call with library_name/fastq vs ena_sample_title
    conc_fastq = (g["geno_empirical_chr2"] == g["geno_from_fastq"]).sum()
    conc_title = (g["geno_empirical_chr2"] == g["geno_from_title"]).sum()
    print(f"=== 1. GARNACHA EMPIRICAL GENOTYPE CONCORDANCE (n=36) ===")
    print(f"  Concordance with submitted_fastq / library_name: {conc_fastq}/36")
    print(f"  Concordance with ena_sample_title:               {conc_title}/36")
    g["stage_resolved"] = g["stage_from_fastq"]  # Resolves ERR11156391 -> PV!

    # Fine 250-kb heterozygosity scan across chr2: 13.0 - 18.5 Mb (verified GB vs verified GT)
    ver_gb = g[(g["label_status"] == "VERIFIED_CONSISTENT") & (g["geno_from_title"] == "GB")]["run_accession"].tolist()
    ver_gt = g[(g["label_status"] == "VERIFIED_CONSISTENT") & (g["geno_from_title"] == "GT")]["run_accession"].tolist()

    bin_size = 250_000
    bins = list(range(13_000_000, 18_500_000, bin_size))
    gb_cov = {b: 0 for b in bins}; gb_het = {b: 0 for b in bins}
    gt_cov = {b: 0 for b in bins}; gt_het = {b: 0 for b in bins}
    snp_p = DATA / "ase_joint" / "exploratory_joint74_snps_ad.tsv.gz"
    with gzip.open(snp_p, "rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix_gb = [hdr.index(a) for a in ver_gb]
        ix_gt = [hdr.index(a) for a in ver_gt]
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[0] != "2":
                continue
            pos = int(p[1])
            if not (13_000_000 <= pos < 18_500_000) or float(p[4]) < 30.0:
                continue
            b = ((pos - 13_000_000) // bin_size) * bin_size + 13_000_000
            for idx in ix_gb:
                ad = p[idx]
                if ad == "0,0":
                    continue
                r, a = ad.split(",")
                r, a = int(r), int(a)
                if (r + a) >= 10:
                    gb_cov[b] += 1
                    if min(r, a) >= 2 and min(r, a) / (r + a) >= 0.20:
                        gb_het[b] += 1
            for idx in ix_gt:
                ad = p[idx]
                if ad == "0,0":
                    continue
                r, a = ad.split(",")
                r, a = int(r), int(a)
                if (r + a) >= 10:
                    gt_cov[b] += 1
                    if min(r, a) >= 2 and min(r, a) / (r + a) >= 0.20:
                        gt_het[b] += 1

    print("\n=== 2. GARNACHA FINE 250-kb HETEROZYGOSITY PROFILE ACROSS CHR2 13.0-18.5 Mb ===")
    bin_rows = []
    for b in bins:
        r_gb = gb_het[b] / gb_cov[b] if gb_cov[b] > 0 else np.nan
        r_gt = gt_het[b] / gt_cov[b] if gt_cov[b] > 0 else np.nan
        ratio = r_gb / r_gt if (r_gt and r_gt > 0) else np.nan
        flag = "<<< LOH" if (np.isfinite(ratio) and ratio < 0.40) else ""
        print(f"  chr2:{b/1e6:5.2f}-{(b+bin_size)/1e6:5.2f} Mb | GB_het={r_gb:.3f} (n={gb_cov[b]:4d}) | GT_het={r_gt:.3f} (n={gt_cov[b]:4d}) | GB/GT={ratio:.3f} {flag}")
        bin_rows.append({"start_mb": b / 1e6, "end_mb": (b + bin_size) / 1e6, "gb_cov": gb_cov[b], "gb_het_rate": r_gb, "gt_cov": gt_cov[b], "gt_het_rate": r_gt, "gb_to_gt_het_ratio": ratio})
    pd.DataFrame(bin_rows).to_csv(RES / "garnacha_chr2_250kb_loh.csv", index=False)

    # 3. Garnacha GB/GT RNA dosage across chr2 LOH window vs chr2 flanking vs chr5 (intact control) vs chr1 control
    # Test BOTH strictly verified PV+V (n=23, balanced by dropping unpaired or using verified PV/V) AND full resolved 36
    print("\n=== 3. GARNACHA RNA DOSAGE (GB / GT): DELETION (~0.50) vs COPY-NEUTRAL LOH (~1.00) TEST ===")
    loh_bins = [r for r in bin_rows if np.isfinite(r["gb_to_gt_het_ratio"]) and r["gb_to_gt_het_ratio"] < 0.40]
    if loh_bins:
        loh_start = int(min(r["start_mb"] for r in loh_bins) * 1e6)
        loh_end = int(max(r["end_mb"] for r in loh_bins) * 1e6)
    else:
        loh_start, loh_end = 14_000_000, 15_000_000
    print(f"  Empirically mapped Garnacha chr2 LOH span: {loh_start:,} - {loh_end:,} bp ({(loh_end-loh_start)/1e6:.2f} Mb)")

    pc = manifest[manifest["biotype"] == "protein_coding"].copy()
    pc["chr_s"] = pc["chr"].astype(str)

    def g_region(r) -> str:
        if r["chr_s"] == "2" and loh_start <= r["start"] <= loh_end:
            return "chr2_Garnacha_LOH_span"
        if r["chr_s"] == "2" and 13_000_000 <= r["start"] <= 18_500_000:
            return "chr2_TB_hemi_outside_GB_LOH"
        if r["dna_class"] == "TB_hemizygous" and r["chr_s"] == "5":
            return "chr5_TB_hemi_diploid_in_GB"
        if r["dna_class"] in ("diploid_control_chr1", "chr2_disomic", "chr5_disomic"):
            return "diploid_ctrl_chr125"
        return "other_genome"

    pc["g_region"] = pc.apply(g_region, axis=1)

    for mode_lbl, sub_g in [
        ("STRICTLY VERIFIED ONLY (n=23: PV+V)", g[g["label_status"] == "VERIFIED_CONSISTENT"]),
        ("FULL RESOLVED (n=36: fastq/chr2-LOH)", g),
    ]:
        gb_a = sub_g[sub_g["geno_empirical_chr2"] == "GB"]["run_accession"].tolist()
        gt_a = sub_g[sub_g["geno_empirical_chr2"] == "GT"]["run_accession"].tolist()
        m_gb = norm[gb_a].mean(axis=1).reindex(pc["gene_id"]).to_numpy()
        m_gt = norm[gt_a].mean(axis=1).reindex(pc["gene_id"]).to_numpy()
        pc["m_gb"] = m_gb; pc["m_gt"] = m_gt
        pc["gb_gt_ratio"] = np.where(m_gt >= 10.0, m_gb / m_gt, np.nan)
        print(f"\n  [{mode_lbl}] (GB n={len(gb_a)}, GT n={len(gt_a)}):")
        for reg in ["chr2_Garnacha_LOH_span", "chr2_TB_hemi_outside_GB_LOH", "chr5_TB_hemi_diploid_in_GB", "diploid_ctrl_chr125"]:
            sub_r = pc[(pc["g_region"] == reg) & (pc["gb_gt_ratio"].notna())]
            sub_nomyba = sub_r[sub_r["is_myba_region"] == 0]
            rm, rlo, rhi = bootstrap_median_ci(sub_r["gb_gt_ratio"].to_numpy())
            p05 = stats.wilcoxon(sub_r["gb_gt_ratio"] - 0.50).pvalue if len(sub_r) >= 6 else np.nan
            p10 = stats.wilcoxon(sub_r["gb_gt_ratio"] - 1.00).pvalue if len(sub_r) >= 6 else np.nan
            nm_med = float(sub_nomyba["gb_gt_ratio"].median()) if len(sub_nomyba) > 0 else np.nan
            print(f"    {reg:28s} | n={len(sub_r):3d} | GB/GT med={rm:.4f} [{rlo:.4f}, {rhi:.4f}] (excl MYBA={nm_med:.4f}) | P_vs_0.5={p05:.2e} | P_vs_1.0={p10:.2e}")

    # Inspect individual genes inside Garnacha chr2 LOH span alongside Tempranillo TB/TT
    gb_full = g[g["geno_empirical_chr2"] == "GB"]["run_accession"].tolist()
    gt_full = g[g["geno_empirical_chr2"] == "GT"]["run_accession"].tolist()
    pc["GB_mean_36"] = norm[gb_full].mean(axis=1).reindex(pc["gene_id"]).to_numpy()
    pc["GT_mean_36"] = norm[gt_full].mean(axis=1).reindex(pc["gene_id"]).to_numpy()
    pc["GB_GT_ratio_36"] = np.where(pc["GT_mean_36"] >= 10.0, pc["GB_mean_36"] / pc["GT_mean_36"], np.nan)
    loh_genes = pc[(pc["g_region"] == "chr2_Garnacha_LOH_span") & (pc["GT_mean_36"] >= 10.0)].merge(
        temp_dos[["gene_id", "TB_TT_wgs_norm_ratio", "pooled_ratio_TB_TT"]],
        on="gene_id",
        how="left",
    )
    print(f"\n=== 4. SHARED CHR2 LOH GENES: GARNACHA (GB/GT) vs TEMPRANILLO (TB/TT) (n={len(loh_genes)}) ===")
    print(loh_genes[["gene_id", "start", "end", "is_myba_region", "GT_mean_36", "GB_GT_ratio_36", "TB_TT_wgs_norm_ratio", "pooled_ratio_TB_TT"]].round(3).to_string(index=False))
    both_ok = loh_genes.dropna(subset=["GB_GT_ratio_36", "pooled_ratio_TB_TT"])
    both_nomyba = both_ok[both_ok["is_myba_region"] == 0]
    if len(both_nomyba) >= 5:
        rho_bg, p_bg = stats.spearmanr(both_nomyba["GB_GT_ratio_36"], both_nomyba["pooled_ratio_TB_TT"])
        print(f"  Cross-cultivar correlation on shared chr2 LOH genes (excl MYBA, n={len(both_nomyba)}): Spearman rho={rho_bg:.4f} (P={p_bg:.3e})")

    loh_genes.to_csv(RES / "garnacha_vs_tempranillo_chr2_loh_genes.csv", index=False)
    g.to_csv(RES / "garnacha_36samples_resolved_table.csv", index=False)


if __name__ == "__main__":
    main()
