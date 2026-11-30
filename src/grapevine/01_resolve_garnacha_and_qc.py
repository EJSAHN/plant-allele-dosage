"""Build diploid-normalized 72-sample Vitis RNA-seq expression matrix and empirically audit Garnacha samples.

Uses three independent lines of evidence:
  A. Chr2 13.0-18.5 Mb (MYBA/deletion) vs chr5 13.4-21.95 Mb & disomic control heterozygosity
     from exploratory_joint74_snps_ad.tsv.gz
  B. Anthocyanin pathway marker expression (MYBA1, MYBA2, UFGT, GST4)
  C. Genome-wide diploid-gene PCA and within-stage/within-tissue correlation
"""
from __future__ import annotations

import gzip
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

PROJ = Path(os.environ.get("PLANT_ALLELE_DOSAGE_DIR", str(Path(__file__).resolve().parents[2])))
DATA = PROJ / "data" / "ceres_v1.0.2"
RES = PROJ / "results"
RES.mkdir(parents=True, exist_ok=True)


def load_manifest() -> pd.DataFrame:
    df = pd.read_csv((DATA / "pkg_ref" / "vitis_12x_dna_gene_manifest.tsv.gz" if (DATA / "pkg_ref" / "vitis_12x_dna_gene_manifest.tsv.gz").exists() else Path(__file__).resolve().parents[2] / "pipelines" / "scinet_ceres" / "stage1_vitis_standard" / "meta" / "vitis_12x_dna_gene_manifest.tsv.gz"), sep="\t")
    return df


def load_counts_matrix(meta: pd.DataFrame) -> pd.DataFrame:
    cols = {}
    gene_ids = None
    for acc in meta["run_accession"]:
        p = DATA / "counts" / f"{acc}_counts.txt"
        df = pd.read_csv(p, sep="\t", comment="#", usecols=[0, 6])
        df.columns = ["gene_id", acc]
        if gene_ids is None:
            gene_ids = df["gene_id"].to_numpy()
        else:
            assert np.array_equal(gene_ids, df["gene_id"].to_numpy()), f"Gene order mismatch in {acc}"
        cols[acc] = df[acc].to_numpy(dtype=np.int64)
    mat = pd.DataFrame(cols, index=pd.Index(gene_ids, name="gene_id"))
    return mat


def deseq2_size_factors(counts: pd.DataFrame, diploid_mask: np.ndarray) -> pd.Series:
    """Median-of-ratios size factors computed STRICTLY on diploid background genes (no hemizygous bias)."""
    sub = counts.iloc[diploid_mask].to_numpy(dtype=np.float64)
    # Require positive counts across all 72 samples for geometric mean reference
    pos_mask = np.all(sub > 0, axis=1)
    sub_pos = sub[pos_mask]
    log_geo = np.mean(np.log(sub_pos), axis=1, keepdims=True)
    log_ratios = np.log(sub_pos) - log_geo
    sf = np.exp(np.median(log_ratios, axis=0))
    sf = sf / np.exp(np.mean(np.log(sf)))
    return pd.Series(sf, index=counts.columns, name="size_factor")


def compute_sample_heterozygosity(meta: pd.DataFrame) -> pd.DataFrame:
    """Compute per-sample heterozygosity across chr2 deletion, chr5 deletion, and disomic control windows."""
    accs = list(meta["run_accession"])
    n = len(accs)
    # Windows: chr2_myba (14.0-14.6 Mb), chr2_hemi (13.0-18.5 Mb), chr5_hemi (13.38-21.95 Mb), disomic_ctrl (1.0-3.5 Mb on chr1/2/5)
    # Also fine 1-Mb bins across chr2 13-18.5 Mb to map Garnacha LOH span
    win_names = ["chr2_myba_14.0_14.6", "chr2_hemi_13_18.5", "chr5_hemi_13.4_22", "disomic_ctrl_1_3.5"]
    bin_edges = [(13_000_000, 14_000_000), (14_000_000, 15_000_000), (15_000_000, 16_000_000),
                 (16_000_000, 17_000_000), (17_000_000, 18_500_000)]
    bin_names = [f"chr2_{a//1000000}_{b/1000000:.1f}Mb" for a, b in bin_edges]
    all_keys = win_names + bin_names

    cov_cnt = {k: np.zeros(n, dtype=np.int64) for k in all_keys}
    het_cnt = {k: np.zeros(n, dtype=np.int64) for k in all_keys}
    # Also compute site-level pairwise genotype agreement on chr2_hemi for Garnacha
    p = DATA / "ase_joint" / "exploratory_joint74_snps_ad.tsv.gz"
    with gzip.open(p, "rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        # Columns: chrom, pos, ref, alt, qual, WGS_TT, WGS_TB, ERR...
        acc_idx = [hdr.index(a) for a in accs]
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            ch = parts[0]
            pos = int(parts[1])
            qual = float(parts[4])
            if qual < 30.0:
                continue
            targets = []
            if ch in ("1", "2", "5") and 1_000_000 <= pos <= 3_500_000:
                targets.append("disomic_ctrl_1_3.5")
            elif ch == "2" and 13_000_000 <= pos <= 18_500_000:
                targets.append("chr2_hemi_13_18.5")
                if 14_000_000 <= pos <= 14_600_000:
                    targets.append("chr2_myba_14.0_14.6")
                for (a, b), bn in zip(bin_edges, bin_names):
                    if a <= pos < b:
                        targets.append(bn)
                        break
            elif ch == "5" and 13_380_000 <= pos <= 21_950_000:
                targets.append("chr5_hemi_13.4_22")
            if not targets:
                continue

            for i, col_i in enumerate(acc_idx):
                ad = parts[col_i]
                if ad == "0,0":
                    continue
                comma = ad.find(",")
                r = int(ad[:comma])
                a_cnt = int(ad[comma + 1:])
                dp = r + a_cnt
                if dp >= 10:
                    is_het = (min(r, a_cnt) >= 2) and ((min(r, a_cnt) / dp) >= 0.20)
                    for tk in targets:
                        cov_cnt[tk][i] += 1
                        if is_het:
                            het_cnt[tk][i] += 1

    out = pd.DataFrame({"run_accession": accs})
    for k in all_keys:
        out[f"cov_{k}"] = cov_cnt[k]
        out[f"het_{k}"] = het_cnt[k]
        out[f"het_rate_{k}"] = np.where(cov_cnt[k] > 0, het_cnt[k] / cov_cnt[k], np.nan)
    return out


def parse_stage_color_from_title(s: str) -> tuple[str, str, str, str]:
    # Examples: GB1FV, GT1FM, GA1FM, TB1SPV, TT3SV
    geno = s[:2]  # GB, GT, GA, TB, TT
    rep = s[2]
    tissue = "Flesh" if s[3] == "F" else "Skin"
    stage = s[4:]  # PV, V, M
    if stage == "M":
        stage = "PM"
    return geno, rep, tissue, stage


def main() -> None:
    meta = pd.read_csv(DATA / "meta" / "grape72_samples.tsv", sep="\t")
    manifest = load_manifest()
    print(f"Loaded meta ({len(meta)} runs) and manifest ({len(manifest)} genes)")

    counts = load_counts_matrix(meta)
    # Diploid background = all genes NOT in TB_hemizygous and NOT on chr2 13-18.5 Mb or chr5 13.38-21.95 Mb
    man_idx = manifest.set_index("gene_id").reindex(counts.index)
    is_hemi_or_target = (
        (man_idx["dna_class"] == "TB_hemizygous")
        | ((man_idx["chr"].astype(str) == "2") & (man_idx["start"] >= 12_500_000) & (man_idx["end"] <= 19_000_000))
        | ((man_idx["chr"].astype(str) == "5") & (man_idx["start"] >= 13_000_000) & (man_idx["end"] <= 22_500_000))
    ).to_numpy()
    diploid_mask = ~is_hemi_or_target

    sf = deseq2_size_factors(counts, diploid_mask)
    norm_counts = counts.div(sf, axis=1)
    log2_norm = np.log2(norm_counts + 1.0)

    # Save raw & diploid-normalized count matrices for downstream scripts
    counts.to_csv(RES / "counts_raw_72samples.tsv.gz", sep="\t", compression="gzip")
    norm_counts.round(3).to_csv(RES / "counts_diploid_norm_72samples.tsv.gz", sep="\t", compression="gzip")
    print(f"Diploid size factors range: {sf.min():.4f} to {sf.max():.4f} (n_ref_genes={int(np.all(counts.iloc[diploid_mask].to_numpy() > 0, axis=1).sum())})")

    # 1. Heterozygosity scan from exploratory_joint74_snps_ad.tsv.gz
    het_df = compute_sample_heterozygosity(meta)
    merged = meta.merge(het_df, on="run_accession")
    merged["size_factor"] = merged["run_accession"].map(sf)
    merged["total_assigned_reads"] = merged["run_accession"].map(counts.sum(axis=0))

    # 2. Anthocyanin & MYBA marker expression (log2 norm counts)
    # Key Vitis 12X genes:
    # VvMYBA1 = VIT_02s0033g00410, VvMYBA2 = VIT_02s0033g00390, VvMYBA3 = VIT_02s0033g00450
    # VvUFGT = VIT_16s0039g02230, VvGST4 = VIT_04s0079g00690
    markers = {
        "MYBA1": "VIT_02s0033g00410",
        "MYBA2": "VIT_02s0033g00390",
        "MYBA3": "VIT_02s0033g00450",
        "UFGT": "VIT_16s0039g02230",
        "GST4": "VIT_04s0079g00690",
    }
    for m_name, gid in markers.items():
        if gid in log2_norm.index:
            merged[f"log2_{m_name}"] = merged["run_accession"].map(log2_norm.loc[gid])
        else:
            merged[f"log2_{m_name}"] = np.nan

    # Parse genotype from BOTH ena_sample_title and ena_library_name / submitted_fastq_prefix
    merged["geno_from_title"] = merged["ena_sample_title"].str[:2]
    merged["geno_from_lib"] = merged["ena_library_name"].str[:2].replace({"GA": "GB"})
    # Fastq second letter: A=GB, G=GT, B=TB, T=TT
    fq_map = {"A": "GB", "G": "GT", "B": "TB", "T": "TT"}
    merged["geno_from_fastq"] = merged["submitted_fastq_prefix"].str[1].map(fq_map)
    fq_stage_map = {"P": "PV", "V": "V", "M": "PM"}
    merged["stage_from_fastq"] = merged["submitted_fastq_prefix"].str[0].map(fq_stage_map)

    # 3. PCA on Garnacha diploid background genes (top 3000 most variable) to resolve ERR11156391 stage & color
    g_mask = merged["cultivar"] == "Garnacha"
    g_accs = merged.loc[g_mask, "run_accession"].tolist()
    X_g = log2_norm.loc[counts.index[diploid_mask], g_accs]
    top_genes = X_g.var(axis=1).nlargest(3000).index
    M = X_g.loc[top_genes].to_numpy().T  # 36 x 3000
    M = M - M.mean(axis=0, keepdims=True)
    U, S, _ = np.linalg.svd(M, full_matrices=False)
    var_exp = (S ** 2) / np.sum(S ** 2)
    pc_df = pd.DataFrame({
        "run_accession": g_accs,
        "Garnacha_PC1": U[:, 0] * S[0],
        "Garnacha_PC2": U[:, 1] * S[1],
        "Garnacha_PC3": U[:, 2] * S[2],
    })
    merged = merged.merge(pc_df, on="run_accession", how="left")

    # Compute correlation of ERR11156391 against verified GB/GT Flesh PV vs V vs PM centroids
    X_g_all = X_g.loc[top_genes]
    ver_g = merged[(merged["cultivar"] == "Garnacha") & (merged["label_status"] == "VERIFIED_CONSISTENT")]
    print("\n=== A. VERIFIED HETEROZYGOSITY BY GENOTYPE (chr2 hemi vs chr5 hemi vs disomic ctrl) ===")
    ver_all = merged[merged["label_status"] == "VERIFIED_CONSISTENT"]
    summary_het = ver_all.groupby("geno_from_title")[[
        "het_rate_disomic_ctrl_1_3.5",
        "het_rate_chr2_hemi_13_18.5",
        "het_rate_chr2_myba_14.0_14.6",
        "het_rate_chr5_hemi_13.4_22",
        "het_rate_chr2_13_14.0Mb",
        "het_rate_chr2_14_15.0Mb",
        "het_rate_chr2_15_16.0Mb",
        "het_rate_chr2_16_17.0Mb",
        "het_rate_chr2_17_18.5Mb",
    ]].agg(["mean", "min", "max"])
    print(summary_het.round(4).to_string())

    print("\n=== B. ALL 13 FLAGGED GARNACHA SAMPLES — GENOTYPE + MARKER + PCA DIAGNOSTIC ===")
    flagged = merged[merged["hold_for_downstream_review"] == True].copy()
    cols_show = [
        "run_accession", "ena_sample_title", "ena_library_name", "submitted_fastq_prefix",
        "tissue", "geno_from_title", "geno_from_fastq",
        "het_rate_disomic_ctrl_1_3.5", "het_rate_chr2_hemi_13_18.5",
        "het_rate_chr2_13_14.0Mb", "het_rate_chr2_14_15.0Mb", "het_rate_chr2_15_16.0Mb",
        "het_rate_chr2_16_17.0Mb", "het_rate_chr2_17_18.5Mb",
        "log2_MYBA1", "log2_MYBA2", "log2_UFGT", "log2_GST4",
        "Garnacha_PC1", "Garnacha_PC2",
    ]
    print(flagged[cols_show].round(3).to_string(index=False))

    print("\n=== C. VERIFIED GARNACHA SKIN (V) & FLESH (PV vs V) BENCHMARKS ===")
    ver_g_skin_v = ver_g[(ver_g["tissue"] == "Skin") & (ver_g["stage_paper"] == "V")]
    print("Verified Garnacha Skin V:")
    print(ver_g_skin_v[["run_accession", "geno_from_title", "het_rate_chr2_hemi_13_18.5", "log2_MYBA1", "log2_MYBA2", "log2_UFGT", "log2_GST4"]].round(3).to_string(index=False))

    # Stage correlation for ERR11156391 & ERR11156392 against verified Garnacha Flesh PV vs V
    print("\nStage check for ERR11156391 (conflicted) and ERR11156392 (verified V) vs Garnacha Flesh centroids:")
    for st in ("PV", "V"):
        ref_accs = ver_g[(ver_g["tissue"] == "Flesh") & (ver_g["stage_paper"] == st)]["run_accession"].tolist()
        centroid = X_g_all[ref_accs].mean(axis=1)
        for test_acc in ["ERR11156391", "ERR11156392"]:
            # Exclude self from centroid
            other = [a for a in ref_accs if a != test_acc]
            c_other = X_g_all[other].mean(axis=1)
            r = np.corrcoef(X_g_all[test_acc], c_other)[0, 1]
            dist = float(np.sqrt(np.mean((X_g_all[test_acc] - c_other) ** 2)))
            print(f"  {test_acc} vs verified Flesh {st} (n={len(other)}): r={r:.5f}, RMSE={dist:.4f}")

    # Also print verified Garnacha Flesh PV vs V PC1/PC2
    ver_g_fl = merged[(merged["cultivar"] == "Garnacha") & (merged["tissue"] == "Flesh") & (merged["stage_paper"].isin(["PV", "V"]))]
    print("\nAll Garnacha Flesh PV/V samples PC1/PC2:")
    print(ver_g_fl[["run_accession", "ena_sample_title", "ena_library_name", "submitted_fastq_prefix", "label_status", "Garnacha_PC1", "Garnacha_PC2"]].round(2).to_string(index=False))
    print(f"Garnacha PCA variance explained: PC1={var_exp[0]*100:.1f}%, PC2={var_exp[1]*100:.1f}%, PC3={var_exp[2]*100:.1f}%")

    merged.to_csv(RES / "sample_qc_and_garnacha_diagnostics.csv", index=False)
    print(f"\nSaved {RES / 'sample_qc_and_garnacha_diagnostics.csv'}")


if __name__ == "__main__":
    main()
