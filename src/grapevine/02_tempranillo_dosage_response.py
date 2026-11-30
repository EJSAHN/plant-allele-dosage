"""Tempranillo DNA copy-number confirmation versus RNA dosage response across six tissue-by-stage contexts.

Tests dosage response (TB / TT) on WGS-confirmed hemizygous genes (chr2 & chr5) vs WGS-confirmed
diploid controls (chr1/2/5) and genome-wide diploid background, with explicit sensitivity to:
  - WGS depth confirmation filter vs coordinate-only annotation (highlighting ambiguous edge genes)
  - Segment (2A, 2B, 2C, 5A, 5B, 5C)
  - Tissue (Flesh vs Skin) and developmental stage (PV, V, PM)
  - Expression level quartiles in TT
  - Exclusion of chr2 MYBA / anthocyanin master-regulator cluster
"""
from __future__ import annotations

import json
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
    meta = pd.read_csv(DATA / "meta" / "grape72_samples.tsv", sep="\t")
    manifest = pd.read_csv((DATA / "pkg_ref" / "vitis_12x_dna_gene_manifest.tsv.gz" if (DATA / "pkg_ref" / "vitis_12x_dna_gene_manifest.tsv.gz").exists() else Path(__file__).resolve().parents[2] / "pipelines" / "scinet_ceres" / "stage1_vitis_standard" / "meta" / "vitis_12x_dna_gene_manifest.tsv.gz"), sep="\t")
    wgs = pd.read_csv(DATA / "ase_joint" / "wgs_tt_tb_gene_depth.tsv", sep="\t")
    norm = pd.read_csv(RES / "counts_diploid_norm_72samples.tsv.gz", sep="\t", index_col=0)

    # Filter Tempranillo (all 36 VERIFIED_CONSISTENT)
    t_meta = meta[meta["cultivar"] == "Tempranillo"].copy()
    assert len(t_meta) == 36 and (t_meta["label_status"] == "VERIFIED_CONSISTENT").all()
    t_meta["geno"] = t_meta["ena_sample_title"].str[:2]  # TT or TB
    t_meta["context"] = t_meta["tissue"] + "_" + t_meta["stage_paper"]

    contexts = sorted(t_meta["context"].unique())  # 6 contexts: Flesh_PM, Flesh_PV, Flesh_V, Skin_PM, Skin_PV, Skin_V
    assert len(contexts) == 6

    # Compute per-context TT mean, TB mean, log2FC (pseudocount-free ratio where TT_mean >= 10, plus regularized)
    gene_df = manifest.merge(
        wgs[["gene_id", "TT_wgs_depth", "TB_wgs_depth", "TB_TT_wgs_raw_ratio", "TB_TT_wgs_norm_ratio"]],
        on="gene_id",
        how="left",
    )

    # Assign strict WGS-confirmed copy-number class
    def classify_cn(r) -> str:
        if r["biotype"] != "protein_coding":
            return "non_coding"
        dcls = r["dna_class"]
        tt_d = r["TT_wgs_depth"]
        nr = r["TB_TT_wgs_norm_ratio"]
        if dcls == "TB_hemizygous":
            if pd.isna(tt_d) or tt_d < 10.0 or pd.isna(nr):
                return "hemi_low_wgs_depth"
            if 0.35 <= nr <= 0.65:
                return "WGS_confirmed_hemi"
            elif nr > 0.70:
                return "hemi_coord_but_diploid_WGS"
            else:
                return "hemi_ambiguous_WGS"
        elif dcls in ("diploid_control_chr1", "chr2_disomic", "chr5_disomic"):
            if pd.notna(tt_d) and tt_d >= 10.0 and pd.notna(nr) and 0.80 <= nr <= 1.20:
                return "WGS_confirmed_diploid_ctrl"
            return "ctrl_other_WGS"
        else:
            return "genome_wide_diploid_bg"

    gene_df["cn_class"] = gene_df.apply(classify_cn, axis=1)

    tt_all_accs = t_meta[t_meta["geno"] == "TT"]["run_accession"].tolist()
    tb_all_accs = t_meta[t_meta["geno"] == "TB"]["run_accession"].tolist()
    gene_df["TT_mean_all"] = norm[tt_all_accs].mean(axis=1).reindex(gene_df["gene_id"]).to_numpy()
    gene_df["TB_mean_all"] = norm[tb_all_accs].mean(axis=1).reindex(gene_df["gene_id"]).to_numpy()

    # Context-matched log2(TB/TT) and linear TB/TT per gene (averaging log2 ratio across expressed contexts)
    ctx_log2_cols = []
    ctx_ratio_cols = []
    for ctx in contexts:
        tt_c = t_meta[(t_meta["context"] == ctx) & (t_meta["geno"] == "TT")]["run_accession"].tolist()
        tb_c = t_meta[(t_meta["context"] == ctx) & (t_meta["geno"] == "TB")]["run_accession"].tolist()
        assert len(tt_c) == 3 and len(tb_c) == 3
        m_tt = norm[tt_c].mean(axis=1).reindex(gene_df["gene_id"]).to_numpy()
        m_tb = norm[tb_c].mean(axis=1).reindex(gene_df["gene_id"]).to_numpy()
        gene_df[f"TT_{ctx}"] = m_tt
        gene_df[f"TB_{ctx}"] = m_tb
        # Expressed in context if TT mean >= 10 normalized counts (strict denominator filter to avoid 0/0 noise)
        ratio = np.where(m_tt >= 10.0, m_tb / m_tt, np.nan)
        log2fc = np.where((m_tt >= 10.0) & (m_tb > 0), np.log2(m_tb / m_tt), np.nan)
        gene_df[f"ratio_{ctx}"] = ratio
        gene_df[f"log2fc_{ctx}"] = log2fc
        ctx_ratio_cols.append(f"ratio_{ctx}")
        ctx_log2_cols.append(f"log2fc_{ctx}")

    # Pooled gene-level summary across contexts where TT >= 10
    gene_df["n_expr_contexts"] = np.sum(np.isfinite(gene_df[ctx_ratio_cols].to_numpy()), axis=1)
    gene_df["pooled_ratio_TB_TT"] = np.where(gene_df["TT_mean_all"] >= 10.0, gene_df["TB_mean_all"] / gene_df["TT_mean_all"], np.nan)
    gene_df["pooled_log2fc_TB_TT"] = np.where(
        (gene_df["TT_mean_all"] >= 10.0) & (gene_df["TB_mean_all"] > 0),
        np.log2(gene_df["TB_mean_all"] / gene_df["TT_mean_all"]),
        np.nan,
    )
    # Mean of per-context log2FC across expressed contexts (balanced across tissues/stages)
    with np.errstate(all="ignore"):
        gene_df["mean_ctx_log2fc"] = np.nanmean(gene_df[ctx_log2_cols].to_numpy(), axis=1)
        gene_df["median_ctx_ratio"] = np.nanmedian(gene_df[ctx_ratio_cols].to_numpy(), axis=1)

    print("=== 1. COPY-NUMBER CLASS COUNTS & EXPRESSION COVERAGE ===")
    for cls, grp in gene_df.groupby("cn_class"):
        exp = grp[grp["TT_mean_all"] >= 10.0]
        r_med, r_lo, r_hi = bootstrap_median_ci(exp["pooled_ratio_TB_TT"].to_numpy())
        l_med, l_lo, l_hi = bootstrap_median_ci(exp["pooled_log2fc_TB_TT"].to_numpy())
        w_med = float(np.nanmedian(exp["TB_TT_wgs_norm_ratio"])) if exp["TB_TT_wgs_norm_ratio"].notna().any() else np.nan
        print(
            f"  {cls:28s} | total={len(grp):5d} | expr(TT>=10)={len(exp):5d} | "
            f"WGS_med={w_med:6.3f} | RNA_ratio={r_med:.4f} [{r_lo:.4f}, {r_hi:.4f}] | "
            f"log2FC={l_med:+.4f} [{l_lo:+.4f}, {l_hi:+.4f}]"
        )

    # Statistical tests on WGS_confirmed_hemi (excluding MYBA vs including MYBA)
    hemi = gene_df[(gene_df["cn_class"] == "WGS_confirmed_hemi") & (gene_df["TT_mean_all"] >= 10.0)].copy()
    hemi_nomyba = hemi[hemi["is_myba_region"] == 0]
    ctrl = gene_df[(gene_df["cn_class"] == "WGS_confirmed_diploid_ctrl") & (gene_df["TT_mean_all"] >= 10.0)].copy()

    print("\n=== 2. PRIMARY DOSAGE COMPENSATION HYPOTHESIS TESTS (WGS_confirmed_hemi, TT>=10) ===")
    for lbl, df_sub in [("WGS_confirmed_hemi (all)", hemi), ("WGS_confirmed_hemi (excl MYBA)", hemi_nomyba), ("WGS_confirmed_diploid_ctrl", ctrl)]:
        r = df_sub["pooled_ratio_TB_TT"].dropna().to_numpy()
        lf = df_sub["pooled_log2fc_TB_TT"].dropna().to_numpy()
        w_med = float(np.nanmedian(df_sub["TB_TT_wgs_norm_ratio"]))
        r_med, r_lo, r_hi = bootstrap_median_ci(r)
        l_med, l_lo, l_hi = bootstrap_median_ci(lf)
        # Wilcoxon signed-rank vs 0.50 (pure proportional dosage) and vs 1.00 (full compensation) and vs per-gene WGS ratio
        p_vs_05 = stats.wilcoxon(r - 0.50).pvalue if len(r) >= 10 else np.nan
        p_vs_10 = stats.wilcoxon(r - 1.00).pvalue if len(r) >= 10 else np.nan
        wgs_r = df_sub.loc[df_sub["pooled_ratio_TB_TT"].notna(), "TB_TT_wgs_norm_ratio"].to_numpy()
        rna_per_copy = r / wgs_r
        rpc_med, rpc_lo, rpc_hi = bootstrap_median_ci(rna_per_copy)
        p_vs_dna = stats.wilcoxon(rna_per_copy - 1.0).pvalue if len(r) >= 10 else np.nan
        # Fraction compensated categories
        frac_lt06 = float(np.mean(r < 0.60))
        frac_06_085 = float(np.mean((r >= 0.60) & (r < 0.85)))
        frac_ge085 = float(np.mean(r >= 0.85))
        print(f"  {lbl} (n={len(r)}):")
        print(f"    WGS DNA ratio med = {w_med:.4f} | RNA TB/TT med = {r_med:.4f} (95% CI {r_lo:.4f}-{r_hi:.4f}) | log2FC med = {l_med:+.4f} ({l_lo:+.4f} to {l_hi:+.4f})")
        print(f"    RNA/DNA per-copy output med = {rpc_med:.4f} (95% CI {rpc_lo:.4f}-{rpc_hi:.4f}), Wilcoxon vs 1.0 P={p_vs_dna:.3e}")
        print(f"    Wilcoxon RNA vs 0.50 P={p_vs_05:.3e} | vs 1.00 P={p_vs_10:.3e}")
        print(f"    Distribution: <0.60 (proportional): {frac_lt06*100:.1f}% | 0.60-0.85 (partial): {frac_06_085*100:.1f}% | >=0.85 (near-full/over): {frac_ge085*100:.1f}%")

    print("\n=== 3. PER-SEGMENT BREAKDOWN (WGS_confirmed_hemi vs hemi_coord_but_diploid_WGS) ===")
    for seg in ["TB_hemi_2A", "TB_hemi_2B", "TB_hemi_2C", "TB_hemi_5A", "TB_hemi_5B", "TB_hemi_5C"]:
        sub = hemi[hemi["hemi_segment"] == seg]
        r = sub["pooled_ratio_TB_TT"].dropna().to_numpy()
        w = sub["TB_TT_wgs_norm_ratio"].dropna().to_numpy()
        r_med, r_lo, r_hi = bootstrap_median_ci(r)
        edge = gene_df[(gene_df["hemi_segment"] == seg) & (gene_df["cn_class"] == "hemi_coord_but_diploid_WGS") & (gene_df["TT_mean_all"] >= 10.0)]
        edge_str = f" | diploid-WGS edge n={len(edge)} RNA_med={edge['pooled_ratio_TB_TT'].median():.3f}" if len(edge) > 0 else ""
        print(f"  {seg}: n_expr={len(r):3d} | WGS_med={np.median(w):.4f} | RNA_med={r_med:.4f} [{r_lo:.4f}, {r_hi:.4f}] | RNA/DNA={np.median(r/w):.4f}{edge_str}")

    print("\n=== 4. PER-CONTEXT BREAKDOWN (6 Tissue x Stage Contexts, WGS_confirmed_hemi) ===")
    ctx_rows = []
    for ctx in contexts:
        r_h = hemi[f"ratio_{ctx}"].dropna().to_numpy()
        r_c = ctrl[f"ratio_{ctx}"].dropna().to_numpy()
        hm, hlo, hhi = bootstrap_median_ci(r_h)
        cm, clo, chi = bootstrap_median_ci(r_c)
        # Normalized to diploid control median in that exact context
        adj = r_h / cm
        am, alo, ahi = bootstrap_median_ci(adj)
        p_05 = stats.wilcoxon(adj - 0.50).pvalue
        print(f"  {ctx:10s} | n_hemi={len(r_h):3d} | hemi_med={hm:.4f} [{hlo:.4f},{hhi:.4f}] | ctrl_med={cm:.4f} | ctrl_adj_hemi={am:.4f} [{alo:.4f},{ahi:.4f}] (P vs 0.50: {p_05:.2e})")
        ctx_rows.append({"context": ctx, "n_hemi": len(r_h), "hemi_med": hm, "hemi_lo": hlo, "hemi_hi": hhi,
                         "n_ctrl": len(r_c), "ctrl_med": cm, "ctrl_adj_hemi_med": am, "p_vs_05": p_05})

    print("\n=== 5. EXPRESSION QUARTILE BREAKDOWN IN TT (WGS_confirmed_hemi) ===")
    hemi["expr_q"] = pd.qcut(hemi["TT_mean_all"], 4, labels=["Q1_low", "Q2", "Q3", "Q4_high"])
    for q, grp in hemi.groupby("expr_q", observed=True):
        r = grp["pooled_ratio_TB_TT"].dropna().to_numpy()
        w = grp["TB_TT_wgs_norm_ratio"].dropna().to_numpy()
        rm, rlo, rhi = bootstrap_median_ci(r)
        print(f"  {str(q):8s} (n={len(r):2d}, TT_med={grp['TT_mean_all'].median():7.1f}) | RNA_med={rm:.4f} [{rlo:.4f}, {rhi:.4f}] | RNA/DNA={np.median(r/w):.4f}")

    # Correlation between WGS depth ratio and RNA ratio across all 313 annotated hemi_segment expressed genes
    all_hemi_coord = gene_df[(gene_df["dna_class"] == "TB_hemizygous") & (gene_df["TT_mean_all"] >= 10.0) & (gene_df["TT_wgs_depth"] >= 10.0)].dropna(subset=["TB_TT_wgs_norm_ratio", "pooled_ratio_TB_TT"])
    rho_dna_rna, p_dna_rna = stats.spearmanr(all_hemi_coord["TB_TT_wgs_norm_ratio"], all_hemi_coord["pooled_ratio_TB_TT"])
    print(f"\n=== 6. DNA-vs-RNA COPY-NUMBER CONCORDANCE ACROSS ALL 313 HEMI-WINDOW EXPRESSED GENES ===")
    print(f"  n={len(all_hemi_coord)} | Spearman rho(WGS_ratio, RNA_ratio) = {rho_dna_rna:.4f} (P = {p_dna_rna:.3e})")

    gene_df.to_csv(RES / "tempranillo_gene_dosage_table.csv", index=False)
    pd.DataFrame(ctx_rows).to_csv(RES / "tempranillo_context_dosage_summary.csv", index=False)
    print(f"\nSaved {RES / 'tempranillo_gene_dosage_table.csv'} and context summary.")


if __name__ == "__main__":
    main()
