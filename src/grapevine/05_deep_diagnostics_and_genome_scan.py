"""Whole-genome Vitis Chromosome 1-19 dosage scan, outlier dissection, tissue-swap audit, and disattenuated R^2."""
from __future__ import annotations

import gzip
import re
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

PROJ = Path(os.environ.get("PLANT_ALLELE_DOSAGE_DIR", str(Path(__file__).resolve().parents[2])))
DATA = PROJ / "data" / "ceres_v1.0.2"
RES = PROJ / "results"


def load_gtf_gene_names(gtf_gz: Path) -> dict[str, tuple[str, str]]:
    """Extract gene_id -> (gene_name, description/biotype) from GTF gene lines."""
    out = {}
    p_id = re.compile(r'gene_id "([^"]+)"')
    p_nm = re.compile(r'gene_name "([^"]+)"')
    p_bio = re.compile(r'gene_biotype "([^"]+)"')
    with gzip.open(gtf_gz, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) >= 9 and parts[2] == "gene":
                m_id = p_id.search(parts[8])
                if m_id:
                    gid = m_id.group(1)
                    nm = p_nm.search(parts[8]).group(1) if p_nm.search(parts[8]) else ""
                    bio = p_bio.search(parts[8]).group(1) if p_bio.search(parts[8]) else ""
                    out[gid] = (nm, bio)
    return out


def main() -> None:
    norm = pd.read_csv(RES / "counts_diploid_norm_72samples.tsv.gz", sep="\t", index_col=0)
    dosage = pd.read_csv(RES / "tempranillo_gene_dosage_table.csv")
    ase = pd.read_csv(RES / "tempranillo_ase_gene_model.csv")
    g_meta = pd.read_csv(RES / "garnacha_36samples_resolved_table.csv")
    meta = pd.read_csv(DATA / "meta" / "grape72_samples.tsv", sep="\t")
    manifest = pd.read_csv((DATA / "pkg_ref" / "vitis_12x_dna_gene_manifest.tsv.gz" if (DATA / "pkg_ref" / "vitis_12x_dna_gene_manifest.tsv.gz").exists() else Path(__file__).resolve().parents[2] / "pipelines" / "scinet_ceres" / "stage1_vitis_standard" / "meta" / "vitis_12x_dna_gene_manifest.tsv.gz"), sep="\t")

    # 1. Whole-genome (chr1..19) 1-Mb window TB/TT and GB/GT RNA dosage scan (detect ANY hidden deletions on chr9 or elsewhere)
    print("=== 1. WHOLE-GENOME (CHR 1-19) 1-Mb SLIDING-WINDOW RNA DOSAGE SCAN (med TB/TT < 0.75 or GB/GT < 0.75, n>=8 genes) ===")
    t_meta = meta[meta["cultivar"] == "Tempranillo"].copy()
    t_meta["geno"] = t_meta["ena_sample_title"].str[:2]
    tt_a = t_meta[t_meta["geno"] == "TT"]["run_accession"].tolist()
    tb_a = t_meta[t_meta["geno"] == "TB"]["run_accession"].tolist()
    gb_a = g_meta[g_meta["geno_empirical_chr2"] == "GB"]["run_accession"].tolist()
    gt_a = g_meta[g_meta["geno_empirical_chr2"] == "GT"]["run_accession"].tolist()

    pc = manifest[manifest["biotype"] == "protein_coding"].copy()
    pc["chr_s"] = pc["chr"].astype(str)
    pc["TT_m"] = norm[tt_a].mean(axis=1).reindex(pc["gene_id"]).to_numpy()
    pc["TB_m"] = norm[tb_a].mean(axis=1).reindex(pc["gene_id"]).to_numpy()
    pc["GT_m"] = norm[gt_a].mean(axis=1).reindex(pc["gene_id"]).to_numpy()
    pc["GB_m"] = norm[gb_a].mean(axis=1).reindex(pc["gene_id"]).to_numpy()
    pc["TB_TT"] = np.where(pc["TT_m"] >= 10.0, pc["TB_m"] / pc["TT_m"], np.nan)
    pc["GB_GT"] = np.where(pc["GT_m"] >= 10.0, pc["GB_m"] / pc["GT_m"], np.nan)

    # Check per-chromosome median first (chr1..19)
    print("  Per-chromosome median TB/TT and GB/GT (all expressed protein-coding genes):")
    for ch in [str(i) for i in range(1, 20)]:
        sub = pc[pc["chr_s"] == ch]
        tb_med = sub["TB_TT"].median()
        gb_med = sub["GB_GT"].median()
        print(f"    chr{ch:>2s}: n_expr_TT={int(sub['TB_TT'].notna().sum()):4d} TB/TT={tb_med:.4f} | n_expr_GT={int(sub['GB_GT'].notna().sum()):4d} GB/GT={gb_med:.4f}")

    # 1-Mb bin scan across chr1..19 for any windows < 0.78
    print("\n  1-Mb windows with median TB/TT < 0.78 OR GB/GT < 0.78 (min 6 expressed genes):")
    for ch in [str(i) for i in range(1, 20)]:
        sub = pc[pc["chr_s"] == ch].copy()
        if sub.empty:
            continue
        sub["mb"] = (sub["start"] // 1_000_000).astype(int)
        for mb, grp in sub.groupby("mb"):
            t_vals = grp["TB_TT"].dropna()
            g_vals = grp["GB_GT"].dropna()
            t_med = float(t_vals.median()) if len(t_vals) >= 6 else np.nan
            g_med = float(g_vals.median()) if len(g_vals) >= 6 else np.nan
            if (np.isfinite(t_med) and t_med < 0.78) or (np.isfinite(g_med) and g_med < 0.78):
                segs = ",".join(sorted(set(grp["hemi_segment"]) - {"none"})) or "none"
                print(f"    chr{ch:>2s}:{mb:2d}-{mb+1:2d}Mb | TB/TT={t_med:.3f} (n={len(t_vals):2d}) | GB/GT={g_med:.3f} (n={len(g_vals):2d}) | manifest_seg={segs}")

    # Specifically inspect chr9 in 1-Mb bins
    print("\n  Detailed chr9 2-Mb scan (since chr9 was kept in compact BAMs):")
    c9 = pc[pc["chr_s"] == "9"].copy()
    c9["b2"] = (c9["start"] // 2_000_000).astype(int) * 2
    for b2, grp in c9.groupby("b2"):
        tv = grp["TB_TT"].dropna()
        gv = grp["GB_GT"].dropna()
        print(f"    chr9:{b2:2d}-{b2+2:2d}Mb | TB/TT={tv.median():.4f} (n={len(tv):3d}) | GB/GT={gv.median():.4f} (n={len(gv):3d})")

    # 2. Check ERR11156403 (and ALL 72 samples) for Tissue identity (Skin vs Flesh)
    print("\n=== 2. FULL 72-SAMPLE TISSUE & STAGE IDENTITY AUDIT (CHECKING ERR11156403!) ===")
    # Find top 100 Skin-vs-Flesh genes strictly on the 36 verified Tempranillo samples
    t_skin = t_meta[t_meta["tissue"] == "Skin"]["run_accession"].tolist()
    t_flesh = t_meta[t_meta["tissue"] == "Flesh"]["run_accession"].tolist()
    log2n = np.log2(norm + 1.0)
    diff_sf = log2n[t_skin].mean(axis=1) - log2n[t_flesh].mean(axis=1)
    skin_genes = diff_sf.nlargest(100).index
    flesh_genes = diff_sf.nsmallest(100).index
    # Tissue score = mean(skin_genes) - mean(flesh_genes) (>0 = Skin, <0 = Flesh)
    t_score = log2n.loc[skin_genes].mean(axis=0) - log2n.loc[flesh_genes].mean(axis=0)

    audit_72 = meta[["run_accession", "cultivar", "ena_sample_title", "ena_library_name", "submitted_fastq_prefix", "tissue", "stage_paper", "label_status"]].copy()
    audit_72["skin_minus_flesh_score"] = audit_72["run_accession"].map(t_score)
    # Check range in Tempranillo Skin vs Flesh
    ts_sk = audit_72[(audit_72["cultivar"] == "Tempranillo") & (audit_72["tissue"] == "Skin")]["skin_minus_flesh_score"]
    ts_fl = audit_72[(audit_72["cultivar"] == "Tempranillo") & (audit_72["tissue"] == "Flesh")]["skin_minus_flesh_score"]
    print(f"  Tempranillo Skin score:  min={ts_sk.min():+.2f}, max={ts_sk.max():+.2f}")
    print(f"  Tempranillo Flesh score: min={ts_fl.min():+.2f}, max={ts_fl.max():+.2f}")
    midpoint = 0.5 * (ts_sk.min() + ts_fl.max())
    audit_72["empirical_tissue"] = np.where(audit_72["skin_minus_flesh_score"] > midpoint, "Skin", "Flesh")
    mism = audit_72[audit_72["empirical_tissue"] != audit_72["tissue"]]
    print(f"  Tissue mismatches across ALL 72 samples (threshold={midpoint:+.2f}): n={len(mism)}")
    if len(mism) > 0:
        print(mism.round(3).to_string(index=False))
    # Also print all Garnacha PM samples' tissue scores
    print("\n  All 12 Garnacha PM samples tissue scores:")
    g_pm = audit_72[(audit_72["cultivar"] == "Garnacha") & (audit_72["stage_paper"] == "PM")]
    print(g_pm[["run_accession", "ena_sample_title", "ena_library_name", "submitted_fastq_prefix", "tissue", "empirical_tissue", "skin_minus_flesh_score"]].round(3).to_string(index=False))

    # 3. Inspect VIT_05s0136g00260 and ALL ASE outliers (C_g < 0.75 or C_g > 1.25) across Tempranillo AND Garnacha
    print("\n=== 3. DISSECTING ASE OUTLIERS (C_g < 0.75 or C_g > 1.25) IN TEMPRANILLO & GARNACHA ===")
    gnames = load_gtf_gene_names(DATA / "pkg_ref" / "Vitis_vinifera.12X.52.gtf.gz")
    g20 = ase[(ase["TT_mean_all"] >= 10.0) & (ase["tt_ase_dp"] >= 20)].copy()
    g20["GB_m"] = pc.set_index("gene_id")["GB_m"].reindex(g20["gene_id"]).to_numpy()
    g20["GT_m"] = pc.set_index("gene_id")["GT_m"].reindex(g20["gene_id"]).to_numpy()
    g20["GB_GT_ratio"] = np.where(g20["GT_m"] >= 10.0, g20["GB_m"] / g20["GT_m"], np.nan)
    g20["gene_name"] = [gnames.get(g, ("", ""))[0] for g in g20["gene_id"]]

    outs = g20[(g20["cis_comp_C"] < 0.75) | (g20["cis_comp_C"] > 1.25)].sort_values("cis_comp_C")
    print(outs[["gene_id", "hemi_segment", "n_snps", "tt_ase_dp", "TT_mean_all", "f_rem_TT", "pooled_ratio_TB_TT", "cis_comp_C", "GT_m", "GB_GT_ratio"]].round(3).to_string(index=False))

    # Detailed 6-context profile of VIT_05s0136g00260 in BOTH Tempranillo and Garnacha
    gid_star = "VIT_05s0136g00260"
    print(f"\n  Detailed 6-context expression of {gid_star} (chr5 TB_hemi_5A, diploid in Garnacha!):")
    for cult, df_m, gcol in [("Tempranillo", t_meta, "geno"), ("Garnacha", g_meta, "geno_empirical_chr2")]:
        st_col = "stage_paper" if cult == "Tempranillo" else "stage_resolved"
        for tis in ("Flesh", "Skin"):
            for st in ("PV", "V", "PM"):
                sub = df_m[(df_m["tissue"] == tis) & (df_m[st_col] == st)]
                if cult == "Tempranillo":
                    red_a = sub[sub[gcol] == "TT"]["run_accession"].tolist()
                    wht_a = sub[sub[gcol] == "TB"]["run_accession"].tolist()
                else:
                    red_a = sub[sub[gcol] == "GT"]["run_accession"].tolist()
                    wht_a = sub[sub[gcol] == "GB"]["run_accession"].tolist()
                r_m = float(norm.loc[gid_star, red_a].mean()) if red_a else np.nan
                w_m = float(norm.loc[gid_star, wht_a].mean()) if wht_a else np.nan
                rat = w_m / r_m if r_m > 0 else np.nan
                print(f"    {cult:11s} {tis:5s} {st:2s}: Red={r_m:9.1f} | White={w_m:9.1f} | White/Red={rat:.4f}")

    # 4. Reference-bias-adjusted C_g & Disattenuated True Biological R^2 (using Flesh vs Skin split-half reliability)
    print("\n=== 4. REFERENCE-BIAS CORRECTION & DISATTENUATED TRUE BIOLOGICAL R^2 ===")
    # From diploid controls: b_ref = 0.5333 -> odds_bias = 0.5333 / (1 - 0.5333) = 1.1427
    b_ref = 0.5333
    odds_b = b_ref / (1.0 - b_ref)
    # Correct REF-only and ALT-only f_rem via odds-ratio inversion: f_true = f_obs / (f_obs + odds_b*(1-f_obs)) for REM_IS_REF
    for tag, rem_col, lost_col, inv in [("REM_IS_REF SNPs", "ref_only_rem", "ref_only_lost", True),
                                        ("REM_IS_ALT SNPs", "alt_only_rem", "alt_only_lost", False)]:
        sub = ase[(ase["TT_mean_all"] >= 10.0) & ((ase[rem_col].fillna(0) + ase[lost_col].fillna(0)) >= 20)].copy()
        f_raw = sub[rem_col] / (sub[rem_col] + sub[lost_col])
        if inv:
            f_adj = (f_raw / odds_b) / ((f_raw / odds_b) + (1.0 - f_raw))
        else:
            f_adj = (f_raw * odds_b) / ((f_raw * odds_b) + (1.0 - f_raw))
        c_raw = np.median(sub["pooled_ratio_TB_TT"] / f_raw)
        c_adj = np.median(sub["pooled_ratio_TB_TT"] / f_adj)
        print(f"  {tag:16s} (n={len(sub):2d}): raw C_g={c_raw:.4f} -> bias-corrected C_g={c_adj:.4f}")

    # Disattenuated cross-tissue R^2 (excluding the single trans-MYBA anthocyanin target VIT_05s0136g00260 vs including it)
    both_t = g20.dropna(subset=["f_rem_TT_flesh", "f_rem_TT_skin", "ratio_flesh", "ratio_skin"]).copy()
    for lbl, df_b in [("All 56 cross-tissue genes", both_t), ("Excl trans-anthocyanin VIT_05s0136g00260 (n=55)", both_t[both_t["gene_id"] != gid_star])]:
        r_xx = stats.pearsonr(df_b["f_rem_TT_flesh"], df_b["f_rem_TT_skin"])[0]
        r_yy = stats.pearsonr(df_b["ratio_flesh"], df_b["ratio_skin"])[0]
        r_fl_sk = stats.pearsonr(df_b["f_rem_TT_flesh"], df_b["ratio_skin"])[0]
        r_sk_fl = stats.pearsonr(df_b["f_rem_TT_skin"], df_b["ratio_flesh"])[0]
        r_cross = 0.5 * (r_fl_sk + r_sk_fl)
        r_disatt = r_cross / np.sqrt(r_xx * r_yy)
        r_pool = stats.pearsonr(df_b["f_rem_TT"], df_b["pooled_ratio_TB_TT"])[0]
        rho_pool = stats.spearmanr(df_b["f_rem_TT"], df_b["pooled_ratio_TB_TT"])[0]
        print(f"  [{lbl}]:")
        print(f"    Pooled: Pearson r={r_pool:.4f} (R^2={r_pool**2*100:.1f}%), Spearman rho={rho_pool:.4f}")
        print(f"    Split-half reliability: r(f_rem Flesh,Skin)={r_xx:.4f} | r(TB/TT Flesh,Skin)={r_yy:.4f}")
        print(f"    Cross-tissue r_mean={r_cross:.4f} -> Disattenuated r={r_disatt:.4f} (True biological R^2 = {min(1.0, r_disatt**2)*100:.1f}%)!")

    audit_72.to_csv(RES / "sample_72_tissue_stage_audit.csv", index=False)


if __name__ == "__main__":
    main()
