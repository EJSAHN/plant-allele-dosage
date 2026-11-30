"""Grapevine errors-in-variables, cross-tissue split, heterogeneity, and TB-purity sensitivity analysis.

Computes and saves results/revision_reanalysis_summary.json:
  1. M1: Same-gene-set disattenuation inputs + 4,000-resample gene-level bootstrap 95% CI.
  2. M2: Same-tissue vs. Zero-overlap Cross-tissue selective-compensation test (eliminating regression-to-the-mean)
         + formal TOST equivalence test against +-10% margin ([0.90, 1.10]).
  3. M3: Per-gene biological-replicate SE & Cochran Q / DerSimonian-Laird tau^2 heterogeneity test + full outlier audit.
  4. M4: Uniform pre-specified SNP-level TB RNA purity filter (>=90% at TB DP>=10) applied to EVERY gene;
         results reported with and without filtered genes (incl. VIT_02s0033g00870).
  5. M5: Uniform pre-specified Garnacha trans covariate (|log2 GB/GT| > 1 and Cg / (GB/GT)) + stage-by-stage VvCHS3 counts.
  6. M6: Exact VvMYBA1/2/3 audit (why MYBA1 & MYBA3 are outside the 126 set) & Garnacha 250-kb LOH coverage boundaries.
  7. Heterozygosity regression controlling for expression & gene length + DNA-depth negative control + N-mask count parity vs het/kb.
  8. Minor #8 & #11: ERR11156403 vs ERR11156407 correlation check + single-independent-SNP-per-gene ASE prevalence (zero read double-counting).
  9. Check exact CODE3 WGS aligner binary & control coordinates directly from archived CODE3_CERES_Grape72_WGS_v1.0.2.zip!
"""
from __future__ import annotations

import json
import zipfile
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

PROJ = Path(os.environ.get("PLANT_ALLELE_DOSAGE_DIR", str(Path(__file__).resolve().parents[2])))
C3_DIR = PROJ / "data" / "ceres_v1.0.2"
C4_DIR = PROJ / "data" / "ceres_code4_nmask_v1.0.0"
RES = PROJ / "results"


def bci(vals: np.ndarray, n_boot: int = 4000, seed: int = 20261126) -> tuple[float, float, float]:
    vals = vals[np.isfinite(vals)]
    rng = np.random.default_rng(seed)
    m = np.median(vals[rng.integers(0, len(vals), size=(n_boot, len(vals)))], axis=1)
    return float(np.median(vals)), float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


def main() -> None:
    master = pd.read_csv(RES / "tempranillo_126_hemizygous_master_annotated.csv")
    dosage = pd.read_csv(RES / "tempranillo_gene_dosage_table.csv")
    gm4 = pd.read_csv(RES / "tempranillo_code4_nmask_ase_gene_model.csv")
    gm4_i100 = pd.read_csv(RES / "tempranillo_code4_nmask_indelfree100_gene_model.csv")
    snps4 = pd.read_csv(RES / "tempranillo_code4_nmask_phased_snps.csv")
    norm_c4 = pd.read_csv(RES / "counts_diploid_norm_tempranillo36_code4_nmask.tsv.gz", sep="\t", index_col=0)
    norm_c3 = pd.read_csv(RES / "counts_diploid_norm_72samples.tsv.gz", sep="\t", index_col=0)
    t_meta = pd.read_csv(C4_DIR / "meta" / "tempranillo36_samples.tsv", sep="\t")
    t_meta["geno"] = t_meta["ena_sample_title"].str[:2]
    t_meta["rep"] = t_meta["rep_ena_title"].astype(int)
    t_meta["context"] = t_meta["tissue"] + "_" + t_meta["stage_code_ena"]
    garn_meta = pd.read_csv(RES / "garnacha_36samples_resolved_table.csv")
    audit72 = pd.read_csv(RES / "sample_72_tissue_stage_audit.csv")

    out: dict = {}

    # === 0. VERIFY STAGE-1 WGS ALIGNER & CONTROL COORDS ===
    repo_root = Path(__file__).resolve().parents[2]
    s1_scripts = repo_root / "pipelines" / "scinet_ceres" / "stage1_vitis_standard" / "scripts"
    c3_zip = PROJ / "ceres_packages" / "CODE3_CERES_Grape72_WGS_v1.0.2.zip"
    wgs_aligner_lines = []
    if s1_scripts.exists():
        for fp in sorted(s1_scripts.iterdir()):
            if fp.suffix in (".sh", ".py") and any(k in fp.name.lower() for k in ("wgs", "ase", "depth")):
                for ln in fp.read_text(encoding="utf-8", errors="ignore").splitlines():
                    if any(k in ln.lower() for k in ("minimap2", "bwa", "1000000", "3500000", "ctrl_")):
                        wgs_aligner_lines.append(f"{fp.name}: {ln.strip()}")
    elif c3_zip.exists():
        with zipfile.ZipFile(c3_zip, "r") as zf:
            for nm in zf.namelist():
                if nm.endswith((".sh", ".py")) and ("wgs" in nm.lower() or "ase" in nm.lower() or "depth" in nm.lower()):
                    txt = zf.read(nm).decode("utf-8", errors="ignore")
                    for ln in txt.splitlines():
                        if any(k in ln.lower() for k in ("minimap2", "bwa", "1000000", "3500000", "ctrl_")):
                            wgs_aligner_lines.append(f"{Path(nm).name}: {ln.strip()}")
    print("=== 0. CODE3 v1.0.2 ARCHIVED WGS ALIGNER & CONTROL COORDS CHECK ===")
    for l in wgs_aligner_lines[:15]:
        print(" ", l)
    out["code3_wgs_aligner_audit"] = wgs_aligner_lines[:20]

    # === 1. M1: SAME-GENE-SET ATTENUATION-CORRECTED R^2 + 4,000-RESAMPLE BOOTSTRAP 95% CI ===
    print("\n=== 1. M1: SAME-GENE-SET DISATTENUATION + BOOTSTRAP 95% CI ===")
    m1_res = {}
    for lbl, gm_df in [("INDEL_free_100bp_excl_VvCHS3", gm4_i100), ("Nmask_all_excl_VvCHS3", gm4)]:
        ct = gm_df.dropna(subset=["f_rem_TT_flesh", "f_rem_TT_skin", "ratio_flesh", "ratio_skin"]).copy()
        ct = ct[ct["gene_id"] != "VIT_05s0136g00260"].copy()
        xf, xs = ct["f_rem_TT_flesh"].to_numpy(), ct["f_rem_TT_skin"].to_numpy()
        yf, ys = ct["ratio_flesh"].to_numpy(), ct["ratio_skin"].to_numpy()
        r_xx = float(stats.pearsonr(xf, xs)[0])
        r_yy = float(stats.pearsonr(yf, ys)[0])
        r_f2s = float(stats.pearsonr(xf, ys)[0])
        r_s2f = float(stats.pearsonr(xs, yf)[0])
        r_dis = 0.5 * (r_f2s + r_s2f) / np.sqrt(r_xx * r_yy)
        r2_dis = float(r_dis ** 2)
        # Gene-level bootstrap 95% CI
        rng = np.random.default_rng(20261126)
        n = len(ct)
        b_r2 = []
        for _ in range(4000):
            ix = rng.integers(0, n, size=n)
            xx = stats.pearsonr(xf[ix], xs[ix])[0]
            yy = stats.pearsonr(yf[ix], ys[ix])[0]
            f2s = stats.pearsonr(xf[ix], ys[ix])[0]
            s2f = stats.pearsonr(xs[ix], yf[ix])[0]
            if xx > 0.05 and yy > 0.05:
                rd = 0.5 * (f2s + s2f) / np.sqrt(xx * yy)
                b_r2.append(min(1.0, rd ** 2))
        lo, hi = float(np.percentile(b_r2, 2.5)), float(np.percentile(b_r2, 97.5))
        print(f"  {lbl:30s} (n={n}): r_xx={r_xx:.4f}, r_yy={r_yy:.4f}, r_Fl->Sk={r_f2s:.4f}, r_Sk->Fl={r_s2f:.4f} -> r_dis={r_dis:.4f}, R^2_shared={r2_dis*100:.1f}% (95% CI {lo*100:.1f}%-{hi*100:.1f}%)")
        m1_res[lbl] = {"n": n, "r_xx": r_xx, "r_yy": r_yy, "r_f2s": r_f2s, "r_s2f": r_s2f, "r_dis": float(r_dis), "r2_shared": r2_dis, "r2_ci95": [lo, hi]}
    out["M1_same_set_disattenuation"] = m1_res

    # === 2. M2: CROSS-TISSUE SELECTIVE-COMPENSATION TEST (ELIMINATING REGRESSION TO THE MEAN) + TOST ===
    print("\n=== 2. M2: SAME-TISSUE vs CROSS-TISSUE SELECTIVE-COMPENSATION & TOST EQUIVALENCE ===")
    ct100 = gm4_i100.dropna(subset=["f_rem_TT_flesh", "f_rem_TT_skin", "ratio_flesh", "ratio_skin"]).copy()
    ct100_no = ct100[~ct100["gene_id"].isin(["VIT_05s0136g00260", "VIT_02s0033g00870"])].copy()
    ct100_all53 = ct100[ct100["gene_id"] != "VIT_05s0136g00260"].copy()

    m2_res = {}
    for tag, df_ct, xcol, ycol in [
        ("Same-tissue Flesh->Flesh (n=53)", ct100_all53, "f_rem_TT_flesh", "ratio_flesh"),
        ("Same-tissue Skin->Skin (n=53)", ct100_all53, "f_rem_TT_skin", "ratio_skin"),
        ("Cross-tissue Flesh->Skin (n=53)", ct100_all53, "f_rem_TT_flesh", "ratio_skin"),
        ("Cross-tissue Skin->Flesh (n=53)", ct100_all53, "f_rem_TT_skin", "ratio_flesh"),
        ("Cross-tissue Flesh->Skin excl 00870 (n=52)", ct100_no, "f_rem_TT_flesh", "ratio_skin"),
        ("Cross-tissue Skin->Flesh excl 00870 (n=52)", ct100_no, "f_rem_TT_skin", "ratio_flesh"),
    ]:
        cg = df_ct[ycol] / df_ct[xcol]
        rho, p = stats.spearmanr(df_ct[xcol], cg)
        sl, ic, _, _, se = stats.linregress(df_ct[xcol], df_ct[ycol])
        bins = {}
        for bn, msk in [("minor<0.40", df_ct[xcol] < 0.40), ("bal_0.40_0.60", (df_ct[xcol] >= 0.40) & (df_ct[xcol] <= 0.60)), ("major>0.60", df_ct[xcol] > 0.60)]:
            v = cg[msk].to_numpy()
            med, lo, hi = bci(v) if len(v) > 0 else (np.nan, np.nan, np.nan)
            bins[bn] = {"n": int(len(v)), "med": med, "ci95": [lo, hi]}
        print(f"  {tag:44s}: rho(f_rem, C_g)={rho:+.3f} (P={p:.3e}) | OLS slope={sl:.3f}+-{se:.3f} | bins: minor={bins['minor<0.40']['med']:.3f}(n={bins['minor<0.40']['n']}), bal={bins['bal_0.40_0.60']['med']:.3f}(n={bins['bal_0.40_0.60']['n']}), major={bins['major>0.60']['med']:.3f}(n={bins['major>0.60']['n']})")
        m2_res[tag] = {"rho": float(rho), "p": float(p), "slope": float(sl), "slope_se": float(se), "bins": bins}

    # Formal TOST Equivalence Test on log2(C_g) against +-10% margin ([log2(0.90), log2(1.10)])
    v100 = gm4_i100[(gm4_i100["TT_mean_all"] >= 10.0) & (gm4_i100["tt_ase_dp"] >= 20)].copy()
    v100_clean = v100[~v100["gene_id"].isin(["VIT_05s0136g00260", "VIT_02s0033g00870"])].copy()
    log2_c = np.log2(v100_clean["cis_comp_C"].to_numpy())
    lo_m, hi_m = np.log2(0.90), np.log2(1.10)  # [-0.1520, +0.1375]
    # Nonparametric Wilcoxon TOST (one-sided tests against lower & upper margins)
    p_lo_w = float(stats.wilcoxon(log2_c - lo_m, alternative="greater").pvalue)
    p_hi_w = float(stats.wilcoxon(log2_c - hi_m, alternative="less").pvalue)
    p_tost_w = max(p_lo_w, p_hi_w)
    # Also parametric t-test TOST on log2(C_g)
    se_m = np.std(log2_c, ddof=1) / np.sqrt(len(log2_c))
    mu = float(np.mean(log2_c))
    p_lo_t = float(stats.t.sf((mu - lo_m) / se_m, df=len(log2_c) - 1))
    p_hi_t = float(stats.t.cdf((mu - hi_m) / se_m, df=len(log2_c) - 1))
    p_tost_t = max(p_lo_t, p_hi_t)
    # Also tighter +-5% margin
    p_tost_w5 = max(
        float(stats.wilcoxon(log2_c - np.log2(0.95), alternative="greater").pvalue),
        float(stats.wilcoxon(log2_c - np.log2(1.05), alternative="less").pvalue),
    )
    print(f"  TOST Equivalence on clean INDEL-free (n={len(v100_clean)}, excl VvCHS3 & 00870):")
    print(f"    +-10% margin [0.90, 1.10]: Wilcoxon TOST P={p_tost_w:.3e} | t-TOST P={p_tost_t:.3e}")
    print(f"    +-5%  margin [0.95, 1.05]: Wilcoxon TOST P={p_tost_w5:.3e}")
    out["M2_selective_and_tost"] = {
        "tests": m2_res,
        "tost_clean_n": int(len(v100_clean)),
        "tost_wilcoxon_10pct_p": p_tost_w, "tost_t_10pct_p": p_tost_t, "tost_wilcoxon_5pct_p": p_tost_w5,
    }

    # === 3. M3: PER-GENE BIOLOGICAL-REPLICATE UNCERTAINTY & RANDOM-EFFECTS TAU^2 HETEROGENEITY ===
    print("\n=== 3. M3: GENE-LEVEL HETEROGENEITY (COCHRAN Q & DERSIMONIAN-LAIRD TAU^2) ===")
    # Compute log2(C_g) separately within each biological replicate (rep 1, 2, 3) for every clean gene
    het_rows = []
    for r in v100_clean.itertuples():
        gid = r.gene_id
        rep_log2c = []
        for k in (1, 2, 3):
            tt_r = getattr(r, f"TT_rep{k}_expr")
            tb_r = getattr(r, f"TB_rep{k}_expr")
            rem_k = getattr(r, f"tt_rep{k}_rem")
            lost_k = getattr(r, f"tt_rep{k}_lost")
            if tt_r >= 5.0 and tb_r > 0 and (rem_k + lost_k) >= 5 and rem_k > 0:
                fk = rem_k / (rem_k + lost_k)
                rk = tb_r / tt_r
                rep_log2c.append(np.log2(rk / fk))
        if len(rep_log2c) == 3:
            # Sampling variance of the 3-replicate mean = var(rep_log2c)/3, plus small floor from binomial ASE variance
            v_rep = float(np.var(rep_log2c, ddof=1) / 3.0)
            # Binomial delta-method variance on log2(f_rem): (1 / ln(2)^2) * (1 - f) / (dp * f)
            f0 = float(r.f_rem_TT)
            v_bin = (1.0 / (np.log(2) ** 2)) * (1.0 - f0) / max(1.0, r.tt_ase_dp * f0)
            v_i = max(v_rep, v_bin)
            y_i = float(np.log2(r.cis_comp_C))
            z_i = y_i / np.sqrt(v_i)
            p_i = float(2.0 * stats.norm.sf(abs(z_i)))
            het_rows.append({"gene_id": gid, "C_g": float(r.cis_comp_C), "log2_C": y_i, "se_log2_C": float(np.sqrt(v_i)), "v_i": v_i, "z": z_i, "p_raw": p_i})
    hdf = pd.DataFrame(het_rows)
    from scipy.stats import false_discovery_control
    hdf["fdr"] = false_discovery_control(hdf["p_raw"].to_numpy())
    # DerSimonian-Laird Q, I^2, tau^2
    w = 1.0 / hdf["v_i"].to_numpy()
    y = hdf["log2_C"].to_numpy()
    y_bar = np.sum(w * y) / np.sum(w)
    Q = float(np.sum(w * (y - y_bar) ** 2))
    df_q = len(hdf) - 1
    p_q = float(stats.chi2.sf(Q, df_q))
    C_denom = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (Q - df_q) / C_denom)
    tau = float(np.sqrt(tau2))
    I2 = max(0.0, (Q - df_q) / Q * 100.0) if Q > 0 else 0.0
    print(f"  n={len(hdf)} clean genes with 3 replicates: Cochran Q={Q:.2f} (df={df_q}, P={p_q:.3e}), I^2={I2:.1f}%, tau={tau:.4f} log2 units (~{(2**tau - 1)*100:.1f}% SD around 1.0)")
    print(f"  Genes with |log2(C_g)| > 0.30 or FDR < 0.05 (BOTH directions reported honestly!):")
    sig_h = hdf[(hdf["fdr"] < 0.05) | (hdf["log2_C"].abs() >= 0.30)].sort_values("C_g")
    print(sig_h.round(4).to_string(index=False))
    out["M3_heterogeneity"] = {
        "n_genes": int(len(hdf)), "cochran_Q": Q, "df": df_q, "p_Q": p_q, "I2_pct": I2,
        "tau_log2": tau, "tau_fold_sd_pct": float((2**tau - 1) * 100),
        "n_fdr_lt_005": int((hdf["fdr"] < 0.05).sum()),
        "notable_outliers": sig_h.to_dict("records"),
    }

    # === 4. M4: UNIFORM PRE-SPECIFIED SNP-LEVEL TB RNA PURITY FILTER (>=90% at TB DP>=10) ===
    print("\n=== 4. M4: UNIFORM PRE-SPECIFIED SNP-LEVEL TB PURITY AUDIT (>=90% WHEN TB_DP>=10) ===")
    snps4["tb_dp"] = snps4["tb_rna_rem"] + snps4["tb_rna_lost"]
    snps4["tb_pur"] = np.where(snps4["tb_dp"] >= 10, snps4["tb_rna_rem"] / np.maximum(1, snps4["tb_dp"]), 1.0)
    bad_snps = snps4[snps4["tb_pur"] < 0.90]
    print(f"  Flagged SNPs (TB_DP>=10 & TB_purity<90%): {len(bad_snps)} SNPs across {bad_snps['gene_id'].nunique()} genes:")
    print(bad_snps[["gene_id", "chrom", "pos", "rem_dir", "tt_rna_rem", "tt_rna_lost", "tb_rna_rem", "tb_rna_lost", "tb_pur", "indel_dist_bp"]].round(3).to_string(index=False))
    # Re-evaluate INDEL-free +-100bp model with uniform TB-purity-clean SNPs
    clean_snps_i100 = snps4[(snps4["indel_dist_bp"] >= 101) & (snps4["tb_pur"] >= 0.90)].copy()
    agg_cl = clean_snps_i100.groupby("gene_id", as_index=False).agg(tt_rem=("tt_rna_rem", "sum"), tt_lost=("tt_rna_lost", "sum"), n_snps=("pos", "count"))
    agg_cl["tt_dp"] = agg_cl["tt_rem"] + agg_cl["tt_lost"]
    agg_cl["f_rem"] = agg_cl["tt_rem"] / agg_cl["tt_dp"]
    agg_cl = agg_cl.merge(master[["gene_id", "TT_mean_c4", "ratio_c4", "garn_GB_GT_clean"]], on="gene_id", how="inner")
    agg_cl = agg_cl[(agg_cl["TT_mean_c4"] >= 10.0) & (agg_cl["tt_dp"] >= 20)].copy()
    agg_cl["C_g"] = agg_cl["ratio_c4"] / agg_cl["f_rem"]
    acl_no_chs = agg_cl[agg_cl["gene_id"] != "VIT_05s0136g00260"]
    acl_no_both = agg_cl[~agg_cl["gene_id"].isin(["VIT_05s0136g00260", "VIT_02s0033g00870"])]
    print(f"  Clean TB-purity + INDEL+-100bp ALL (n={len(agg_cl)}): rho={stats.spearmanr(agg_cl['f_rem'], agg_cl['ratio_c4'])[0]:.4f}, r={stats.pearsonr(agg_cl['f_rem'], agg_cl['ratio_c4'])[0]:.4f}, med C_g={agg_cl['C_g'].median():.4f}")
    print(f"  Clean TB-purity + INDEL+-100bp excl VvCHS3 (n={len(acl_no_chs)}): r={stats.pearsonr(acl_no_chs['f_rem'], acl_no_chs['ratio_c4'])[0]:.4f}, med C_g={acl_no_chs['C_g'].median():.4f}")
    print(f"  Clean TB-purity + INDEL+-100bp excl VvCHS3 & 00870 (n={len(acl_no_both)}): r={stats.pearsonr(acl_no_both['f_rem'], acl_no_both['ratio_c4'])[0]:.4f}, med C_g={acl_no_both['C_g'].median():.4f}")
    out["M4_tb_purity_filter"] = {
        "n_flagged_snps": int(len(bad_snps)), "flagged_genes": sorted(bad_snps["gene_id"].unique().tolist()),
        "r_excl_chs3_and_00870": float(stats.pearsonr(acl_no_both["f_rem"], acl_no_both["ratio_c4"])[0]),
        "n_excl_chs3_and_00870": int(len(acl_no_both)),
    }

    # === 5. M5: UNIFORM GARNACHA TRANS COVARIATE & STAGE-BY-STAGE VvCHS3 ABSOLUTE COUNTS ===
    print("\n=== 5. M5: UNIFORM GARNACHA TRANS SCREEN & STAGE-BY-STAGE VvCHS3 COUNTS ===")
    v5_g = gm4_i100[(gm4_i100["chr"].astype(str) == "5") & (gm4_i100["TT_mean_all"] >= 10.0) & (gm4_i100["tt_ase_dp"] >= 20)].merge(
        master[["gene_id", "garn_GB_GT_clean"]], on="gene_id", how="left"
    ).dropna(subset=["garn_GB_GT_clean", "cis_comp_C"])
    v5_g["abs_log2_garn"] = np.abs(np.log2(v5_g["garn_GB_GT_clean"]))
    trans_flagged = v5_g[v5_g["abs_log2_garn"] > 1.0]
    print(f"  Pre-specified |log2(Garnacha GB/GT)| > 1.0 screen across all {len(v5_g)} Chr5 phased genes flags EXACTLY {len(trans_flagged)} gene(s): {trans_flagged['gene_id'].tolist()}")
    # Trans-adjusted C_g = C_g / (GB/GT) across ALL 45 Chr5 genes (including VvCHS3)
    v5_g["C_trans_adj"] = v5_g["cis_comp_C"] / v5_g["garn_GB_GT_clean"]
    cm_adj, lo_a, hi_a = bci(v5_g["C_trans_adj"].to_numpy())
    chs_adj = float(v5_g.loc[v5_g["gene_id"] == "VIT_05s0136g00260", "C_trans_adj"].iloc[0])
    print(f"  Garnacha trans-adjusted C_g across ALL {len(v5_g)} Chr5 genes: median={cm_adj:.4f} [{lo_a:.4f},{hi_a:.4f}] | VvCHS3 trans-adjusted C_g={chs_adj:.3f} (i.e. raw 0.055 / 0.028!)")

    # Stage-by-stage absolute normalized expression of VvCHS3 in Tempranillo & Garnacha
    g_cl = garn_meta[~garn_meta["run_accession"].isin(["ERR11156403"])].copy()  # keep ERR11156391 reassigned to PV!
    chs_stages = []
    for tis in ("Flesh", "Skin"):
        for st_ena in ("PV", "V", "M"):
            tt_c = t_meta[(t_meta["geno"] == "TT") & (t_meta["tissue"] == tis) & (t_meta["stage_code_ena"] == st_ena)]["run_accession"].tolist()
            tb_c = t_meta[(t_meta["geno"] == "TB") & (t_meta["tissue"] == tis) & (t_meta["stage_code_ena"] == st_ena)]["run_accession"].tolist()
            st_res = "PM" if st_ena == "M" else st_ena
            gt_c = g_cl[(g_cl["geno_empirical_chr2"] == "GT") & (g_cl["tissue"] == tis) & (g_cl["stage_resolved"] == st_res)]["run_accession"].tolist()
            gb_c = g_cl[(g_cl["geno_empirical_chr2"] == "GB") & (g_cl["tissue"] == tis) & (g_cl["stage_resolved"] == st_res)]["run_accession"].tolist()
            tt_v, tb_v = float(norm_c4.loc["VIT_05s0136g00260", tt_c].mean()), float(norm_c4.loc["VIT_05s0136g00260", tb_c].mean())
            gt_v, gb_v = float(norm_c3.loc["VIT_05s0136g00260", gt_c].mean()), float(norm_c3.loc["VIT_05s0136g00260", gb_c].mean())
            chs_stages.append({"tissue": tis, "stage": st_ena, "TT": tt_v, "TB": tb_v, "TB_TT": tb_v / max(1e-6, tt_v), "GT": gt_v, "GB": gb_v, "GB_GT": gb_v / max(1e-6, gt_v)})
    print("\n  Stage-by-stage absolute normalized counts of VvCHS3 (VIT_05s0136g00260):")
    print(pd.DataFrame(chs_stages).round(3).to_string(index=False))
    out["M5_trans_and_chs3"] = {"flagged_genes": trans_flagged["gene_id"].tolist(), "chr5_trans_adj_med": cm_adj, "chs3_stages": chs_stages}

    # === 6. M6: VvMYBA1 / VvMYBA2 / VvMYBA3 AUDIT ===
    print("\n=== 6. M6: VvMYBA1 / VvMYBA2 / VvMYBA3 EXACT WGS & EXPRESSION AUDIT ===")
    myba_ids = ["VIT_02s0033g00380", "VIT_02s0033g00390", "VIT_02s0033g00410", "VIT_02s0033g00450"]
    myba_df = dosage[dosage["gene_id"].isin(myba_ids)][["gene_id", "chr", "start", "end", "dna_class", "cn_class", "TT_wgs_depth", "TB_wgs_depth", "TB_TT_wgs_norm_ratio", "TT_mean_all", "TB_mean_all"]].copy()
    myba_df["TT_c4"] = norm_c4[t_meta[t_meta["geno"] == "TT"]["run_accession"]].mean(axis=1).reindex(myba_df["gene_id"]).to_numpy()
    myba_df["TB_c4"] = norm_c4[t_meta[t_meta["geno"] == "TB"]["run_accession"]].mean(axis=1).reindex(myba_df["gene_id"]).to_numpy()
    print(myba_df.round(3).to_string(index=False))
    out["M6_myba_audit"] = myba_df.to_dict("records")

    # === 7. HETEROZYGOSITY MULTIVARIABLE CONTROL + DNA NEGATIVE CONTROL + N-MASK CEILING CHECK ===
    print("\n=== 7. HETEROZYGOSITY CONTROLS (EXPR + LENGTH RANK-REG, DNA NEG CTRL, N-MASK CEILING) ===")
    m125 = master[master["gene_id"] != "VIT_05s0136g00260"].copy()
    m125["gene_len"] = m125["end"] - m125["start"] + 1
    m125["wgs_dev_05"] = np.abs(m125["TB_TT_wgs_norm_ratio"] - 0.50)
    # Rank regression: rank(|ratio - 0.50|) ~ rank(het/kb) + rank(TT_mean_c4) + rank(gene_len)
    X = pd.DataFrame({
        "const": 1.0,
        "r_het": stats.rankdata(m125["wgs_tt_het_per_kb"]),
        "r_expr": stats.rankdata(m125["TT_mean_c4"]),
        "r_len": stats.rankdata(m125["gene_len"]),
    })
    y_rk = stats.rankdata(m125["dev_from_05"])
    ols = sm.OLS(y_rk, X).fit()
    rho_dna_neg, p_dna_neg = stats.spearmanr(m125["wgs_tt_het_per_kb"], m125["wgs_dev_05"])
    # N-mask read-drop check vs het/kb (Minor #12): compare N-masked TT count / Standard TT count vs het/kb
    tt_accs = t_meta[t_meta["geno"] == "TT"]["run_accession"].tolist()
    c4_tt = norm_c4[tt_accs].mean(axis=1).reindex(m125["gene_id"]).to_numpy()
    c3_tt = norm_c3[tt_accs].mean(axis=1).reindex(m125["gene_id"]).to_numpy()
    m125["nmask_to_std_tt"] = c4_tt / np.maximum(1e-6, c3_tt)
    rho_nmask_drop, p_nmask_drop = stats.spearmanr(m125["wgs_tt_het_per_kb"], m125["nmask_to_std_tt"])
    print(f"  Rank-regression controlling TT_expr + gene_len: beta_het={ols.params['r_het']:.4f}, t={ols.tvalues['r_het']:.3f}, P={ols.pvalues['r_het']:.3e}")
    print(f"  DNA negative control: corr(het/kb, |WGS ratio - 0.50|) rho={rho_dna_neg:.4f} (P={p_dna_neg:.3e})")
    print(f"  N-mask dropout check: corr(het/kb, Nmask_TT/Std_TT)   rho={rho_nmask_drop:.4f} (P={p_nmask_drop:.3e}), median ratio={np.median(m125['nmask_to_std_tt']):.4f}")
    out["het_controls"] = {
        "rank_reg_beta_het": float(ols.params["r_het"]), "rank_reg_p_het": float(ols.pvalues["r_het"]),
        "dna_neg_rho": float(rho_dna_neg), "dna_neg_p": float(p_dna_neg),
        "nmask_drop_rho": float(rho_nmask_drop), "nmask_drop_p": float(p_nmask_drop),
        "nmask_to_std_med": float(np.median(m125["nmask_to_std_tt"])),
    }

    # === 8. MINOR #8 (ERR11156403 vs ERR11156407) & MINOR #11 (SINGLE-SNP-PER-GENE ASE PREVALENCE) ===
    print("\n=== 8. MINOR #8 (ERR11156403 vs SKIN REPS) & MINOR #11 (SINGLE-SNP-PER-GENE ASE) ===")
    expr_mask = norm_c3.mean(axis=1) >= 10.0
    l403 = np.log2(norm_c3.loc[expr_mask, "ERR11156403"] + 1.0)
    gb_m_skin = garn_meta[(garn_meta["geno_empirical_chr2"] == "GB") & (garn_meta["tissue"] == "Skin") & (garn_meta["stage_resolved"] == "PM")]["run_accession"].tolist()
    corrs_403 = {}
    for acc in gb_m_skin:
        r_c = float(stats.pearsonr(l403, np.log2(norm_c3.loc[expr_mask, acc] + 1.0))[0])
        corrs_403[acc] = r_c
    # Also check correlation against ALL 35 other Garnacha runs to find closest match
    best_acc, best_r = "", -1.0
    for acc in garn_meta["run_accession"]:
        if acc == "ERR11156403":
            continue
        r_c = float(stats.pearsonr(l403, np.log2(norm_c3.loc[expr_mask, acc] + 1.0))[0])
        if r_c > best_r:
            best_r, best_acc = r_c, acc
    print(f"  ERR11156403 correlations with GB M Skin reps: { {k: round(v, 4) for k, v in corrs_403.items()} }")
    print(f"  Closest Garnacha run to ERR11156403: {best_acc} (r={best_r:.5f}) — NOT 0.9999 duplicate upload!" if best_r < 0.998 else f"  DUPLICATE UPLOAD DETECTED: {best_acc} (r={best_r:.5f})")

    # Minor #11: Single highest-depth INDEL-free (+-100bp) SNP per gene (ZERO read double-counting)
    s_i100 = snps4[snps4["indel_dist_bp"] >= 101].copy()
    s_i100["dp"] = s_i100["tt_rna_rem"] + s_i100["tt_rna_lost"]
    top1 = s_i100.sort_values("dp", ascending=False).drop_duplicates("gene_id")
    top1 = top1.merge(master[["gene_id", "TT_mean_c4", "ratio_c4"]], on="gene_id", how="inner")
    top1 = top1[(top1["TT_mean_c4"] >= 10.0) & (top1["dp"] >= 20)].copy()
    top1["f_rem"] = top1["tt_rna_rem"] / top1["dp"]
    top1["binom_p"] = [float(stats.binomtest(int(r), int(d), 0.5).pvalue) for r, d in zip(top1["tt_rna_rem"], top1["dp"])]
    top1["fdr"] = false_discovery_control(top1["binom_p"].to_numpy())
    n_sig_top1 = int(((top1["fdr"] < 0.05) & ((top1["f_rem"] - 0.5).abs() >= 0.10)).sum())
    t1_no = top1[top1["gene_id"] != "VIT_05s0136g00260"]
    print(f"  Single-highest-depth-SNP-per-gene (n={len(top1)}, ZERO fragment double-counting):")
    print(f"    Significant cis-ASE (FDR<0.05 & |f-0.5|>=0.10): {n_sig_top1}/{len(top1)} ({100*n_sig_top1/len(top1):.1f}%)")
    print(f"    Prediction: rho={stats.spearmanr(top1['f_rem'], top1['ratio_c4'])[0]:.4f}, r(excl VvCHS3)={stats.pearsonr(t1_no['f_rem'], t1_no['ratio_c4'])[0]:.4f}, med C_g={float((top1['ratio_c4']/top1['f_rem']).median()):.4f}")
    out["minor_checks"] = {
        "err403_vs_gb_m_skin": corrs_403, "err403_closest_run": best_acc, "err403_closest_r": best_r,
        "single_snp_n": int(len(top1)), "single_snp_sig_ase": n_sig_top1,
        "single_snp_rho": float(stats.spearmanr(top1["f_rem"], top1["ratio_c4"])[0]),
        "single_snp_r_excl_chs3": float(stats.pearsonr(t1_no["f_rem"], t1_no["ratio_c4"])[0]),
        "single_snp_med_C": float((top1["ratio_c4"] / top1["f_rem"]).median()),
    }

    (RES / "revision_reanalysis_summary.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[SAVED] {RES / 'revision_reanalysis_summary.json'}")


if __name__ == "__main__":
    main()
