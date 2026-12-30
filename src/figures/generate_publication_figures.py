"""Generate 5 Main Figures + 4 Supplemental Figures (300 DPI PNG + vector PDF)
for the two-species (Vitis + Populus) allelic dosage study.

100% relative-path portable (zero hardcoded local paths).
Publication typography & layout standards enforced across all 9 figures:
  1. Proper mathematical italics (`mathtext.default = 'it'`): all statistical/mathematical symbols
     (P, n, r, rho, beta, tau, Q, I^2, R^2, C_g, C_del, C_ins, f_rem, f_delt, f_nig, R_del, R_ins,
     k_nig, k_delt, a/b, b/a), species names (Vitis, Populus), gene symbols (VvCHS3, VvMYBA1, VvMYBA2),
     and genetic modifiers (cis, trans) rendered in proper italics with upright subscripts/units.
  2. Zero graph occlusion: legends and summary callouts moved outside the plotting area (above axes
     or in guaranteed open whitespace) so no text box, legend, or inset covers data points, ribbons,
     histograms, or vertical reference lines (Fig 1A/C, 3A/B/C, 4B, 5A/B/C, S1A/B, S2B, S3C, S4A/B).
  3. Dedicated side-by-side non-overlapping unclipped log2 vector subpanels in Fig 4B and Fig S4A
     (no floating insets covering hexbin clouds or binned median trajectories).
  4. Generous x-axis padding so leftmost/rightmost value labels never touch y-axis spines
     (Fig 1B, 2A, 2C, 4A, 4D, S1C, S1D, S3A, S3C, S3D).
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np
import pandas as pd
from scipy import stats

PROJ = Path(os.environ.get("PLANT_ALLELE_DOSAGE_DIR", str(Path(__file__).resolve().parents[2])))
RES = PROJ / "results"
C5_DIR = PROJ / "data" / "ceres_code5_populus_v1.0.0"
C6_DIR = PROJ / "data" / "ceres_code6_populus_phasing_v1.1.0"
FIG_DIR = Path(os.environ.get("PLANT_ALLELE_FIG_DIR", str(PROJ / "figures_genetics_v41")))
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "mathtext.fontset": "dejavusans",
    "mathtext.default": "it",
    "font.size": 8.8,
    "axes.titlesize": 9.3,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.7,
    "xtick.labelsize": 8.1,
    "ytick.labelsize": 8.1,
    "legend.fontsize": 7.3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.85,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.dpi": 300,
})

BLUE = "#0072B2"
VERM = "#D55E00"
TEAL = "#009E73"
MAUVE = "#CC79A7"
AMBER = "#E69F00"
SKY = "#56B4E9"
CHAR = "#222222"
GRAY = "#767676"
LGRAY = "#D8D8D8"


def panel_label(ax, letter: str, x: float = -0.17, y: float = 1.15):
    ax.text(
        x, y, letter, transform=ax.transAxes,
        fontsize=13.5, fontweight="bold", va="top", ha="left", color="#111111",
    )


def fmt_sci_tex(p: float, digits: int = 1) -> str:
    """Format a small P-value as clean mathtext e.g. 2.7 \\times 10^{-4}."""
    exp = int(np.floor(np.log10(abs(p))))
    mant = p / (10.0 ** exp)
    return rf"{mant:.{digits}f} \times 10^{{{exp}}}"


def save_fig(fig, name: str):
    fig.savefig(FIG_DIR / f"{name}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(FIG_DIR / f"{name}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  [SAVED] {name}.png + .pdf")


def main() -> None:
    summary_dir = PROJ / "data" / "summary_tables"
    def load_res_path(fname: str) -> Path:
        p = RES / fname
        return p if p.exists() else summary_dir / fname

    canon = json.loads(load_res_path("v33_canonical_stats.json").read_text(encoding="utf-8"))
    gv = canon["grapevine"]
    pop = canon["populus"]

    # Grapevine inputs
    g126 = pd.read_csv(RES / "tempranillo_126_hemizygous_master_annotated.csv")
    g56_raw = pd.read_csv(RES / "tempranillo_code4_nmask_indelfree100_gene_model.csv")
    g56 = g56_raw[
        (g56_raw["TT_mean_all"] >= 10.0)
        & (g56_raw["tt_ase_dp"] >= 20)
        & (g56_raw["f_rem_TT"] > 0.02)
        & (g56_raw["pooled_ratio_TB_TT"] > 0.02)
    ].copy().reset_index(drop=True)
    g_chr9 = pd.read_csv(RES / "chr9_wgs_and_rna_audit.csv")
    g_loh = pd.read_csv(RES / "garnacha_chr2_250kb_loh.csv")
    g_qc72 = pd.read_csv(RES / "sample_qc_and_garnacha_diagnostics.csv")
    g_ctx = pd.read_csv(RES / "tempranillo_code4_context6_official.csv")
    g_ctx["stage_paper"] = g_ctx["stage_official"].astype(str).replace({"M": "PM"})
    g_dos = pd.read_csv(RES / "tempranillo_gene_dosage_table.csv")
    g_c4_cnt = pd.read_csv(RES / "counts_diploid_norm_tempranillo36_code4_nmask.tsv.gz", sep="\t", index_col=0)
    t_meta_c4 = g_qc72[g_qc72["cultivar"] == "Tempranillo"].copy()
    t_meta_c4["resolved_geno"] = t_meta_c4["geno_from_fastq"].fillna(t_meta_c4["geno_from_title"]).astype(str)
    tt_runs_c4 = list(t_meta_c4[t_meta_c4["resolved_geno"] == "TT"]["run_accession"])
    tb_runs_c4 = list(t_meta_c4[t_meta_c4["resolved_geno"] == "TB"]["run_accession"])
    g_dos["TT_c4"] = g_c4_cnt[tt_runs_c4].mean(axis=1).reindex(g_dos["gene_id"]).to_numpy()
    g_dos["TB_c4"] = g_c4_cnt[tb_runs_c4].mean(axis=1).reindex(g_dos["gene_id"]).to_numpy()
    g_dos["ratio_c4"] = np.where(g_dos["TT_c4"] >= 10.0, g_dos["TB_c4"] / g_dos["TT_c4"], np.nan)

    # Populus inputs
    df_del = pd.read_csv(RES / "v3_populus_cn1_nmask_hap_matched.csv")
    df_ins = pd.read_csv(RES / "v3_populus_cn3_nmask_hap_matched.csv")
    ev_master = pd.read_csv(RES / "v3_populus_cnv_events_master_128.csv")
    pop_paired = pd.read_csv(RES / "v3_populus_paired_del_ins.csv")
    loto_df = pd.read_csv(RES / "v3_rna_wgs_loto_identity_300runs.csv")
    ploidy_df = pd.read_csv(C6_DIR / "aggregated" / "poplar100_wgs_ploidy.tsv", sep="\t")
    phs_qc = json.loads((C6_DIR / "aggregated" / "poplar_code6_phasing_qc.json").read_text(encoding="utf-8"))
    snp_gene_df = pd.read_csv(C5_DIR / "parent_qc" / "exonic_diag_snps_gene_summary.tsv.gz", sep="\t")
    e2_tree88 = pd.read_csv(load_res_path("v31_e2_per_tree_88diploids.csv"))
    tri_bins = pd.read_csv(load_res_path("v33_triploid_binned_curves.csv"))

    d_ge = df_del[(df_del["dp_all"] >= 100) & df_del["f_all"].between(0.05, 0.95) & (df_del["R_all"] > 0)].copy()
    d_ge["C_all"] = d_ge["R_all"] / d_ge["f_all"]
    d_pure = d_ge[(d_ge["var_ase_dp"] >= 10) & (d_ge["var_f_delt"] >= 0.90)].copy()
    d_uniq = d_pure.groupby("gene_id", as_index=False).agg(R_all=("R_all", "median"), f_all=("f_all", "first"), C_all=("C_all", "median"))

    i_ge = df_ins[(df_ins["dp_all"] >= 100) & df_ins["f_all"].between(0.05, 0.95) & (df_ins["R_all"] > 0)].copy()
    i_ge["pred_all"] = 2.0 - i_ge["f_all"]
    i_ge["C_all"] = i_ge["R_all"] / i_ge["pred_all"]
    i_al = i_ge[(i_ge["var_ase_dp"] >= 20) & i_ge["var_f_delt"].between(0.02, 0.98)].copy()
    i_al["pred_f_ins"] = i_al["f_all"] / (2.0 - i_al["f_all"])
    i_uniq = i_ge.groupby("gene_id", as_index=False).agg(R_all=("R_all", "median"), pred_all=("pred_all", "first"), f_all=("f_all", "first"), C_all=("C_all", "median"))

    # =========================================================================
    # FIGURE 1: Grapevine Somatic Hemizygous Dosage Landscape & Heterozygosity
    # =========================================================================
    fig = plt.figure(figsize=(8.8, 7.3))
    gs = gridspec.GridSpec(2, 2, hspace=0.52, wspace=0.33)

    ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "A", y=1.22)
    g_c2 = g126[g126["chr"].astype(str) == "2"]
    g_c5 = g126[g126["chr"].astype(str) == "5"]
    ctrl_sub = g_dos[(g_dos["cn_class"] == "WGS_confirmed_diploid_ctrl") & (g_dos["TT_c4"] >= 10.0)]
    ax.scatter(ctrl_sub["TB_TT_wgs_norm_ratio"], ctrl_sub["ratio_c4"].clip(upper=1.55), s=10, alpha=0.25, color=GRAY, label=f"Diploid ctrl ($n$={len(ctrl_sub)})", zorder=1)
    ax.scatter(g_c2["TB_TT_wgs_norm_ratio"], g_c2["ratio_c4"].clip(upper=1.55), s=22, alpha=0.84, color=BLUE, label=f"Chr2 hemi ($n$={len(g_c2)})", edgecolors="white", linewidths=0.3, zorder=3)
    ax.scatter(g_c5["TB_TT_wgs_norm_ratio"], g_c5["ratio_c4"].clip(upper=1.55), s=22, alpha=0.84, color=VERM, label=f"Chr5 hemi ($n$={len(g_c5)})", edgecolors="white", linewidths=0.3, zorder=3)
    ax.axvline(0.50, ls="--", lw=0.9, color=CHAR, alpha=0.55, zorder=2)
    ax.axhline(0.50, ls="--", lw=0.9, color=CHAR, alpha=0.55, zorder=2)
    ax.axhline(1.00, ls=":", lw=0.9, color=GRAY, zorder=2)
    ax.set_xlim(0.28, 1.28); ax.set_ylim(-0.04, 1.63)
    ax.set_xlabel("Normalized WGS depth ratio (TB / TT)")
    ax.set_ylabel("N-masked RNA ratio (TB / TT)")
    ax.set_title("DNA copy number and RNA output (Chr2 & Chr5)", pad=22)
    ax.legend(
        frameon=False, loc="lower center", bbox_to_anchor=(0.48, 1.005),
        ncol=3, fontsize=6.7, columnspacing=0.65, handletextpad=0.25, borderaxespad=0.2,
    )

    ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "B", y=1.22)
    x_pos = np.arange(len(g_ctx))
    colors_ctx = [SKY, BLUE, "#004477", AMBER, VERM, "#883300"]
    for i, row in g_ctx.iterrows():
        y = row["hemi_median_code4_nmask"]
        ax.errorbar(i, y, yerr=[[y - row["hemi_ci95_lo"]], [row["hemi_ci95_hi"] - y]], fmt="o", ms=6.8, color=colors_ctx[i], capsize=3.5, elinewidth=1.5, zorder=3)
        ax.text(i, row["hemi_ci95_hi"] + 0.013, f"{y:.3f}\n($n$={int(row['n_hemi_expr20'])})", ha="center", va="bottom", fontsize=7.0, color=CHAR)
    ax.axhline(0.50, ls="--", lw=1.0, color=CHAR, label="Proportional (0.50)")
    ax.set_xticks(x_pos); ax.set_xticklabels([f"{r['tissue']}\n{r['stage_paper']}" for _, r in g_ctx.iterrows()], fontsize=7.9)
    ax.set_xlim(-0.68, 5.65)
    ax.set_ylim(0.38, 0.675)
    ax.set_ylabel("Median hemizygous TB / TT (95% CI)")
    ax.set_title("Hemizygous ratios across tissues and stages", pad=22)
    ax.legend(frameon=False, loc="lower right", fontsize=7.3)

    ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "C", y=1.20)
    bins = np.linspace(0.0, 1.5, 31)
    ax.hist(ctrl_sub["ratio_c4"].dropna().clip(0, 1.5), bins=bins, density=True, alpha=0.35, color=GRAY, label=f"Diploid ctrl (med={gv['code4_ctrl_med']:.3f})")
    ax.hist(g126["ratio_c4"].clip(0, 1.5), bins=bins, density=True, alpha=0.65, color=BLUE, edgecolor="white", linewidth=0.4, label=f"Hemizygous ($n$=126, med={gv['code4_hemi_med']:.3f})")
    ax.axvline(0.50, ls="--", lw=1.0, color=CHAR); ax.axvline(1.00, ls=":", lw=0.9, color=GRAY)
    ax.annotate("Sub-proportional\n(<0.30)", xy=(0.20, 0.60), xytext=(-0.03, 2.75), fontsize=7.1, color=VERM, arrowprops=dict(arrowstyle="->", color=VERM, lw=0.85))
    ax.annotate("Apparent buffering\n(>0.70)", xy=(0.79, 0.90), xytext=(1.07, 2.75), fontsize=7.1, color=BLUE, arrowprops=dict(arrowstyle="->", color=BLUE, lw=0.85))
    ax.set_xlim(-0.06, 1.62)
    ax.set_ylim(0, 6.45)
    ax.set_xlabel("RNA expression ratio (TB / TT)"); ax.set_ylabel("Probability density")
    ax.set_title("Broad dispersion around 0.50", pad=22)
    ax.legend(
        frameon=False, loc="lower center", bbox_to_anchor=(0.48, 1.005),
        ncol=2, fontsize=6.7, columnspacing=0.8, handletextpad=0.35, borderaxespad=0.2,
    )

    # Panel D: UNCLIPPED real values (VIT_02s0087g00580 at 0.7075)
    ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "D", y=1.20)
    g_h = g126[g126["gene_id"] != "VIT_05s0136g00260"].dropna(subset=["wgs_tt_het_per_kb", "dev_from_05"]).copy()
    rho_h, p_h = stats.spearmanr(g_h["wgs_tt_het_per_kb"], g_h["dev_from_05"])
    ax.scatter(g_h["wgs_tt_het_per_kb"], g_h["dev_from_05"], s=24, alpha=0.76, color=TEAL, edgecolors="white", linewidths=0.3)
    sl, ic, _, _, _ = stats.linregress(g_h["wgs_tt_het_per_kb"], g_h["dev_from_05"])
    xx = np.linspace(0, g_h["wgs_tt_het_per_kb"].max(), 100)
    ax.plot(xx, ic + sl * xx, color=CHAR, lw=1.4)
    hc = gv["het_controls"]
    ax.text(0.97, 0.96,
            f"$n$ = {len(g_h)} hemizygous genes\n"
            f"$\\rho$ = {rho_h:.3f} ($P$ = {p_h:.4f})\n"
            f"Rank reg. $\\beta$ = {hc['rank_reg_beta_het']:.3f} ($P = {fmt_sci_tex(hc['rank_reg_p_het'])}$)\n"
            f"DNA ctrl $\\rho$ = {hc['dna_neg_rho']:.3f} ($P$ = {hc['dna_neg_p']:.2f})",
            transform=ax.transAxes, ha="right", va="top", fontsize=7.2,
            bbox=dict(boxstyle="round,pad=0.28", facecolor="#F8F9FA", edgecolor=LGRAY))
    ax.set_xlim(-1.0, 23.2)
    ax.set_ylim(-0.02, 0.77)
    ax.set_xlabel("TT WGS het SNP density (gene ± 2 kb, /kb)")
    ax.set_ylabel("Deviation from 0.50  (|TB / TT − 0.50|)")
    ax.set_title("Heterozygosity density vs. dosage dispersion", pad=22)
    save_fig(fig, "Figure_1_Grapevine_Dosage_Landscape")

    # =========================================================================
    # FIGURE 2: Grapevine cis-ASE Mechanism, York (2004) EIV & Heterogeneity
    # =========================================================================
    fig = plt.figure(figsize=(8.8, 7.1))
    gs = gridspec.GridSpec(2, 2, hspace=0.45, wspace=0.33)

    ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "A", y=1.13)
    ba = gv["bias_audit"]
    cats = ["Std ref\nTT dip", "Std ref\nTB dip", "N-mask\nTT dip", "N-mask\n±100 bp"]
    vals_b = [
        ba["CODE3_Standard_Ref (all)"]["tt_ref_med"],
        ba["CODE3_Standard_Ref (all)"]["tb_ref_med"],
        ba["CODE4_Nmask_Ref (all)"]["tt_ref_med"],
        ba["CODE4_Nmask_Ref (INDEL-free +-100bp)"]["tt_ref_med"],
    ]
    for i, (v, c) in enumerate(zip(vals_b, [VERM, VERM, BLUE, TEAL])):
        ax.scatter(i, v, s=85, color=c, zorder=4, edgecolors="white", linewidths=0.8)
        ax.vlines(i, 0.50, v, color=c, lw=2.2, alpha=0.68)
        ax.text(i, v + 0.0042, f"{v:.4f}", ha="center", va="bottom", fontsize=7.9, fontweight="bold", color=c)
    ax.axhline(0.50, ls="--", lw=1.0, color=CHAR, label="Unbiased 0.500")
    ax.set_xticks(range(4)); ax.set_xticklabels(cats, fontsize=8.0)
    ax.set_xlim(-0.58, 3.58)
    ax.set_ylim(0.485, 0.556)
    ax.set_ylabel("Median reference allele fraction")
    ax.set_title("Reduction of mapping bias by N-masking")
    ax.legend(frameon=False, loc="upper right", fontsize=7.4)

    ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "B", y=1.13)
    g56_clean = g56[~g56["gene_id"].isin(["VIT_05s0136g00260", "VIT_02s0033g00870"])]
    g56_chs3 = g56[g56["gene_id"] == "VIT_05s0136g00260"]
    g56_00870 = g56[g56["gene_id"] == "VIT_02s0033g00870"]
    eiv = gv["eiv_york_simex"]
    ax.plot([0, 1.02], [0, 1.02], ls="--", lw=1.1, color=CHAR, label="Identity (1:1)")
    # Exact weighted York et al. (2004) intercept & slope on the 54 clean phased genes
    eiv54_df = pd.read_csv(RES / "v31_vitis_eiv54_inputs.csv")
    _x = eiv54_df["f_rem_TT"].to_numpy(dtype=float)
    _y = eiv54_df["pooled_ratio_TB_TT"].to_numpy(dtype=float)
    _wx = 1.0 / np.maximum(eiv54_df["vx_pooled"].to_numpy(dtype=float), 1e-10)
    _wy = 1.0 / np.maximum(eiv54_df["vy_rep_mean"].to_numpy(dtype=float), 1e-10)
    _b = float(stats.linregress(_x, _y).slope)
    for _ in range(100):
        _W = (_wx * _wy) / (_wx + (_b ** 2) * _wy)
        _xb = float(np.sum(_W * _x) / np.sum(_W))
        _yb = float(np.sum(_W * _y) / np.sum(_W))
        _U, _V = _x - _xb, _y - _yb
        _beta = _W * (_U / _wy + _b * _V / _wx)
        _b_new = float(np.sum(_W * _beta * _V) / np.sum(_W * _beta * _U))
        if abs(_b_new - _b) < 1e-11:
            _b = _b_new
            break
        _b = _b_new
    _W = (_wx * _wy) / (_wx + (_b ** 2) * _wy)
    _a = float(np.sum(_W * _y) / np.sum(_W) - _b * (np.sum(_W * _x) / np.sum(_W)))
    assert abs(_a - 0.005752) < 1e-4, f"Unexpected York intercept: {_a:.6f}"
    print(f"  [Fig 2B] York weighted fit (n=54): a={_a:.6f}, b={_b:.6f}")
    xline = np.linspace(0.05, 0.96, 50)
    y_york = _a + _b * xline
    ax.plot(xline, y_york, ls="-", lw=1.6, color=TEAL, alpha=0.9, label=f"York EIV ({_b:.3f} ± {eiv['pooled_york_se']:.3f})")
    ax.axhline(0.50, ls=":", lw=0.9, color=GRAY)
    ax.scatter(g56_clean["f_rem_TT"], g56_clean["pooled_ratio_TB_TT"], s=34, alpha=0.86, color=BLUE, edgecolors="white", linewidths=0.4, label=f"Clean phased ($n$={len(g56_clean)})", zorder=3)
    ax.scatter(g56_chs3["f_rem_TT"], g56_chs3["pooled_ratio_TB_TT"], s=65, marker="D", color=VERM, edgecolors="black", linewidths=0.6, label=r"$\mathit{VvCHS3}$ ($\mathit{trans}$)", zorder=5)
    ax.scatter(g56_00870["f_rem_TT"], g56_00870["pooled_ratio_TB_TT"], s=65, marker="^", color=AMBER, edgecolors="black", linewidths=0.6, label="02s0033g00870", zorder=5)
    r_chs = g56_chs3.iloc[0]
    ax.annotate(r"$\mathbfit{VvCHS3}$", xy=(r_chs["f_rem_TT"], r_chs["pooled_ratio_TB_TT"]), xytext=(0.23, 0.08),
                fontsize=7.6, fontweight="bold", color=VERM, arrowprops=dict(arrowstyle="->", color=VERM, lw=0.85))
    r_870 = g56_00870.iloc[0]
    ax.annotate("02s0033g00870\n(48.8% TB purity)", xy=(r_870["f_rem_TT"], r_870["pooled_ratio_TB_TT"]), xytext=(0.04, 0.58),
                fontsize=7.1, color="#995800", arrowprops=dict(arrowstyle="->", color="#995800", lw=0.85))
    ax.text(0.03, 0.96,
            f"All $n$=56: $\\rho$ = {gv['g56_rho']:.3f}\n"
            f"Clean $n$=54: $r$ = {gv['g54_r']:.3f}, $C_g$ = {gv['g54_med_C']:.3f}\n"
            f"York = {eiv['pooled_york_slope']:.3f} (SIMEX {eiv['pooled_simex_quad_slope']:.3f})",
            transform=ax.transAxes, ha="left", va="top", fontsize=7.2,
            bbox=dict(boxstyle="round,pad=0.26", facecolor="#F8F9FA", edgecolor=LGRAY))
    ax.set_xlim(-0.03, 1.04); ax.set_ylim(-0.04, 1.06)
    ax.set_xlabel(r"Pre-deletion retained fraction in TT ($f_{\mathrm{rem}}$)")
    ax.set_ylabel("Post-deletion RNA ratio (TB / TT)")
    ax.set_title("Prediction of hemizygous output from ASE")
    ax.legend(frameon=False, loc="lower right", fontsize=6.7)

    ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "C", y=1.13)
    ct_fs = gv["cross_flesh_to_skin_excl00870"]
    ct_sf = gv["cross_skin_to_flesh_excl00870"]
    bnames = [("minor<0.40", "Minor\n(<0.40)"), ("bal_0.40_0.60", "Balanced\n(0.40–0.60)"), ("major>0.60", "Major\n(>0.60)")]
    for i, ((bk, lbl), col) in enumerate(zip(bnames, [VERM, BLUE, TEAL])):
        bi = ct_fs["bins"][bk]; m = bi["med"]; lo, hi = bi["ci95"]
        ax.errorbar(i - 0.13, m, yerr=[[m - lo], [hi - m]], fmt="o", ms=7.2, color=BLUE, capsize=4, elinewidth=1.6, zorder=4, label="Flesh → Skin ($n$=52)" if i == 0 else None)
        ax.text(i - 0.13, hi + 0.025, f"{m:.2f}", ha="center", va="bottom", fontsize=7.4, color=BLUE, fontweight="bold")
        bi2 = ct_sf["bins"][bk]; m2 = bi2["med"]; lo2, hi2 = bi2["ci95"]
        ax.errorbar(i + 0.13, m2, yerr=[[m2 - lo2], [hi2 - m2]], fmt="s", ms=6.6, color=VERM, capsize=4, elinewidth=1.5, zorder=4, label="Skin → Flesh ($n$=52)" if i == 0 else None)
        ax.text(i + 0.13, lo2 - 0.030, f"{m2:.2f}", ha="center", va="top", fontsize=7.4, color=VERM, fontweight="bold")
    ax.axhline(1.00, ls="--", lw=1.0, color=CHAR)
    ax.axhspan(0.95, 1.05, color=TEAL, alpha=0.10, label="±5% TOST band")
    ax.text(0.03, 0.04,
            f"F→S: $\\rho$={ct_fs['rho']:+.3f} ($P$={ct_fs['p']:.2f}), York {eiv['cross_Flesh_to_Skin']['york']:.3f}\n"
            f"S→F: $\\rho$={ct_sf['rho']:+.3f} ($P$={ct_sf['p']:.3f}), York {eiv['cross_Skin_to_Flesh']['york']:.3f}",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=7.1,
            bbox=dict(boxstyle="round,pad=0.26", facecolor="#F8F9FA", edgecolor=LGRAY))
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels([l for _, l in bnames], fontsize=8.0)
    ax.set_xlim(-0.55, 2.55)
    ax.set_ylim(0.48, 1.65)
    ax.set_ylabel(r"Allele-corrected ratio  $C_g = (\mathrm{TB}/\mathrm{TT}) / f_{\mathrm{rem}}$")
    ax.set_title(r"Bidirectional cross-tissue $\mathbfit{C}_{\mathbfit{g}}$ across $\mathbfit{f}_{\mathbf{rem}}$ bins")
    ax.legend(frameon=False, loc="upper right", fontsize=7.1)

    ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "D", y=1.13)
    g54_s = g56_clean.sort_values("cis_comp_C").reset_index(drop=True)
    l2c = np.log2(g54_s["cis_comp_C"].to_numpy())
    fdr_sig = {x["gene_id"] for x in gv["heterogeneity"]["notable_outliers"] if x["fdr"] < 0.05}
    pt_cols = [VERM if (gid in fdr_sig and c < 1) else (TEAL if (gid in fdr_sig and c > 1) else BLUE)
               for gid, c in zip(g54_s["gene_id"], g54_s["cis_comp_C"])]
    ax.axhline(0.0, ls="--", lw=1.0, color=CHAR)
    ax.axhspan(np.log2(0.95), np.log2(1.05), color=TEAL, alpha=0.10)
    ax.scatter(np.arange(len(g54_s)), l2c, c=pt_cols, s=26, zorder=3, edgecolors="white", linewidths=0.3)
    for gid, lbl, xyt in [
        ("VIT_05s0124g00450", "05s0124g00450\n($C_g$=0.66)", (7, -0.68)),
        ("VIT_05s0136g00140", "05s0136g00140\n($C_g$=1.36)", (32, 0.28)),
    ]:
        hit = g54_s[g54_s["gene_id"] == gid]
        if len(hit):
            ax.annotate(lbl, xy=(hit.index[0], np.log2(hit.iloc[0]["cis_comp_C"])), xytext=xyt, fontsize=7.2, color=CHAR,
                        arrowprops=dict(arrowstyle="->", lw=0.8, color=CHAR))
    ax.text(0.03, 0.96,
            f"Cochran $Q$ = {gv['heterogeneity']['cochran_Q']:.1f}\n"
            f"$P = {fmt_sci_tex(gv['heterogeneity']['p_Q'])}$, $I^2$ = {gv['heterogeneity']['I2_pct']:.1f}%\n"
            f"$\\tau$ = {gv['heterogeneity']['tau_log2']:.3f} $\\log_2$\n"
            f"Excl.: $\\mathit{{VvCHS3}}$ (0.055),\n  02s0033g00870 (4.15)",
            transform=ax.transAxes, ha="left", va="top", fontsize=6.9,
            bbox=dict(boxstyle="round,pad=0.24", facecolor="#F8F9FA", edgecolor=LGRAY))
    ax.set_xlim(-2.5, 55.5)
    ax.set_xlabel(r"Ranked hemizygous genes (clean $n$ = 54)")
    ax.set_ylabel(r"$\log_2$ allele-corrected ratio ($\log_2 C_g$)")
    ax.set_title(r"Residual heterogeneity around $\mathbfit{C}_{\mathbfit{g}}$ = 1.00")
    ax.set_ylim(-0.78, 0.74)
    save_fig(fig, "Figure_2_Grapevine_Cis_ASE_Mechanism")

    # =========================================================================
    # FIGURE 3: Garnacha Diploid Trans-Control & Chr2 LOH Architecture
    # =========================================================================
    fig = plt.figure(figsize=(8.9, 7.5))
    gs = gridspec.GridSpec(2, 2, hspace=0.56, wspace=0.33)

    ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "A", y=1.25)
    g_garn = g_qc72[g_qc72["cultivar"] == "Garnacha"].copy()
    g_garn["resolved_geno"] = g_garn["geno_from_fastq"].fillna(g_garn["geno_from_title"]).astype(str)
    is_inv = g_garn["geno_from_title"].astype(str) != g_garn["resolved_geno"].astype(str)
    for cv, col, mk, lbl in [("GT", BLUE, "o", "Garnacha Tinta (GT)"), ("GB", VERM, "s", "Garnacha Blanca (GB)")]:
        s = g_garn[g_garn["resolved_geno"] == cv]
        ax.scatter(s["het_rate_chr2_14_15.0Mb"], s["log2_MYBA1"], s=36, alpha=0.86, color=col, marker=mk, edgecolors="white", linewidths=0.4, label=lbl, zorder=3)
    s_inv = g_garn[is_inv]
    if len(s_inv):
        ax.scatter(s_inv["het_rate_chr2_14_15.0Mb"], s_inv["log2_MYBA1"], s=95, facecolors="none", edgecolors="black", linewidths=1.1, label=f"{len(s_inv)} inverted ENA titles", zorder=4)
    ax.axvline(0.135, ls="--", lw=1.0, color=GRAY, zorder=2)
    ax.set_xlim(0.035, 0.325)
    ax.set_ylim(-0.75, 11.45)
    ax.set_xlabel("Chr2 14.0–15.0 Mb RNA het rate")
    ax.set_ylabel(r"$\mathit{VvMYBA1}$ expression ($\log_2$)")
    ax.set_title(r"Genetic resolution of Garnacha samples ($\mathbfit{n}$ = 36)", pad=28)
    ax.legend(
        frameon=False, loc="lower center", bbox_to_anchor=(0.48, 1.005),
        ncol=2, fontsize=6.9, columnspacing=0.85, handletextpad=0.35, borderaxespad=0.2,
    )

    # Panel B: Explicit np.nan line break + legend ABOVE axes (zero overlap with LOH or gap)
    ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "B", y=1.25)
    loh_sub = g_loh[(g_loh["start_mb"] >= 13.0) & (g_loh["end_mb"] <= 17.0)].sort_values("start_mb").reset_index(drop=True)
    mids = 0.5 * (loh_sub["start_mb"] + loh_sub["end_mb"]).to_numpy()
    has_data = ((loh_sub["gt_cov"] > 0) & (loh_sub["gb_cov"] > 0)).to_numpy()
    gt_y = np.where(has_data, loh_sub["gt_het_rate"].to_numpy(), np.nan)
    gb_y = np.where(has_data, loh_sub["gb_het_rate"].to_numpy(), np.nan)
    for _, r in loh_sub[~has_data].iterrows():
        ax.axvspan(r["start_mb"], r["end_mb"], facecolor="#EEEEEE", hatch="///", edgecolor="#BBBBBB", lw=0.5, zorder=1)
    ax.axvspan(14.25, 14.75, facecolor=VERM, alpha=0.14, label="Confirmed LOH (14.25–14.75 Mb)")
    ax.plot(mids, gt_y, "o-", ms=5.0, lw=1.6, color=BLUE, label="Garnacha Tinta (GT)", zorder=3)
    ax.plot(mids, gb_y, "s-", ms=5.0, lw=1.6, color=VERM, label="Garnacha Blanca (GB)", zorder=3)
    ax.axvline(14.18, ls=":", lw=1.1, color=TEAL, zorder=2)
    ax.text(14.07, 1.02, r"$\mathbfit{VvMYBA2}$", ha="right", va="top", fontsize=7.4, color=TEAL)
    ax.text(15.00, 0.52, "No SNPs\n(gap)", ha="center", va="center", fontsize=6.9, color="#444444",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#CCCCCC", alpha=0.95))
    ax.set_xlim(13.0, 17.0); ax.set_ylim(-0.06, 1.12)
    ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Chromosome 2 coordinate (Mb)"); ax.set_ylabel("Mean het SNP rate (250-kb bins)")
    ax.set_title("Localized Chr2 LOH window in Garnacha Blanca", pad=28)
    ax.legend(
        frameon=False, loc="lower center", bbox_to_anchor=(0.48, 1.005),
        ncol=2, fontsize=6.7, columnspacing=0.8, handletextpad=0.35, borderaxespad=0.2,
    )

    # Panel C: Legend ABOVE axes so x=0 vertical dashed line & gray band are 100% unobstructed
    ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "C", y=1.25)
    chr5_m = g126[(g126["chr"].astype(str) == "5") & g126["f_rem_TT"].notna() & g126["garn_GB_GT_clean"].notna()].copy()
    l2_gb = np.log2(chr5_m["garn_GB_GT_clean"].clip(lower=1e-3))
    l2_c = np.log2(chr5_m["cis_comp_C"].clip(lower=1e-3))
    is_chs = chr5_m["gene_id"] == "VIT_05s0136g00260"
    ax.axvspan(-1.0, 1.0, facecolor=LGRAY, alpha=0.35, label=r"Garnacha band ($|\log_2$ GB/GT| ≤ 1)")
    ax.axhline(0.0, ls="--", lw=0.8, color=GRAY); ax.axvline(0.0, ls="--", lw=0.8, color=GRAY)
    ax.scatter(l2_gb[~is_chs], l2_c[~is_chs], s=32, color=BLUE, alpha=0.84, edgecolors="white", linewidths=0.4, label=f"Other Chr5 phased ($n$={(~is_chs).sum()})", zorder=3)
    ax.scatter(l2_gb[is_chs], l2_c[is_chs], s=76, marker="D", color=VERM, edgecolors="black", linewidths=0.7, label=r"$\mathit{VvCHS3}$ (sole $\mathit{trans}$ outlier)", zorder=5)
    if is_chs.any():
        gb_chs = float(chr5_m.loc[is_chs, "garn_GB_GT_clean"].iloc[0])
        cg_chs = float(gv["vvchs3_exact_audit"]["pooled_all6_C_g_strict100"])
        ax.annotate(f"$\\mathbfit{{VvCHS3}}$\n(GB/GT={gb_chs:.3f},\n$\\mathbfit{{C}}_{{\\mathbfit{{g}}}}$={cg_chs:.3f})",
                    xy=(float(l2_gb[is_chs].iloc[0]), float(l2_c[is_chs].iloc[0])),
                    xytext=(-4.6, -2.1), fontsize=7.4, fontweight="bold", color=VERM,
                    arrowprops=dict(arrowstyle="->", color=VERM, lw=0.9))
    ax.set_xlim(-5.6, 1.35); ax.set_ylim(-4.65, 0.75)
    ax.set_xlabel(r"Garnacha (non-LOH Chr5)  $\log_2(\mathrm{GB}/\mathrm{GT})$ (pooled)")
    ax.set_ylabel(r"Tempranillo  $\log_2(C_g)$ (pooled)")
    ax.set_title(r"Garnacha Chr5 $\mathbfit{trans}$ screen across 45 genes", pad=28)
    ax.legend(
        frameon=False, loc="lower center", bbox_to_anchor=(0.48, 1.005),
        ncol=2, fontsize=6.6, columnspacing=0.75, handletextpad=0.35, borderaxespad=0.2,
    )

    ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "D", y=1.25)
    chs_df = pd.DataFrame(gv["chs3_stages"])
    skin_c = chs_df[chs_df["tissue"] == "Skin"].set_index("stage").loc[["PV", "V", "PM"]]
    x = np.arange(3); w = 0.19
    ax.bar(x - 1.5*w, np.log10(skin_c["TT"] + 1), w, color=BLUE, label="TT")
    ax.bar(x - 0.5*w, np.log10(skin_c["TB"] + 1), w, color=SKY, label="TB")
    ax.bar(x + 0.5*w, np.log10(skin_c["GT"] + 1), w, color=VERM, label="GT")
    ax.bar(x + 1.5*w, np.log10(skin_c["GB"] + 1), w, color=AMBER, label="GB")
    for i, st in enumerate(["PV", "V", "PM"]):
        r = skin_c.loc[st]
        ax.text(i - w, np.log10(r["TT"] + 1) + 0.10, f"TB/TT\n{r['TB_TT']:.3f}", ha="center", va="bottom", fontsize=7.0, color=BLUE)
        ax.text(i + w, np.log10(r["GT"] + 1) + 0.10, f"GB/GT\n{r['GB_GT']:.3f}", ha="center", va="bottom", fontsize=7.0, color=VERM)
    ax.set_xticks(x); ax.set_xticklabels(["Pre-veraison\n(PV)", "Veraison\n(V)", "Pre-maturity\n(PM)"], fontsize=8.0)
    ax.set_xlim(-0.58, 2.58)
    ax.set_ylim(0, 6.25)
    ax.set_ylabel(r"$\mathit{VvCHS3}$ counts  $\log_{10}(\mathrm{counts} + 1)$")
    ax.set_title(r"Developmental $\mathbfit{VvCHS3}$ collapse in berry skin", pad=28)
    ax.legend(
        frameon=False, loc="lower center", bbox_to_anchor=(0.50, 1.015),
        ncol=4, fontsize=7.3, columnspacing=1.0, handletextpad=0.35, borderaxespad=0.2,
    )
    save_fig(fig, "Figure_3_Garnacha_Trans_Control")

    # =========================================================================
    # FIGURE 4: Populus Screening Sensitivity, Clean CN=1 & 4-Haplotype Matching
    # =========================================================================
    fig = plt.figure(figsize=(9.5, 7.4))
    gs = gridspec.GridSpec(2, 2, hspace=0.52, wspace=0.33, width_ratios=[1.0, 1.18])

    ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "A", y=1.28)
    cp = pop["cohort_progression"]
    tiers = [
        ("1_v20_unscreened_100trees", "Unscreened\n(100 trees)"),
        ("2_2n_SO598_pre_swap_CODE5ev", "Excl. 3n +\nGWR90 (88)"),
        ("3_v30_swap_cleaned_CODE5ev", "Excl. 2n\nswaps (256)"),
        ("4_v30_PRIMARY_CODE6_nmask_ev", "Primary\nN-mask 2n"),
    ]
    xt = np.arange(4)
    c1_y = [cp[k]["cn1_all_med_C"] for k, _ in tiers]
    c1_lo = [c1_y[i] - cp[k]["cn1_all_med_C_cluster_ci95"][0] for i, (k, _) in enumerate(tiers)]
    c1_hi = [cp[k]["cn1_all_med_C_cluster_ci95"][1] - c1_y[i] for i, (k, _) in enumerate(tiers)]
    c3_y = [cp[k]["cn3_med_C"] for k, _ in tiers]
    c3_lo = [c3_y[i] - cp[k]["cn3_med_C_cluster_ci95"][0] for i, (k, _) in enumerate(tiers)]
    c3_hi = [cp[k]["cn3_med_C_cluster_ci95"][1] - c3_y[i] for i, (k, _) in enumerate(tiers)]
    ax.axhline(1.00, ls="--", lw=1.0, color=CHAR)
    ax.axhspan(0.95, 1.05, color=TEAL, alpha=0.08, label="±5% band")
    ax.errorbar(xt - 0.08, c1_y, yerr=[c1_lo, c1_hi], fmt="o-", ms=6.6, lw=1.7, color=BLUE, capsize=3.5, label=r"CN=1 ($C_{\mathrm{del}}$)", zorder=4)
    ax.errorbar(xt + 0.08, c3_y, yerr=[c3_lo, c3_hi], fmt="s-", ms=6.6, lw=1.7, color=VERM, capsize=3.5, label=r"CN=3 ($C_{\mathrm{ins}}$)", zorder=4)
    for i in range(4):
        ax.text(xt[i] - 0.08, c1_y[i] + c1_hi[i] + 0.008, f"{c1_y[i]:.3f}", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color=BLUE)
        ax.text(xt[i] + 0.08, c3_y[i] - c3_lo[i] - 0.009, f"{c3_y[i]:.3f}", ha="center", va="top", fontsize=7.4, fontweight="bold", color=VERM)
    ax.set_xticks(xt); ax.set_xticklabels([l for _, l in tiers], fontsize=7.5)
    ax.set_xlim(-0.62, 3.55)
    ax.set_ylim(0.90, 1.165)
    ax.set_ylabel(r"Median $C$ (tree-cluster 95% CI)")
    ax.set_title("Pre- vs. post-screening sensitivity (ploidy & swaps)", pad=34)
    ax.legend(
        frameon=False, loc="lower center", bbox_to_anchor=(0.50, 1.015),
        ncol=3, fontsize=7.0, columnspacing=0.8, handletextpad=0.35, borderaxespad=0.2,
    )

    # Panel B: Non-overlapping side-by-side Hexbin (left) + Unclipped log2 vector panel (right)
    gs_4b = gs[0, 1].subgridspec(1, 2, width_ratios=[1.48, 0.85], wspace=0.40)
    ax_4b_hdr = fig.add_subplot(gs[0, 1], frameon=False)
    ax_4b_hdr.set_xticks([]); ax_4b_hdr.set_yticks([])
    panel_label(ax_4b_hdr, "B", x=-0.14, y=1.28)
    cn1_u = pop["primary_A1_A2"]["cn1_events"]["pure_uniq"]
    clip_a = pop["figure_clipping_audit"]
    ax_4b_hdr.set_title("2n-sibling prediction of CN=1 expression", pad=34)
    ax_4b_hdr.text(
        0.50, 1.095,
        f"$n$ = {cn1_u['n']:,} genes (83 ev, 52 trees); $\\rho$ = {cn1_u['rho']:.3f}, med $C_{{\\mathrm{{del}}}}$ = {cn1_u['med_C']:.4f}; >1.35: {clip_a['cn1_n_gt_135']} (max {clip_a['cn1_max_R']:.1f})",
        transform=ax_4b_hdr.transAxes, ha="center", va="bottom", fontsize=6.9, color=CHAR,
    )

    ax = fig.add_subplot(gs_4b[0, 0])
    ax.hexbin(d_uniq["f_all"], d_uniq["R_all"].clip(0, 1.35), gridsize=30, cmap="Blues", mincnt=1, bins="log")
    edges = np.linspace(0.10, 0.90, 17)
    bx_m, by_m = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (d_uniq["f_all"] >= a) & (d_uniq["f_all"] < b)
        if m.sum() >= 15:
            bx_m.append(0.5 * (a + b)); by_m.append(float(d_uniq.loc[m, "R_all"].median()))
    ax.plot(bx_m, by_m, "o-", color=VERM, ms=4.2, lw=1.7, label="Binned median", zorder=5)
    ax.plot([0.05, 0.95], [0.05, 0.95], ls="--", lw=1.1, color=CHAR, label="1:1 identity")
    ax.axhline(0.50, ls=":", lw=0.9, color=GRAY)
    ax.set_xlim(0.04, 0.96); ax.set_ylim(0.0, 1.38)
    ax.set_xlabel(r"2n-sibling maternal fraction ($f_{\mathrm{delt}}$)")
    ax.set_ylabel(r"CN=1 RNA ratio ($R_{\mathrm{del}}$)")
    ax.legend(
        frameon=False, loc="lower center", bbox_to_anchor=(0.50, 0.99),
        ncol=2, fontsize=6.7, columnspacing=0.75, handletextpad=0.35, borderaxespad=0.1,
    )

    ax_in = fig.add_subplot(gs_4b[0, 1])
    l2f = np.log2(d_uniq["f_all"].to_numpy())
    l2r = np.log2(d_uniq["R_all"].to_numpy())
    ax_in.scatter(l2f, l2r, s=1.8, alpha=0.24, color=BLUE, linewidths=0, marker="o", zorder=2)
    ax_in.plot([l2f.min(), 0.0], [l2f.min(), 0.0], ls="--", lw=1.0, color=VERM, zorder=3)
    ax_in.set_xlim(float(l2f.min()) - 0.15, 0.12)
    ax_in.set_ylim(float(l2r.min()) - 0.35, float(l2r.max()) + 0.35)
    ax_in.set_title(r"Unclipped $\log_2$", fontsize=7.8, fontweight="normal", pad=4)
    ax_in.set_xlabel(r"$\log_2 f_{\mathrm{delt}}$", fontsize=7.6)
    ax_in.set_ylabel(r"$\log_2 R_{\mathrm{del}}$", fontsize=7.6, labelpad=1.5)
    ax_in.tick_params(labelsize=7.2)

    # Panel C: 78/78 events & 52/52 trees
    ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "C", y=1.15)
    ev78 = ev_master[(ev_master["cnv_type"] == "CN1_paternal_nigra_del") & (ev_master["n_genes_pure"] >= 15)].sort_values("ev_rho").reset_index(drop=True)
    ax.bar(np.arange(len(ev78)), ev78["ev_rho"], width=0.82, color=BLUE, alpha=0.86, edgecolor="none")
    ax.axhline(0.0, lw=0.9, color=CHAR)
    ax.axhline(ev78["ev_rho"].median(), ls="--", lw=1.2, color=VERM)
    ax.text(0.04, 0.96,
            f"Events: 78 / 78 (100%) > 0\n"
            f"Trees: 52 / 52 (100%) > 0 ($P = 4.4 \\times 10^{{-16}}$)\n"
            f"Median event $\\rho$ = {ev78['ev_rho'].median():.3f} (dashed line)",
            transform=ax.transAxes, ha="left", va="top", fontsize=7.2,
            bbox=dict(boxstyle="round,pad=0.26", facecolor="#F8F9FA", edgecolor=LGRAY))
    ax.set_xlabel(r"CN=1 deletion events ranked by $\rho$ ($n$ = 78)")
    ax.set_ylabel(r"Within-event Spearman $\rho$ ($f_{\mathrm{delt}}$ vs. $R_{\mathrm{del}}$)")
    ax.set_title("Replication across 78 events and 52 trees")
    ax.set_ylim(-0.04, 0.96)

    # Panel D: Full-sib 4-Haplotype Matching (A3)
    ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "D", x=-0.14, y=1.15)
    a3 = pop["A3_all19"]
    labels_d = ["Opp-M", "Unm.", "M-match", "Opp-M", "Unm.", "M-match", "M+P"]
    vals_d = [
        a3["cn1_mat_seg_010"]["OppM_FULL"]["rho"],
        a3["cn1_mat_seg_010"]["Unmatched"]["rho"],
        a3["cn1_mat_seg_010"]["M_matched_FULL"]["rho"],
        a3["cn1_MP_common"]["OppM_FULL"]["rho"],
        a3["cn1_MP_common"]["Unmatched"]["rho"],
        a3["cn1_MP_common"]["M_matched_FULL"]["rho"],
        a3["cn1_MP_common"]["MP_matched_FULL"]["rho"],
    ]
    xs_d = [0, 1, 2, 3.4, 4.4, 5.4, 6.4]
    cols_d = [VERM, GRAY, TEAL, VERM, GRAY, SKY, BLUE]
    ax.bar(xs_d, vals_d, width=0.72, color=cols_d, alpha=0.88, edgecolor="white", linewidth=0.5)
    ax.axhline(0.0, lw=0.9, color=CHAR)
    ax.axvline(2.7, ls=":", lw=0.9, color=GRAY)
    for xv, yv, col in zip(xs_d, vals_d, cols_d):
        va = "bottom" if yv >= 0 else "top"
        off = 0.018 if yv >= 0 else -0.022
        ax.text(xv, yv + off, f"{yv:+.3f}" if yv < 0 else f"{yv:.3f}", ha="center", va=va, fontsize=7.3, fontweight="bold", color=col)
    ax.text(1.0, 0.655, r"Mat-seg ($n$=908)", ha="center", va="top", fontsize=7.5, fontweight="bold", color=CHAR)
    ax.text(4.9, 0.655, r"M+P common ($n$=2,025)", ha="center", va="top", fontsize=7.5, fontweight="bold", color=CHAR)
    ax.set_xticks(xs_d); ax.set_xticklabels(labels_d, fontsize=7.4, rotation=24, ha="right")
    ax.set_xlim(-0.75, 7.15)
    ax.set_ylim(-0.26, 0.69)
    ax.set_ylabel(r"Spearman $\rho$ ($f$ vs. CN=1 $R_{\mathrm{del}}$)")
    ax.set_title("Haplotype matching & opposite-haplotype control")
    save_fig(fig, "Figure_4_Populus_CN1_Haplotype_and_Decomposition")

    # =========================================================================
    # FIGURE 5: Reciprocal 2,783 Genes, Relative CN=3, Triploid Curves & Synthesis
    # =========================================================================
    fig = plt.figure(figsize=(9.5, 7.8))
    gs = gridspec.GridSpec(2, 2, hspace=0.58, wspace=0.46)

    # Panel A: ZERO box overlapping curves/ribbons — stats placed cleanly above plot
    ax = fig.add_subplot(gs[0, 0]); panel_label(ax, "A", y=1.24)
    edges_p = np.linspace(0.15, 0.85, 15)
    px, p_del_m, p_del_q1, p_del_q3, p_ins_m, p_ins_q1, p_ins_q3 = [], [], [], [], [], [], []
    for a, b in zip(edges_p[:-1], edges_p[1:]):
        m = (pop_paired["f_all"] >= a) & (pop_paired["f_all"] < b)
        if m.sum() >= 15:
            px.append(0.5 * (a + b))
            p_del_m.append(float(pop_paired.loc[m, "R_del"].median()))
            p_del_q1.append(float(pop_paired.loc[m, "R_del"].quantile(0.25)))
            p_del_q3.append(float(pop_paired.loc[m, "R_del"].quantile(0.75)))
            p_ins_m.append(float(pop_paired.loc[m, "R_ins"].median()))
            p_ins_q1.append(float(pop_paired.loc[m, "R_ins"].quantile(0.25)))
            p_ins_q3.append(float(pop_paired.loc[m, "R_ins"].quantile(0.75)))
    pr = pop["primary_A1_A2"]["paired_extra"]
    ds = pop["disjoint_split_half_paired_Cdel_Cins"]
    ax.fill_between(px, p_del_q1, p_del_q3, color=BLUE, alpha=0.18)
    ax.plot(px, p_del_m, "o-", color=BLUE, lw=1.8, ms=4.5, label=f"CN=1 del ($\\rho$={pr['rho_fdelt_vs_Rdel']:+.3f})")
    ax.fill_between(px, p_ins_q1, p_ins_q3, color=VERM, alpha=0.18)
    ax.plot(px, p_ins_m, "s-", color=VERM, lw=1.8, ms=4.5, label=f"CN=3 ins ($\\rho$={pr['rho_fdelt_vs_Rins']:+.3f})")
    ax.plot([0.12, 0.88], [0.12, 0.88], ls="--", lw=0.9, color=BLUE, alpha=0.6)
    ax.plot([0.12, 0.88], [1.88, 1.12], ls="--", lw=0.9, color=VERM, alpha=0.6)
    ax.text(
        0.50, 1.02,
        f"Same $n$ = {pr['n_paired_genes']:,}: med($R_{{\\mathrm{{del}}}}$+$R_{{\\mathrm{{ins}}}}$) = {pr['med_R_del_plus_R_ins']:.3f}; "
        f"disjoint $\\rho$($C_{{\\mathrm{{del}}}}$,$C_{{\\mathrm{{ins}}}}$) = {ds['mean_rho_Cdel_Cins']:+.3f}",
        transform=ax.transAxes, ha="center", va="bottom", fontsize=6.9, color=CHAR,
    )
    ax.set_xlim(0.12, 0.88); ax.set_ylim(0.10, 2.22)
    ax.set_xlabel(r"2n-sibling maternal fraction ($f_{\mathrm{delt}}$)")
    ax.set_ylabel("Observed RNA ratio (median ± IQR)")
    ax.set_title("Reciprocal CN=1 and CN=3 on 2,783 genes", pad=22)
    ax.legend(frameon=False, loc="upper right", fontsize=7.1)

    # Panel B: Stats placed cleanly above plot so ZERO hexagons are covered
    ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "B", y=1.24)
    ax.hexbin(i_al["pred_f_ins"], i_al["var_f_delt"], gridsize=32, cmap="YlGn", mincnt=1, bins="log")
    ax.plot([0, 1.00], [0, 1.00], ls="--", lw=1.1, color=CHAR, label=r"$f_{\mathrm{delt}} / (2 - f_{\mathrm{delt}})$")
    ax.axhline(1 / 3, ls=":", lw=0.9, color=GRAY, label="Naive 1/3")
    ia = pop["primary_A1_A2"]["cn3_events"]["internal_allelic_all"]
    ia_seg = pop["A3_all19"]["cn3_internal_allelic_mat_seg_010"]
    ax.text(
        0.50, 1.015,
        f"$n$ = {ia['n_ge']:,} GE: $r$ = {ia['r']:.4f}, MAE = {ia['mae']:.4f}, rel. $k_{{\\mathrm{{nig}}}}$ = {ia['med_k_nig']:.4f} [{ia['cluster_ci95_k_nig'][0]:.3f}–{ia['cluster_ci95_k_nig'][1]:.3f}]\n"
        f"Mat-seg: M-match $r$ = {ia_seg['M_matched']['r']:.3f} (Opp-M $r$ = {ia_seg['OppM']['r']:.3f})",
        transform=ax.transAxes, ha="center", va="bottom", fontsize=6.6, color=CHAR,
    )
    ax.set_xlim(0.0, 1.00); ax.set_ylim(0.0, 1.02)
    ax.set_xlabel(r"Predicted maternal fraction $f_{\mathrm{delt}} / (2 - f_{\mathrm{delt}})$")
    ax.set_ylabel(r"Observed CN=3 maternal fraction ($f_{\mathrm{delt,ins}}$)")
    ax.set_title("Relative allelic scaling inside CN=3 trisomies", pad=28)
    ax.legend(frameon=False, loc="lower right", fontsize=7.1)

    # Panel C: Legend ABOVE axes, corner callouts cleanly in wide-open corners
    ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "C", y=1.22)
    e1_12 = pop["E1_triploid_controls"]["3n_1M2P"]
    e1_21 = pop["E1_triploid_controls"]["3n_2M1P"]
    tb12 = tri_bins[tri_bins["triploid_class"] == "3n_1M2P"].sort_values("f_dip_median")
    tb21 = tri_bins[tri_bins["triploid_class"] == "3n_2M1P"].sort_values("f_dip_median")
    f_grid = np.linspace(0.08, 0.92, 200)
    ax.plot(f_grid, f_grid, ls=":", lw=1.0, color=GRAY, label="2n (1:1)")
    ax.plot(f_grid, f_grid / (2.0 - f_grid), ls="--", lw=1.2, color=BLUE, alpha=0.75)
    ax.plot(f_grid, (2.0 * f_grid) / (1.0 + f_grid), ls="--", lw=1.2, color=VERM, alpha=0.75)
    ax.fill_between(tb12["f_dip_median"], tb12["f_obs_q25"], tb12["f_obs_q75"], color=BLUE, alpha=0.20)
    ax.plot(tb12["f_dip_median"], tb12["f_obs_median"], "o-", ms=3.8, lw=1.7, color=BLUE, label="1M:2P obs")
    ax.fill_between(tb21["f_dip_median"], tb21["f_obs_q25"], tb21["f_obs_q75"], color=VERM, alpha=0.20)
    ax.plot(tb21["f_dip_median"], tb21["f_obs_median"], "s-", ms=3.8, lw=1.7, color=VERM, label="2M:1P obs")
    ax.text(0.04, 0.96,
            f"3n_2M1P ($n$=1: GWR_100_53)\n"
            f"$r$={e1_21['all_unmatched']['r']:.4f}, $k_{{\\mathrm{{delt}}}}=a/b$={e1_21['all_unmatched']['med_k_per_copy']:.4f}\n"
            f"P-match $r$={e1_21['pat_seg_P_matched']['r']:.3f} (Opp-P {e1_21['pat_seg_OppP']['r']:.3f})",
            transform=ax.transAxes, ha="left", va="top", fontsize=6.4, color="#993300",
            bbox=dict(boxstyle="round,pad=0.20", facecolor="#FFF6F0", edgecolor=VERM, alpha=0.95))
    ax.text(0.96, 0.04,
            f"3n_1M2P (9 trees, 25 libs)\n"
            f"$r$={e1_12['all_unmatched']['r']:.4f}, $k_{{\\mathrm{{nig}}}}=b/a$={e1_12['all_unmatched']['med_k_per_copy']:.4f}\n"
            f"M-match $r$={e1_12['mat_seg_M_matched']['r']:.3f} (Opp-M {e1_12['mat_seg_OppM']['r']:.3f})",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6.4, color="#004477",
            bbox=dict(boxstyle="round,pad=0.20", facecolor="#F0F7FF", edgecolor=BLUE, alpha=0.95))
    ax.set_xlim(0.02, 0.98); ax.set_ylim(-0.02, 1.04)
    ax.set_xlabel(r"Diploid 2n maternal fraction ($f_{\mathrm{delt}}$)")
    ax.set_ylabel(r"Triploid maternal fraction ($f_{\mathrm{delt,3n}}$)")
    ax.set_title("Sign-reversed triploids (relative parental scaling)", pad=22)
    ax.legend(
        frameon=False, loc="lower center", bbox_to_anchor=(0.50, 1.005),
        ncol=3, fontsize=7.0, columnspacing=0.9, handletextpad=0.35, borderaxespad=0.2,
    )

    # Panel D: Two-Species Synthesis (Tree-level medians + proper italics)
    ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "D", x=-0.22, y=1.22)
    e2 = pop["E2_birchler_gene_balance"]
    e2_pt = pop["E2_per_tree_88diploids"]["categories"]
    teq = pop["tree_level_equivalence"]
    def get_e2(ds_name, cat):
        return [c for c in e2[ds_name]["categories"] if c["category"] == cat][0]

    # Compute exact 54-gene bootstrap 95% CI (4,000 resamples, seed=42) matching g54_med_C
    _rng54 = np.random.default_rng(42)
    _c54 = g56_clean["cis_comp_C"].to_numpy(dtype=float)
    _m54 = np.median(_rng54.choice(_c54, size=(4000, len(_c54)), replace=True), axis=1)
    _v54_lo, _v54_hi = float(np.percentile(_m54, 2.5)), float(np.percentile(_m54, 97.5))

    items = [
        (r"$\mathit{Vitis}$ CN=1 ($n$=54)", gv["g54_med_C"], _v54_lo, _v54_hi, TEAL, "o"),
        (r"$\mathit{Populus}$ CN=1 (52 trees)", teq["cn1_C_del_per_tree_all_ge"]["tree_median"], teq["cn1_C_del_per_tree_all_ge"]["tree_ci95"][0], teq["cn1_C_del_per_tree_all_ge"]["tree_ci95"][1], BLUE, "o"),
        (r"$\mathit{Populus}$ CN=3 (33 trees)", teq["cn3_C_ins_per_tree_all_ge"]["tree_median"], teq["cn3_C_ins_per_tree_all_ge"]["tree_ci95"][0], teq["cn3_C_ins_per_tree_all_ge"]["tree_ci95"][1], VERM, "o"),
        (r"3n 1M2P $k_{\mathrm{nig}}$ (9t)", teq["triploid_3n_1M2P_9trees_k_nig"]["tree_median"], teq["triploid_3n_1M2P_9trees_k_nig"]["tree_ci95"][0], teq["triploid_3n_1M2P_9trees_k_nig"]["tree_ci95"][1], MAUVE, "D"),
        (r"3n 2M1P $k_{\mathrm{delt}}$ (1t)", e1_21["all_unmatched"]["med_k_per_copy"], e1_21["all_unmatched"]["ci95_k"][0], e1_21["all_unmatched"]["ci95_k"][1], VERM, "D"),
        ("Ribosomal CN=1 / CN=3", get_e2("populus_cn1_C_del", "Ribosomal_subunits")["med_val"], get_e2("populus_cn1_C_del", "Ribosomal_subunits")["ci95_val"][0], get_e2("populus_cn1_C_del", "Ribosomal_subunits")["ci95_val"][1], BLUE, "s"),
        (r"Ribosomal CN=2 $\mathit{trans}$*", e2_pt["Ribosomal_subunits"]["tree_med_aneuploid64"], e2_pt["Ribosomal_subunits"]["ci95_aneuploid64"][0], e2_pt["Ribosomal_subunits"]["ci95_aneuploid64"][1], AMBER, "P"),
        (r"Ribosomal CN=3 rel. $k$", get_e2("populus_cn3_k_nig", "Ribosomal_subunits")["med_val"], get_e2("populus_cn3_k_nig", "Ribosomal_subunits")["ci95_val"][0], get_e2("populus_cn3_k_nig", "Ribosomal_subunits")["ci95_val"][1], TEAL, "^"),
        (r"TF/Chr CN=2 $\mathit{trans}$*", e2_pt["TF_and_Chromatin"]["tree_med_aneuploid64"], e2_pt["TF_and_Chromatin"]["ci95_aneuploid64"][0], e2_pt["TF_and_Chromatin"]["ci95_aneuploid64"][1], AMBER, "P"),
        ("Metabolic CN=2 ctrl", e2_pt["Metabolic_Enzymes_Comparator"]["tree_med_aneuploid64"], e2_pt["Metabolic_Enzymes_Comparator"]["ci95_aneuploid64"][0], e2_pt["Metabolic_Enzymes_Comparator"]["ci95_aneuploid64"][1], GRAY, "o"),
    ]
    yp = np.arange(len(items))[::-1]
    ax.axvline(1.00, ls="--", lw=1.0, color=CHAR)
    ax.axvspan(0.95, 1.05, color=TEAL, alpha=0.08)
    ax.axhline(4.5, ls=":", lw=0.8, color=GRAY)
    tbbox = dict(facecolor="white", edgecolor="none", pad=0.4, alpha=0.88)
    for yv, (lbl, m, lo, hi, col, mk) in zip(yp, items):
        ax.errorbar(m, yv, xerr=[[max(0.0, m - lo)], [max(0.0, hi - m)]], fmt=mk, ms=5.8, color=col, capsize=3.2, elinewidth=1.35, zorder=4)
        if lbl == "Ribosomal CN=1 / CN=3":
            r3 = get_e2("populus_cn3_C_ins", "Ribosomal_subunits")
            ax.errorbar(r3["med_val"], yv, xerr=[[r3["med_val"] - r3["ci95_val"][0]], [r3["ci95_val"][1] - r3["med_val"]]], fmt="s", ms=5.6, color=VERM, capsize=2.8, elinewidth=1.25, zorder=4)
            ax.text(max(hi, r3["ci95_val"][1]) + 0.007, yv, "1.11 / 1.05", va="center", ha="left", fontsize=6.9, color=CHAR, bbox=tbbox)
        else:
            ax.text(hi + 0.007, yv, f"{m:.3f}", va="center", ha="left", fontsize=6.9, color=col if col != AMBER else "#995500", fontweight="bold", bbox=tbbox)
    ax.set_yticks(yp); ax.set_yticklabels([x[0] for x in items], fontsize=7.2)
    ax.set_xlim(0.92, 1.26)
    ax.set_xlabel(r"Median ratio ($C$, rel. $k$, or CN=2 tree $\mathit{trans}$)")
    ax.set_title(r"Synthesis & systemic CN=2 $\mathbfit{trans}$ response", pad=22)
    save_fig(fig, "Figure_5_Populus_CN3_Triploids_and_GeneBalance")

    # =========================================================================
    # SUPPLEMENTAL FIGURE S1: Grapevine Controls, York (2004) EIV & Cross-Tissue
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(8.9, 7.3))
    plt.subplots_adjust(hspace=0.54, wspace=0.33)

    ax = axes[0, 0]; panel_label(ax, "A", y=1.22)
    c9_ok = g_chr9.dropna(subset=["TB_TT_wgs_norm_ratio"])
    ax.scatter(c9_ok["start"] / 1e6, c9_ok["TB_TT_wgs_norm_ratio"].clip(0.3, 1.5), s=8, alpha=0.45, color=BLUE)
    ax.axhline(1.00, ls="--", lw=1.0, color=CHAR); ax.axhline(0.50, ls=":", lw=0.9, color=VERM)
    ax.set_ylim(0.42, 1.56)
    ax.set_xlabel("Chromosome 9 coordinate (Mb)"); ax.set_ylabel("WGS depth ratio (TB / TT)")
    ax.set_title("Chr9 near-diploid depth in Tempranillo Blanco", pad=24)
    ax.text(
        0.50, 1.015,
        f"Chr9 WGS ($n$={gv['chr9']['wgs_n']:,}): med = {gv['chr9']['wgs_med']:.4f}  |  Chr9 RNA ($n$={gv['chr9']['rna_n']:,}): med = {gv['chr9']['rna_med']:.4f}",
        transform=ax.transAxes, ha="center", va="bottom", fontsize=6.9, color=CHAR,
    )

    ax = axes[0, 1]; panel_label(ax, "B", y=1.22)
    rots = eiv["rotations_6"]
    xr = np.arange(len(rots) + 1)
    ols_v = [r["ols_slope"] for r in rots] + [eiv["pooled_ols_slope"]]
    yrk_v = [r["york_slope"] for r in rots] + [eiv["pooled_york_slope"]]
    yrk_ci = [1.96 * r["york_se"] for r in rots] + [1.96 * eiv["pooled_york_se"]]
    smx_v = [r["simex_q_slope"] for r in rots] + [eiv["pooled_simex_quad_slope"]]
    ax.axhline(1.00, ls="--", lw=1.0, color=CHAR)
    ax.scatter(xr - 0.18, ols_v, s=42, color=GRAY, label=f"OLS (mean {eiv['rotations_mean_ols']:.3f})", zorder=3)
    ax.errorbar(xr, yrk_v, yerr=yrk_ci, fmt="o", ms=5.8, color=TEAL, capsize=3.2, elinewidth=1.3, label=f"York EIV (95% CI; {eiv['rotations_mean_york']:.3f})", zorder=4)
    ax.scatter(xr + 0.18, smx_v, s=40, marker="^", color=BLUE, label=f"SIMEX (pooled {eiv['pooled_simex_quad_slope']:.3f})", zorder=3)
    ax.axvline(5.5, ls=":", lw=0.8, color=GRAY)
    ax.set_xticks(xr); ax.set_xticklabels([r["rot"].replace("->", "→") for r in rots] + ["Pooled"], fontsize=7.3, rotation=22, ha="right")
    ax.set_xlim(-0.55, 6.55)
    ax.set_ylim(0.58, 1.30); ax.set_ylabel(r"Slope (TB / TT on $f_{\mathrm{rem}}$)")
    ax.set_title("York EIV (95% CI) & SIMEX across rotations", pad=28)
    ax.legend(
        frameon=False, loc="lower center", bbox_to_anchor=(0.48, 1.005),
        ncol=2, fontsize=6.5, columnspacing=0.75, handletextpad=0.3, borderaxespad=0.15,
    )

    ax = axes[1, 0]; panel_label(ax, "C", y=1.16)
    for off, ct_d, col, lbl in [
        (-0.14, ct_fs, BLUE, f"Flesh → Skin (York={eiv['cross_Flesh_to_Skin']['york']:.3f})"),
        (+0.14, ct_sf, VERM, f"Skin → Flesh (York={eiv['cross_Skin_to_Flesh']['york']:.3f})"),
    ]:
        for i, bk in enumerate(["minor<0.40", "bal_0.40_0.60", "major>0.60"]):
            bi = ct_d["bins"][bk]
            ax.errorbar(i + off, bi["med"], yerr=[[bi["med"] - bi["ci95"][0]], [bi["ci95"][1] - bi["med"]]], fmt="o", ms=6.2, color=col, capsize=3.8, label=lbl if i == 0 else None)
    ax.axhline(1.00, ls="--", lw=0.9, color=CHAR)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["Minor\n(<0.40)", "Balanced\n(0.40–0.60)", "Major\n(>0.60)"], fontsize=8.0)
    ax.set_xlim(-0.55, 2.55)
    ax.set_ylim(0.52, 1.60); ax.set_ylabel(r"Median $C_g$ (95% CI)")
    ax.set_title("Bidirectional cross-tissue comparison")
    ax.legend(frameon=False, loc="upper right", fontsize=7.0)

    ax = axes[1, 1]; panel_label(ax, "D", y=1.16)
    ss = gv["single_snp"]; mc = gv["models_comparison"]
    models_lbl = ["N-mask\n($n$=57)", "INDEL-free\n($n$=55)", "Clean\n($n$=54)", "1-SNP\n($n$=55)"]
    r_vals = [mc["CODE4_Nmask_All"]["r_excl_trans"], gv["g55_r"], gv["g54_r"], ss["single_snp_r_excl_chs3"]]
    c_vals = [mc["CODE4_Nmask_All"]["C_med"], gv["g55_med_C"], gv["g54_med_C"], ss["single_snp_med_C"]]
    x4 = np.arange(4)
    ax.scatter(x4, r_vals, s=68, color=BLUE, label=r"Pearson $r$ (excl. $\mathit{VvCHS3}$)", zorder=4)
    ax.scatter(x4, c_vals, s=68, marker="s", color=TEAL, label=r"Median $C_g$", zorder=4)
    for i in range(4):
        ax.text(i, r_vals[i] - 0.038, f"{r_vals[i]:.3f}", ha="center", va="top", fontsize=7.5, color=BLUE)
        ax.text(i, c_vals[i] + 0.022, f"{c_vals[i]:.3f}", ha="center", va="bottom", fontsize=7.5, color=TEAL)
    ax.axhline(1.00, ls="--", lw=0.9, color=CHAR)
    ax.set_xticks(x4); ax.set_xticklabels(models_lbl, fontsize=7.8)
    ax.set_xlim(-0.58, 3.58)
    ax.set_ylim(0.72, 1.13)
    ax.set_ylabel("Metric value"); ax.set_title("SNP filtering & single-SNP sensitivity")
    ax.legend(frameon=False, loc="lower right", fontsize=7.2)
    save_fig(fig, "Figure_S1_Grapevine_Controls_and_EIV")

    # =========================================================================
    # SUPPLEMENTAL FIGURE S2: WGS Ploidy, Strict LOTO Swap Audit, Phasing QC & CN=3
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(8.9, 7.2))
    plt.subplots_adjust(hspace=0.50, wspace=0.33)

    ax = axes[0, 0]; panel_label(ax, "A", y=1.18)
    for pl, col, mk, lbl in [
        ("2n", BLUE, "o", "Diploid 2n ($n$=89)"),
        ("3n_1M2P", VERM, "s", "3n_1M2P ($n$=10)"),
        ("3n_2M1P", TEAL, "D", "3n_2M1P ($n$=1)"),
    ]:
        s = ploidy_df[ploidy_df["inferred_wgs_ploidy"] == pl]
        ax.scatter(s["mat_tc_u_frac"], s["pat_tc_u_frac"], s=42 if pl != "2n" else 26, color=col, marker=mk, alpha=0.88, edgecolors="white", linewidths=0.5, label=lbl, zorder=4 if pl != "2n" else 3)
    for tx, ty in [(0.25, 0.25), (1/6, 1/3), (1/3, 1/6)]:
        ax.scatter([tx], [ty], s=85, facecolors="none", edgecolors=CHAR, lw=1.0, ls="--", zorder=5)
    ax.annotate("GWR_100_53", xy=(float(ploidy_df.loc[ploidy_df["inferred_wgs_ploidy"] == "3n_2M1P", "mat_tc_u_frac"].iloc[0]),
                                  float(ploidy_df.loc[ploidy_df["inferred_wgs_ploidy"] == "3n_2M1P", "pat_tc_u_frac"].iloc[0])),
                xytext=(0.265, 0.215), fontsize=7.4, fontweight="bold", color=TEAL, arrowprops=dict(arrowstyle="->", color=TEAL, lw=0.85))
    ax.set_xlim(0.13, 0.37); ax.set_ylim(0.13, 0.37)
    ax.set_xlabel("Maternal testcross unique WGS frac.")
    ax.set_ylabel("Paternal testcross unique WGS frac.")
    ax.set_title(r"WGS ploidy across 100 F1 $\mathbfit{Populus}$ trees", pad=22)
    ax.legend(frameon=False, loc="upper right", fontsize=7.1)

    ax = axes[0, 1]; panel_label(ax, "B", y=1.18)
    l2n = loto_df[(loto_df["ploidy"] == "2n") & (~loto_df["low_qc"])].copy()
    ok_2n = l2n[l2n["self_rank"] == 1]
    sw_2n = l2n[l2n["self_rank"] != 1]
    ax.plot([-0.14, 0.72], [-0.14, 0.72], ls="--", lw=0.9, color=CHAR)
    ax.scatter(ok_2n["self_score"], ok_2n["rank2_score"], s=22, alpha=0.72, color=BLUE, edgecolors="white", linewidths=0.3, label=f"Rank #1 ($n$={len(ok_2n)})", zorder=3)
    ax.scatter(sw_2n["self_score"], sw_2n["rank1_score"], s=58, marker="X", color=VERM, edgecolors="black", linewidths=0.6, label=f"Swaps ($n$={len(sw_2n)})", zorder=5)
    ax.text(0.03, 0.97,
            f"Swap power: 1,000/1,000\n"
            f"Null $r$: {pop['loto_identity_audit']['null_2n_mean']:.4f} ± {pop['loto_identity_audit']['null_2n_sd']:.4f}\n"
            f"Med margin: +{pop['loto_identity_audit']['med_margin_self_vs_best_other_2n']:.3f}",
            transform=ax.transAxes, ha="left", va="top", fontsize=7.0,
            bbox=dict(boxstyle="round,pad=0.24", facecolor="#F8F9FA", edgecolor=LGRAY))
    ax.set_xlim(-0.14, 0.73); ax.set_ylim(-0.02, 0.80)
    ax.set_xlabel("LOTO ASE correlation with labeled WGS tree")
    ax.set_ylabel("Best correlation with any other 2n tree")
    ax.set_title("LOTO RNA–WGS identity audit (266 2n libs)", pad=22)
    ax.legend(
        frameon=False, loc="lower center", bbox_to_anchor=(0.50, 1.005),
        ncol=2, fontsize=7.2, columnspacing=1.0, handletextpad=0.35, borderaxespad=0.15,
    )

    ax = axes[1, 0]; panel_label(ax, "C", y=1.15)
    chrs = [str(r["chrom"]) for r in phs_qc["per_chromosome_qc"]]
    m_hc = [r["mat_split_half"]["concordance_hc_p90_bins"] for r in phs_qc["per_chromosome_qc"]]
    p_hc = [r["pat_split_half"]["concordance_hc_p90_bins"] for r in phs_qc["per_chromosome_qc"]]
    xc = np.arange(19)
    ax.bar(xc - 0.19, m_hc, 0.38, color=[AMBER if c in {"12", "15"} else BLUE for c in chrs], alpha=0.88, label="Mat HC (all 0.978; excl. 12,15: 0.993)")
    ax.bar(xc + 0.19, p_hc, 0.38, color=[VERM if c in {"12", "18"} else TEAL for c in chrs], alpha=0.85, label="Pat HC (all 0.962; excl. 12,18: 0.983)")
    ax.axhline(0.98, ls="--", lw=0.9, color=CHAR)
    ax.set_xticks(xc); ax.set_xticklabels(chrs, fontsize=7.2)
    ax.set_ylim(0.50, 1.18)
    ax.set_xlabel("Chromosome (amber: Mat 12,15; vermilion: Pat 12,18)")
    ax.set_ylabel(r"Split-half HC concordance ($P \geq 0.90$)")
    ax.set_title("Per-chromosome phasing concordance (88 2n)")
    ax.legend(frameon=False, loc="upper left", fontsize=6.6)

    ax = axes[1, 1]; panel_label(ax, "D", y=1.15)
    ev42 = ev_master[(ev_master["cnv_type"] == "CN3_paternal_nigra_ins") & (ev_master["n_genes_pure"] >= 15)].sort_values("ev_rho").reset_index(drop=True)
    ax.axhline(0.0, lw=0.9, color=CHAR, zorder=1)
    ax.bar(np.arange(len(ev42)), ev42["ev_rho"], width=0.82, color=VERM, alpha=0.86, zorder=2)
    ax.scatter(np.arange(len(ev42)), ev42["ev_rho"], s=9, color="#8C2D00", zorder=4, linewidths=0)
    ax.axhline(ev42["ev_rho"].median(), ls="--", lw=1.2, color=BLUE, zorder=3)
    ax.text(0.04, 0.96,
            f"Events: 42 / 42 (100%) > 0\n"
            f"Trees: 30 / 30 (100%) > 0 ($P = 1.9 \\times 10^{{-9}}$)\n"
            f"Median event $\\rho$ = {ev42['ev_rho'].median():.3f} (dashed line)",
            transform=ax.transAxes, va="top", fontsize=7.2,
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#F8F9FA", edgecolor=LGRAY))
    ax.set_xlabel(r"CN=3 trisomy events ranked by $\rho$ ($n$ = 42)")
    ax.set_ylabel(r"Within-event Spearman $\rho$ ($1 + f_{\mathrm{nig}}$ vs. $R_{\mathrm{ins}}$)")
    ax.set_title("Replication across 42 events and 30 trees")
    ax.set_ylim(-0.02, 0.57)
    save_fig(fig, "Figure_S2_Populus_Ploidy_LOTO_Phasing_QC")

    # =========================================================================
    # SUPPLEMENTAL FIGURE S3: A3 Sensitivity (Diploid MAE Ladder, CN=3, Flips & Binned C)
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(8.9, 7.2))
    plt.subplots_adjust(hspace=0.52, wspace=0.33)

    ax = axes[0, 0]; panel_label(ax, "A", y=1.16)
    d19 = pop["A3_diploid_all19"]; d16 = pop["A3_diploid_excl_chr12_15_18"]
    x4 = np.arange(4)
    y19 = [d19["med_MAE_same_MP"], d19["med_MAE_same_M_opp_P"], d19["med_MAE_opp_M_same_P"], d19["med_MAE_opp_MP"]]
    y16 = [d16["med_MAE_same_MP"], d16["med_MAE_same_M_opp_P"], d16["med_MAE_opp_M_same_P"], d16["med_MAE_opp_MP"]]
    ax.plot(x4, y19, "o-", ms=7.2, lw=2.0, color=BLUE, label=f"All 19 chrs ($R^2$={d19['mean_R2_MP']:.3f})")
    ax.plot(x4, y16, "s--", ms=5.8, lw=1.5, color=VERM, label=f"16 chrs ($R^2$={d16['mean_R2_MP']:.3f})")
    for i in range(4):
        if i == 0:
            ax.text(i, y19[i] - 0.0014, f"{y19[i]:.4f}", ha="center", va="top", fontsize=7.4, color=BLUE, fontweight="bold")
        else:
            ax.text(i, y19[i] + 0.0014, f"{y19[i]:.4f}", ha="center", va="bottom", fontsize=7.4, color=BLUE, fontweight="bold")
    ax.set_xticks(x4); ax.set_xticklabels(["Same M\nSame P", "Same M\nOpp P", "Opp M\nSame P", "Opp M\nOpp P"], fontsize=7.6)
    ax.set_xlim(-0.52, 3.52)
    ax.set_ylim(0.038, 0.065); ax.set_ylabel(r"LOO median MAE of diploid $f_{\mathrm{delt}}$")
    ax.set_title("Monotonic 4-haplotype MAE ladder (diploid)")
    ax.legend(frameon=False, loc="upper left", fontsize=7.2)

    ax = axes[0, 1]; panel_label(ax, "B", y=1.16)
    ia_s = pop["A3_all19"]["cn3_internal_allelic_mat_seg_010"]
    ia_s16 = pop["A3_excl_chr12_15_18"]["cn3_internal_allelic_mat_seg_010"]
    fd_s = pop["A3_cn3_fixed_denominator_check"]["MAT_SEG_010"]
    xs_b = np.arange(3); w = 0.25
    ax.bar(xs_b - w, [ia_s["Unmatched"]["r"], ia_s["M_matched"]["r"], ia_s["OppM"]["r"]], w, color=TEAL, label=r"Internal $r$ (all 19)")
    ax.bar(xs_b, [ia_s16["Unmatched"]["r"], ia_s16["M_matched"]["r"], ia_s16["OppM"]["r"]], w, color=BLUE, label=r"Internal $r$ (16 chrs)")
    ax.bar(xs_b + w, [fd_s["Unmatched (R_all vs 2-f_all)"]["rho"], fd_s["M_matched (R_all vs 2-f_M)"]["rho"], fd_s["OppM_NEG (R_all vs 2-f_Mopp)"]["rho"]], w, color=AMBER, label=r"Fixed-denom $R_{\mathrm{all}}$ $\rho$")
    for i, (v1, v3) in enumerate(zip([ia_s["Unmatched"]["r"], ia_s["M_matched"]["r"], ia_s["OppM"]["r"]],
                                     [fd_s["Unmatched (R_all vs 2-f_all)"]["rho"], fd_s["M_matched (R_all vs 2-f_M)"]["rho"], fd_s["OppM_NEG (R_all vs 2-f_Mopp)"]["rho"]])):
        ax.text(i - w, v1 + 0.018, f"{v1:.3f}", ha="center", va="bottom", fontsize=7.2, color=TEAL, fontweight="bold")
        ax.text(i + w, v3 + 0.018, f"{v3:.3f}", ha="center", va="bottom", fontsize=7.2, color="#996000")
    ax.set_xticks(xs_b); ax.set_xticklabels(["Unmatched", "M-matched", "Opp-M"], fontsize=8.0)
    ax.set_xlim(-0.55, 2.55)
    ax.set_ylim(0, 1.15); ax.set_ylabel(r"Correlation ($r$ or Spearman $\rho$)")
    ax.set_title("CN=3 internal ASE vs. denominator eQTLs")
    ax.legend(frameon=False, loc="upper right", fontsize=6.9)

    ax = axes[1, 0]; panel_label(ax, "C", y=1.22)
    fl = pop["A3_label_flip_sensitivity"]
    xf = [0, 2, 5]
    all_y = [pop["A3_all19"]["cn1_M_common"]["M_matched_FULL"]["rho"], fl["flip_2pct"]["all_rho_mean"], fl["flip_5pct"]["all_rho_mean"]]
    all_sd = [0.0, fl["flip_2pct"]["all_rho_sd"], fl["flip_5pct"]["all_rho_sd"]]
    seg_y = [pop["A3_all19"]["cn1_mat_seg_010"]["M_matched_FULL"]["rho"], fl["flip_2pct"]["seg_rho_mean"], fl["flip_5pct"]["seg_rho_mean"]]
    seg_sd = [0.0, fl["flip_2pct"]["seg_rho_sd"], fl["flip_5pct"]["seg_rho_sd"]]
    ax.errorbar(xf, seg_y, yerr=seg_sd, fmt="o-", ms=6.8, lw=1.8, color=BLUE, capsize=4, label=r"Mat-seg ($n$=908)")
    ax.errorbar(xf, all_y, yerr=all_sd, fmt="s-", ms=6.8, lw=1.8, color=TEAL, capsize=4, label=r"All M-phased ($n$=15,560)")
    ax.axhline(pop["A3_all19"]["cn1_mat_seg_010"]["Unmatched"]["rho"], ls=":", lw=1.0, color=GRAY, label="Unmatched (0.360)")
    for xv, sy, ay in zip(xf, seg_y, all_y):
        ax.text(xv, sy + 0.015, f"{sy:.3f}", ha="center", va="bottom", fontsize=7.4, color=BLUE, fontweight="bold")
        ax.text(xv, ay - 0.018, f"{ay:.3f}", ha="center", va="top", fontsize=7.4, color=TEAL)
    ax.set_xticks(xf); ax.set_xticklabels(["0%\n(obs)", "2% flip", "5% flip"], fontsize=8.0)
    ax.set_xlim(-0.72, 5.72)
    ax.set_ylim(0.32, 0.56); ax.set_ylabel(r"M-matched CN=1 $\rho$ (mean ± SD)")
    ax.set_title("Simulated random label flips attenuate matching", pad=28)
    ax.legend(
        frameon=False, loc="lower center", bbox_to_anchor=(0.48, 1.005),
        ncol=2, fontsize=6.7, columnspacing=0.8, handletextpad=0.35, borderaxespad=0.15,
    )

    ax = axes[1, 1]; panel_label(ax, "D", y=1.22)
    sb = pop["primary_A1_A2"]["cn1_selective_bins"]
    neg = pop["primary_A1_A2"]["diploid_negative_control"]
    px_d = [0, 1, 2, 3.3]
    py_d = [sb["minor<0.40"]["med_C"], sb["bal_0.40_0.60"]["med_C"], sb["major>0.60"]["med_C"], neg["med_R_dip"]]
    plo = [py_d[0] - sb["minor<0.40"]["ci95_C"][0], py_d[1] - sb["bal_0.40_0.60"]["ci95_C"][0], py_d[2] - sb["major>0.60"]["ci95_C"][0], py_d[3] - neg["ci95_med_R_dip"][0]]
    phi = [sb["minor<0.40"]["ci95_C"][1] - py_d[0], sb["bal_0.40_0.60"]["ci95_C"][1] - py_d[1], sb["major>0.60"]["ci95_C"][1] - py_d[2], neg["ci95_med_R_dip"][1] - py_d[3]]
    for i, col in enumerate([VERM, BLUE, TEAL, GRAY]):
        ax.errorbar(px_d[i], py_d[i], yerr=[[plo[i]], [phi[i]]], fmt="o", ms=7.5, color=col, capsize=4.5, elinewidth=1.7, zorder=4)
    for i in range(4):
        ax.text(px_d[i], py_d[i] + phi[i] + 0.010, f"{py_d[i]:.3f}", ha="center", va="bottom", fontsize=7.5, color=CHAR, fontweight="bold")
    ax.axhline(1.00, ls="--", lw=1.0, color=CHAR)
    ax.axhspan(0.95, 1.05, color=TEAL, alpha=0.08, label="±5% band")
    ax.axvline(2.65, ls=":", lw=0.8, color=LGRAY)
    ax.set_xticks(px_d); ax.set_xticklabels(["Minor\n<0.40", "Bal.\n0.4–0.6", "Major\n>0.60", "2n neg.\nctrl"], fontsize=7.6)
    ax.set_xlim(-0.62, 3.85)
    ax.set_ylim(0.91, 1.155); ax.set_ylabel(r"Median $C_{\mathrm{del}}$ (or $R_{\mathrm{dip}}$)")
    ax.set_title("Binned CN=1 dosage & 2n negative control", pad=28)
    ax.text(
        0.50, 1.02,
        f"2n ctrl (44 vs. 44): $\\rho$ = {neg['rho_fdelt_vs_R_dip']:+.4f} ($P$ = {neg['p']:.2f})",
        transform=ax.transAxes, ha="center", va="bottom", fontsize=7.1, color=CHAR,
    )
    ax.legend(frameon=False, loc="lower left", fontsize=7.3)
    save_fig(fig, "Figure_S3_Populus_A3_Sensitivity_and_Controls")

    # =========================================================================
    # SUPPLEMENTAL FIGURE S4: CN=3 Hexbin + Adjacent Unclipped log2, Size-Scaling, E2 & SNP Density
    # =========================================================================
    fig = plt.figure(figsize=(9.5, 7.5))
    gs = gridspec.GridSpec(2, 2, hspace=0.52, wspace=0.33, width_ratios=[1.18, 1.0])

    # Panel A: Non-overlapping side-by-side Hexbin (left) + Unclipped log2 vector panel (right)
    gs_s4a = gs[0, 0].subgridspec(1, 2, width_ratios=[1.48, 0.85], wspace=0.40)
    ax_s4a_hdr = fig.add_subplot(gs[0, 0], frameon=False)
    ax_s4a_hdr.set_xticks([]); ax_s4a_hdr.set_yticks([])
    panel_label(ax_s4a_hdr, "A", x=-0.14, y=1.29)
    cn3_u = pop["primary_A1_A2"]["cn3_events"]["uniq"]
    n_lo = clip_a["cn3_n_lt_055"]
    ax_s4a_hdr.set_title("Opposite-slope prediction across 6,987 CN=3 genes", pad=36)
    ax_s4a_hdr.text(
        0.50, 1.095,
        f"$n$ = {cn3_u['n']:,} (45 ev, 33 trees); $\\rho$ = +{cn3_u['rho']:.3f}, med $C_{{\\mathrm{{ins}}}}$ = {cn3_u['med_C']:.3f}; >2.5: {clip_a['cn3_n_gt_250']}, <0.55: {n_lo}",
        transform=ax_s4a_hdr.transAxes, ha="center", va="bottom", fontsize=6.7, color=CHAR,
    )

    ax = fig.add_subplot(gs_s4a[0, 0])
    ax.hexbin(i_uniq["pred_all"], i_uniq["R_all"].clip(0.55, 2.50), gridsize=30, cmap="Oranges", mincnt=1, bins="log")
    edges3 = np.linspace(1.10, 1.90, 17)
    bx3, by3 = [], []
    for a, b in zip(edges3[:-1], edges3[1:]):
        m = (i_uniq["pred_all"] >= a) & (i_uniq["pred_all"] < b)
        if m.sum() >= 15:
            bx3.append(0.5 * (a + b)); by3.append(float(i_uniq.loc[m, "R_all"].median()))
    ax.plot(bx3, by3, "o-", color=BLUE, ms=4.2, lw=1.7, label="Binned median", zorder=5)
    ax.plot([1.05, 1.95], [1.05, 1.95], ls="--", lw=1.1, color=CHAR, label="1:1 identity")
    ax.axhline(1.50, ls=":", lw=0.9, color=GRAY)
    ax.set_xlim(1.04, 1.96); ax.set_ylim(0.50, 2.55)
    ax.set_xlabel(r"Trisomy expectation ($1 + f_{\mathrm{nig}} = 2 - f_{\mathrm{delt}}$)")
    ax.set_ylabel(r"CN=3 RNA ratio ($R_{\mathrm{ins}}$)")
    ax.legend(
        frameon=False, loc="lower center", bbox_to_anchor=(0.50, 0.99),
        ncol=2, fontsize=6.7, columnspacing=0.75, handletextpad=0.35, borderaxespad=0.1,
    )

    ax_in3 = fig.add_subplot(gs_s4a[0, 1])
    l2p3 = np.log2(i_uniq["pred_all"].to_numpy())
    l2r3 = np.log2(i_uniq["R_all"].to_numpy())
    ax_in3.scatter(l2p3, l2r3, s=1.8, alpha=0.24, color=VERM, linewidths=0, marker="o", zorder=2)
    ax_in3.plot([0.0, 1.0], [0.0, 1.0], ls="--", lw=1.0, color=BLUE, zorder=3)
    ax_in3.set_xlim(0.0, 1.02)
    ax_in3.set_ylim(float(l2r3.min()) - 0.5, float(l2r3.max()) + 0.5)
    ax_in3.set_title(r"Unclipped $\log_2$ (all)", fontsize=7.6, fontweight="normal", pad=4)
    ax_in3.set_xlabel(r"$\log_2(2 - f)$", fontsize=7.6)
    ax_in3.set_ylabel(r"$\log_2 R_{\mathrm{ins}}$", fontsize=7.6, labelpad=1.5)
    ax_in3.tick_params(labelsize=7.2)

    # Panel B: Legend ABOVE axes so ZERO scatter dots are covered
    ax = fig.add_subplot(gs[0, 1]); panel_label(ax, "B", y=1.29)
    ev_c = pop["primary_A1_A2"]["event_level_checks"]
    t_c1 = pop["v31_additions"]["tree_level_CN1"]
    ax.scatter(ev78["size_mb"], ev78["med_C"], s=30, color=BLUE, alpha=0.82, edgecolors="white", linewidths=0.4,
               label=f"CN=1 ($\\rho$={ev_c['cn1_rho_segmb_vs_C'][0]:+.3f}; tree $\\rho$={t_c1['tree_evmedC_vs_total_del_mb_rho']:+.3f})")
    ax.scatter(ev42["size_mb"], ev42["med_C"], s=30, marker="s", color=VERM, alpha=0.82, edgecolors="white", linewidths=0.4,
               label=f"CN=3 ($\\rho$={ev_c['cn3_rho_segmb_vs_C'][0]:+.3f}, $P$={ev_c['cn3_rho_segmb_vs_C'][1]:.2f})")
    sl1, ic1, _, _, _ = stats.linregress(ev78["size_mb"], ev78["med_C"])
    sl3, ic3, _, _, _ = stats.linregress(ev42["size_mb"], ev42["med_C"])
    x1 = np.linspace(ev78["size_mb"].min(), ev78["size_mb"].max(), 50)
    x3 = np.linspace(ev42["size_mb"].min(), ev42["size_mb"].max(), 50)
    ax.plot(x1, ic1 + sl1 * x1, color=BLUE, lw=1.4)
    ax.plot(x3, ic3 + sl3 * x3, color=VERM, lw=1.4, ls="--")
    ax.axhline(1.00, ls=":", lw=0.9, color=CHAR)
    ax.set_xlabel("Event segment size (Mb)"); ax.set_ylabel(r"Event median $C$")
    ax.set_title("Asymmetric segment-size scaling (CN=1 vs. CN=3)", pad=36)
    ax.legend(
        frameon=False, loc="lower center", bbox_to_anchor=(0.48, 1.015),
        ncol=1, fontsize=6.7, handletextpad=0.35, borderaxespad=0.15,
    )

    # Panel C: FULL-RANGE y-axis (0.52-1.62) showing ALL 88/88 points + OLS & HC3 P-values
    ax = fig.add_subplot(gs[1, 0]); panel_label(ax, "C", x=-0.14, y=1.15)
    e2_s = pop["E2_v32_full_sensitivity"]
    mb_all = e2_tree88["any_code6_cnv_mb"].to_numpy()
    rib_y = e2_tree88["CN2_Ribosomal_subunits"].to_numpy()
    tf_y = e2_tree88["CN2_TF_and_Chromatin"].to_numpy()
    met_y = e2_tree88["CN2_Metabolic_Enzymes_Comparator"].to_numpy()
    ax.axhline(1.00, ls="--", lw=0.9, color=CHAR)
    ax.scatter(mb_all, rib_y, s=25, color=BLUE, alpha=0.78, edgecolors="white", lw=0.3,
               label=f"Ribosomal ($\\rho$={e2_s['Ribosomal_subunits']['rho88_anyc6']:+.2f}, HC3 $P$={e2_s['Ribosomal_subunits']['slope10Mb_anyc6_hc3_p']:.3f})")
    ax.scatter(mb_all, tf_y, s=25, marker="s", color=VERM, alpha=0.78, edgecolors="white", lw=0.3,
               label=f"TF/Chrom ($\\rho$={e2_s['TF_and_Chromatin']['rho88_anyc6']:+.2f}, OLS $P$=0.019 / HC3 {e2_s['TF_and_Chromatin']['slope10Mb_anyc6_hc3_p']:.2f})")
    ax.scatter(mb_all, met_y, s=19, marker="^", color=GRAY, alpha=0.55,
               label=f"Metabolic ($\\rho$={e2_s['Metabolic_Enzymes_Comparator']['rho88_anyc6']:+.2f}, HC3 $P$={e2_s['Metabolic_Enzymes_Comparator']['slope10Mb_anyc6_hc3_p']:.2f})")
    xg = np.linspace(0, mb_all.max(), 60)
    for yy, col in [(rib_y, BLUE), (tf_y, VERM), (met_y, GRAY)]:
        sl, ic, _, _, _ = stats.linregress(mb_all, yy)
        ax.plot(xg, ic + sl * xg, color=col, lw=1.5)
    ax.set_xlabel("Total N-masked CNV burden (Mb)")
    ax.set_ylabel("Unaltered CN=2 per-tree median ratio")
    ax.set_title("CNV burden vs. CN=2 ratios (all 88 trees)")
    ax.set_xlim(-1.8, 38.5)
    ax.set_ylim(0.51, 1.62)
    ax.legend(frameon=False, loc="lower right", bbox_to_anchor=(1.01, 0.01), fontsize=6.1, handletextpad=0.3)

    # Panel D: Two-species SNP density distribution
    ax = fig.add_subplot(gs[1, 1]); panel_label(ax, "D", y=1.15)
    pop_genes_meta = pd.read_csv(C5_DIR / "ref_qc" / "pop_tri_v4_genes.tsv.gz", sep="\t")
    snp_m = snp_gene_df.merge(pop_genes_meta[["gene_id", "merged_exon_bp"]], on="gene_id", how="inner")
    snp_m = snp_m[snp_m["merged_exon_bp"] >= 100]
    pop_snp_kb = (1000.0 * snp_m["n_diag_snps"] / snp_m["merged_exon_bp"]).dropna().clip(0, 40)
    grape_snp_kb = g126["wgs_tt_het_per_kb"].dropna().clip(0, 40)
    bins_s = np.linspace(0, 40, 25)
    ax.hist(grape_snp_kb, bins=bins_s, density=True, alpha=0.60, color=TEAL, label=f"$\\mathit{{Vitis}}$ (gene ± 2 kb WGS)\nmed={grape_snp_kb.median():.1f}/kb")
    ax.hist(pop_snp_kb, bins=bins_s, density=True, alpha=0.55, color=VERM, label=f"$\\mathit{{Populus}}$ (exonic diag. SNPs)\nmed={pop_snp_kb.median():.1f}/kb")
    ax.set_xlabel("Heterozygous / diagnostic SNPs per kb"); ax.set_ylabel("Probability density")
    ax.set_title(r"SNP-density regimes ($\mathbfit{Vitis}$ vs. $\mathbfit{Populus}$)")
    ax.legend(frameon=False, loc="upper right", fontsize=7.2)
    save_fig(fig, "Figure_S4_Populus_CN3_SizeScaling_and_GeneBalance")

    print("\n[ALL 9 v3.3 PRINT-SCALE PUBLICATION FIGURES GENERATED SUCCESSFULLY!]")


if __name__ == "__main__":
    main()
