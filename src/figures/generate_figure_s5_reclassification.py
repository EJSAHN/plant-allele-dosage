"""Generate publication-grade Supplemental Figure S5 (300 DPI PNG + vector PDF):
multi-threshold deletion candidate-list turnover, cross-dosage CN=3 maternal-share
validation, disjoint-reference / disjoint-tree / 500-replicate whole-tree bootstrap
error-reduction comparison, and 13/13 per-chromosome reciprocal slope inversion.

100% relative-path portable (honors PLANT_ALLELE_DOSAGE_DIR, defaults to repository root).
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

PROJ = Path(os.environ.get("PLANT_ALLELE_DOSAGE_DIR", str(Path(__file__).resolve().parents[2])))
RES = PROJ / "results"
FIG_DIR = Path(os.environ.get("PLANT_ALLELE_FIG_DIR", str(PROJ / "figures_genetics_v41")))
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "mathtext.fontset": "dejavusans",
    "mathtext.default": "it",
    "font.size": 8.6,
    "axes.titlesize": 9.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
    "xtick.labelsize": 7.9,
    "ytick.labelsize": 7.9,
    "legend.fontsize": 7.2,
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
AMBER = "#E69F00"
CHAR = "#222222"
GRAY = "#767676"


def panel_label(ax, letter: str, x: float = -0.15, y: float = 1.24):
    ax.text(
        x, y, letter, transform=ax.transAxes,
        fontsize=13.5, fontweight="bold", va="top", ha="left", color="#111111",
    )


def main() -> None:
    stats_p = RES / "v40_reclassification_validation_stats.json"
    if not stats_p.exists():
        stats_p = PROJ / "data" / "summary_tables" / "v40_reclassification_validation_stats.json"
    v40 = json.loads(stats_p.read_text(encoding="utf-8"))

    paired_df = pd.read_csv(RES / "v3_populus_paired_del_ins.csv")
    cn3_ge = pd.read_csv(RES / "v3_populus_cn3_nmask_hap_matched.csv")
    chrom_p = RES / "v40_paired_2783_by_chrom.csv"
    if not chrom_p.exists():
        chrom_p = PROJ / "data" / "summary_tables" / "v40_paired_2783_by_chrom.csv"
    chrom_df = pd.read_csv(chrom_p)

    cn3_valid = cn3_ge[cn3_ge["var_ase_dp"] >= 20].groupby("gene_id")["var_f_delt"].median().rename("obs_f")
    paired = paired_df.merge(cn3_valid, on="gene_id", how="inner").copy()
    paired["naive_pc"] = (paired["R_del"] > 0.5) & (paired["R_del"] < 1.0)
    paired["allele_pc"] = (paired["R_del"] > paired["f_all"]) & (paired["R_del"] < 1.0)
    paired["pred_f"] = paired["f_all"] / (2.0 - paired["f_all"])
    fixed_only = paired[paired["naive_pc"] & (~paired["allele_pc"])]
    allele_only = paired[(~paired["naive_pc"]) & paired["allele_pc"]]

    fig = plt.figure(figsize=(10.4, 8.7), facecolor="white")
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.58, wspace=0.34)

    # Panel A: Multi-threshold drop of equal-allele candidates (Vitis & Populus)
    axA = fig.add_subplot(gs[0, 0])
    panel_label(axA, "A")
    modes = ["directional_partial", "ge_120x", "ge_125x", "ge_140x"]
    labels = [
        "Directional\n($>\\mathrm{base}, <1$)",
        "$\\geq 1.20\\times$\nbaseline",
        "$\\geq 1.25\\times$\nbaseline",
        "$\\geq 1.40\\times$\nbaseline",
    ]
    y_pos = np.arange(len(modes))
    h = 0.34
    from decimal import Decimal, ROUND_HALF_UP
    def r1(v: float) -> float:
        return float(Decimal(str(v)).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP))

    pop_drop = [100.0 * v40["populus_s1h_8211_screens"][m]["fixed_only_n"] / v40["populus_s1h_8211_screens"][m]["fixed_n"] for m in modes]
    vit_drop = [100.0 * v40["vitis_54_screens"][m]["fixed_only_n"] / v40["vitis_54_screens"][m]["fixed_n"] for m in modes]
    pop_tree_med = [v40["populus_per_tree52_screens"][m]["median_drop_of_fixed_pct"] for m in modes]
    pop_tree_iqr = [v40["populus_per_tree52_screens"][m]["iqr_drop_of_fixed_pct"] for m in modes]

    axA.barh(y_pos - h / 2, pop_drop, height=h, color=BLUE, alpha=0.88, label=r"$Populus$ (8,211 genes)")
    axA.barh(y_pos + h / 2, vit_drop, height=h, color=VERM, alpha=0.88, label=r"$Vitis$ (54 filtered genes)")
    axA.errorbar(
        pop_tree_med, y_pos - h / 2,
        xerr=[[m - lo for m, (lo, hi) in zip(pop_tree_med, pop_tree_iqr)],
              [hi - m for m, (lo, hi) in zip(pop_tree_med, pop_tree_iqr)]],
        fmt="o", color="#111111", markersize=3.5, elinewidth=1.1, capsize=2.2, zorder=5,
        label="52-tree median & IQR",
    )
    for yp, vp, vv, (_, hi) in zip(y_pos, pop_drop, vit_drop, pop_tree_iqr):
        axA.text(max(vp, hi) + 2.2, yp - h / 2, f"{r1(vp):.1f}%", va="center", ha="left", fontsize=7.5, color=BLUE, fontweight="bold")
        axA.text(vv + 2.0, yp + h / 2, f"{r1(vv):.1f}%", va="center", ha="left", fontsize=7.5, color=VERM, fontweight="bold")
    axA.set_yticks(y_pos)
    axA.set_yticklabels(labels)
    axA.invert_yaxis()
    axA.set_xlim(0, 120)
    axA.set_xlabel("Equal-allele candidates dropped under allelic baseline (%)")
    axA.set_title("Deletion candidate turnover across cutoffs", pad=32)
    axA.legend(loc="lower center", bbox_to_anchor=(0.50, 1.01), ncol=2, frameon=False, handlelength=1.4, columnspacing=0.9)

    # Panel B: Cross-dosage CN=3 maternal share in reclassified genes
    axB = fig.add_subplot(gs[0, 1])
    panel_label(axB, "B")
    axB.scatter(allele_only["pred_f"], allele_only["obs_f"], s=14, alpha=0.65, color=BLUE, edgecolors="none", label=f"Allelic-only ($n={len(allele_only)}$)", zorder=3)
    axB.scatter(fixed_only["pred_f"], fixed_only["obs_f"], s=14, alpha=0.65, color=VERM, edgecolors="none", label=f"Fixed-only ($n={len(fixed_only)}$)", zorder=4)
    axB.plot([0, 1], [0, 1], color=CHAR, lw=1.1, ls="-", zorder=2)
    axB.axhline(1.0 / 3.0, color=GRAY, lw=1.0, ls="--", zorder=1)
    axB.text(0.97, 1.0 / 3.0 + 0.025, r"Fixed $1/3$", ha="right", va="bottom", fontsize=7.5, color=GRAY)
    axB.set_xlim(-0.02, 1.01)
    axB.set_ylim(-0.04, 1.03)
    axB.set_xlabel(r"Predicted trisomy maternal share $f_{\mathrm{delt}} / (2 - f_{\mathrm{delt}})$")
    axB.set_ylabel("Observed trisomy maternal share")
    ev_r = v40["gene_level_paired_cn3_eval"]["reclassified_ase"]
    axB.set_title(rf"CN=3 maternal share (reclassified $n={ev_r['n']}$; MAE $-{ev_r['maternal_frac_mae_red_pct']:.1f}\%$)", pad=26)
    axB.legend(loc="lower center", bbox_to_anchor=(0.50, 1.01), ncol=2, frameon=False, markerscale=1.4)

    # Panel C: Validation ladder comparing Maternal Share vs Total RNA MAE reduction
    axC = fig.add_subplot(gs[1, 0])
    panel_label(axC, "C")
    designs = [
        "All paired genes\n($n=2,763$ / $561$)",
        "25 reference-panel\n44v44 splits",
        "Carrier-restricted\n(excl. 21 shared)",
        "500 tree resamples\n(2.5–97.5 pct)",
    ]
    d_y = np.arange(len(designs))
    m_all = [
        v40["gene_level_paired_cn3_eval"]["all_paired_ase"]["maternal_frac_mae_red_pct"],
        v40["disjoint_44v44_diploid_ref_splits_25"]["gene_all_f_mae_red_mean_pct"],
        v40["disjoint_variant_trees_excl_overlap_25"]["gene_all_f_mae_red_mean_pct"],
        v40["whole_tree_cluster_bootstrap_500"]["cn3_all_f_red_pct"]["median"],
    ]
    m_rec = [
        v40["gene_level_paired_cn3_eval"]["reclassified_ase"]["maternal_frac_mae_red_pct"],
        v40["disjoint_44v44_diploid_ref_splits_25"]["gene_reclass_f_mae_red_mean_pct"],
        v40["disjoint_variant_trees_excl_overlap_25"]["gene_reclass_f_mae_red_mean_pct"],
        v40["whole_tree_cluster_bootstrap_500"]["cn3_recl_f_red_pct"]["median"],
    ]
    r_all = [
        v40["gene_level_paired_cn3_eval"]["all_paired_ase"]["total_rna_mae_red_pct"],
        v40["disjoint_44v44_diploid_ref_splits_25"]["gene_all_r_mae_red_mean_pct"],
        v40["disjoint_variant_trees_excl_overlap_25"]["gene_all_r_mae_red_mean_pct"],
        v40["whole_tree_cluster_bootstrap_500"]["cn3_all_r_red_pct"]["median"],
    ]
    bw = 0.25
    axC.barh(d_y - bw, m_rec, height=bw, color=TEAL, alpha=0.92, label="Maternal share (reclassified)")
    axC.barh(d_y, m_all, height=bw, color=BLUE, alpha=0.85, label="Maternal share (all paired)")
    axC.barh(d_y + bw, r_all, height=bw, color=AMBER, alpha=0.90, label="Total RNA ratio (all paired)")

    b5 = v40["whole_tree_cluster_bootstrap_500"]
    for y_off, key in [(-bw, "cn3_recl_f_red_pct"), (0.0, "cn3_all_f_red_pct"), (bw, "cn3_all_r_red_pct")]:
        med = b5[key]["median"]
        lo, hi = b5[key]["ci95"]
        axC.errorbar(med, 3 + y_off, xerr=[[med - lo], [hi - med]], fmt="none", ecolor="#111111", elinewidth=1.1, capsize=2.2, zorder=6)

    for yi in range(len(designs)):
        x_mr = b5["cn3_recl_f_red_pct"]["ci95"][1] if yi == 3 else m_rec[yi]
        x_ma = b5["cn3_all_f_red_pct"]["ci95"][1] if yi == 3 else m_all[yi]
        x_ra = b5["cn3_all_r_red_pct"]["ci95"][1] if yi == 3 else r_all[yi]
        axC.text(x_mr + 1.3, yi - bw, f"{m_rec[yi]:.1f}%", va="center", ha="left", fontsize=7.2, color=TEAL, fontweight="bold")
        axC.text(x_ma + 1.3, yi, f"{m_all[yi]:.1f}%", va="center", ha="left", fontsize=7.2, color=BLUE)
        axC.text(max(x_ra, 0) + 1.3, yi + bw, f"{r_all[yi]:.1f}%", va="center", ha="left", fontsize=7.2, color="#8A5A00")

    axC.axvline(0.0, color=CHAR, lw=0.8)
    axC.set_yticks(d_y)
    axC.set_yticklabels(designs)
    axC.invert_yaxis()
    axC.set_xlim(-3, 74)
    axC.set_xlabel("Reduction in CN=3 mean absolute error (%)")
    axC.set_title("Cross-dosage CN=3 error reduction by design", pad=34)
    axC.legend(loc="lower center", bbox_to_anchor=(0.48, 1.01), ncol=2, frameon=False, handlelength=1.2, columnspacing=0.7)

    # Panel D: Chromosome-by-chromosome reciprocal slope inversion (13/13 chrs)
    axD = fig.add_subplot(gs[1, 1])
    panel_label(axD, "D")
    chrs = chrom_df["chrom"].astype(str).tolist()
    x_c = np.arange(len(chrs))
    r_del = chrom_df["rho_f_Rdel"].to_numpy()
    r_ins = chrom_df["rho_f_Rins"].to_numpy()

    axD.axhline(0.0, color=CHAR, lw=0.85, ls="-")
    axD.vlines(x_c, 0.0, r_del, color=BLUE, lw=1.6, alpha=0.85)
    axD.vlines(x_c, 0.0, r_ins, color=VERM, lw=1.6, alpha=0.85)
    axD.scatter(x_c, r_del, color=BLUE, s=34, zorder=4, label=r"CN=1 deletion $\rho(f_{\mathrm{delt}}, R_{\mathrm{del}})$ (13/13 $>0$)")
    axD.scatter(x_c, r_ins, color=VERM, s=34, zorder=4, label=r"CN=3 trisomy $\rho(f_{\mathrm{delt}}, R_{\mathrm{ins}})$ (13/13 $<0$)")
    axD.set_xticks(x_c)
    axD.set_xticklabels(chrs)
    axD.set_xlim(-0.7, len(chrs) - 0.3)
    axD.set_ylim(-0.48, 0.74)
    axD.set_xlabel("Chromosome (13 paired chromosomes; $n=2,783$ genes)")
    axD.set_ylabel(r"Spearman $\rho$ with diploid $f_{\mathrm{delt}}$")
    axD.set_title("Per-chromosome opposite rank correlations (13/13)", pad=34)
    axD.legend(loc="lower center", bbox_to_anchor=(0.50, 1.01), ncol=1, frameon=False, markerscale=1.0)

    png_p = FIG_DIR / "Figure_S5_Baseline_Reclassification_and_CrossDosage_Validation.png"
    pdf_p = FIG_DIR / "Figure_S5_Baseline_Reclassification_and_CrossDosage_Validation.pdf"
    fig.savefig(png_p, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf_p, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"[SAVED] {png_p} + .pdf")


if __name__ == "__main__":
    main()
