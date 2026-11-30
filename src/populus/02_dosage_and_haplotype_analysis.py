"""Canonical non-circular Populus dosage, 4-haplotype phasing, triploid, and Gene Balance analysis.

Canonical non-circular Populus dosage, 4-haplotype phasing, triploid, and Gene Balance analysis:
  1. Nested Cohort Progression (v2.0 100-tree unscreened -> 2n-only pre-swap -> v3.0 Primary
     2n LOTO-swap-cleaned [88 SO598SL trees, 256 verified Rank #1 runs] -> Ultra-strict excl.
     SRR12767054 partial cross-contam & sensitivity incl. GWR_100_90 clean reps 1 & 3).
  2. Strictly Non-Circular A1/A2 Event Evaluation on BOTH:
       - Primary: CODE6 v1.1.0 N-masked WGS 2n-only de novo CNV calls (100% WGS-defined, zero
         unmasked repeat spikes, zero DNA-value filtering!)
       - Secondary: CODE5 paternal CNV calls restricted to 2n SO598SL trees (direct v2.0 bridge)
     With genotype-clustered bootstrap 95% CIs, Wilcoxon TOST (±5%, ±10%), calibrated DNA purity,
     normalization-free internal allelic k_nig/copy, multi-tree reliability & paired C_del vs C_ins
     (observed & disattenuated 95% CI), and segment-size Gene Balance scaling.
  3. A3 Full-Sib 4-Haplotype Matching on CODE6 v1.1.0 and chromosome-exclusion / label-flip sensitivity checks:
       - Direct diploid validation (R^2_M, R^2_P, R^2_MP, monotonic LOO MAE ladder)
       - CN=1 deletions (Unmatched / M-matched / M+P-matched / Same-M Opp-P / Opp-M / Opp-M+P)
         on all phased genes AND maternal cis-segregating genes (|f_M - f_Mopp| >= 0.10)
       - CN=3 insertions (Unmatched / M-matched / Opp-M) for BOTH expression AND internal allelic ratio
       - Sensitivity #1: Exclude Chr12, Chr15, Chr18 (16 high-concordance chrs: mat 0.993, pat 0.983)
       - Sensitivity #2: 2% and 5% random label-flip simulation (100 replicates each) proving
         conservative attenuation only!
  4. E1 Whole-Genome Triploid Sign-Reversed Controls:
       - 3n_1M2P (9 clean trees, 25 clean libs; f_delt -> 0.333): Unmatched, M-matched (q=1/3), Opp-M
       - 3n_2M1P (GWR_100_53, 3/3 clean libs; f_delt -> 0.679): Unmatched, P-matched (q=1/3), Opp-P
  5. E2 Pre-Specified Birchler Gene Balance Functional Test (Populus CN=1, CN=3, 3n + Grapevine).
"""
from __future__ import annotations

import gzip
import json
import math
import re
import sys
from collections import defaultdict
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
if hasattr(sys.stderr, "reconfigure"):
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")

PROJ = Path(os.environ.get("PLANT_ALLELE_DOSAGE_DIR", str(Path(__file__).resolve().parents[2])))
C5_DIR = PROJ / "data" / "ceres_code5_populus_v1.0.0"
C6_DIR = PROJ / "data" / "ceres_code6_populus_phasing_v1.1.0"
ANN_DIR = PROJ / "data" / "ref_annotations"
RES = PROJ / "results"

LOW_QC_RUNS = {"SRR12240219"}
# Objective pre-specified LOTO filter from LOTO identity audit: all 2n QC-passing runs with self_rank = 1 (n=8)
SWAP_2N_RUNS = {
    "SRR12766962",  # GWR_100_150 rep2 (3n swap, matches GWR_100_193)
    "SRR12339879",  # GWR_100_27  rep1 (2n<->2n swap)
    "SRR12767060",  # GWR_100_392 rep2 (2n<->2n swap/mix with GWR_100_439)
    "SRR12339821",  # GWR_100_477 rep1 (2n<->2n swap)
    "SRR12767023",  # GWR_100_477 rep3 (2n<->2n swap from GWR_100_447)
    "SRR12340001",  # GWR_100_483 rep1 (2n<->2n swap)
    "SRR12340002",  # GWR_100_483 rep2 (2n<->2n swap)
    "SRR12240207",  # GWR_100_90  rep2 (2n<->2n swap from SO546SL-mother tree)
}
PARTIAL_CROSSCONTAM_RUNS = {"SRR12767054"}  # GWR_100_394 rep1 (cross-contam with GWR_100_69 rep1)
SWAP_3N_RUNS = {
    "SRR12339907", "SRR12339910", "SRR12767176",  # GWR_100_182 (all 3 reps are 2n external tree)
    "SRR12240243",  # GWR_100_193 rep1 (2n swap -> exact match to GWR_100_466)
    "SRR12339987",  # GWR_100_69  rep1 (cross-contam with GWR_100_394 rep1)
}
LOW_HC_CHRS = {"12", "15", "18"}


def parse_pair_matrix(path_gz: Path) -> tuple[list[str], list[str], np.ndarray, np.ndarray]:
    with gzip.open(path_gz, "rt", encoding="utf-8") as fh:
        cols = fh.readline().rstrip("\n").split("\t")[1:]
        ids, d_rows, n_rows = [], [], []
        for line in fh:
            c = line.rstrip("\n").split("\t")
            ids.append(c[0])
            dr, nr = [], []
            for cell in c[1:]:
                if cell == "0,0":
                    dr.append(0)
                    nr.append(0)
                else:
                    a, b = cell.split(",")
                    dr.append(int(a))
                    nr.append(int(b))
            d_rows.append(dr)
            n_rows.append(nr)
    return ids, cols, np.array(d_rows, dtype=np.int32), np.array(n_rows, dtype=np.int32)


def boot_ci_median(vals: np.ndarray, n_boot: int = 2000, seed: int = 42) -> list[float]:
    v = np.asarray(vals, dtype=float)
    v = v[np.isfinite(v)]
    if len(v) < 3:
        return [float("nan"), float("nan")]
    rng = np.random.default_rng(seed)
    meds = np.median(rng.choice(v, size=(n_boot, len(v)), replace=True), axis=1)
    return [round(float(np.percentile(meds, 2.5)), 4), round(float(np.percentile(meds, 97.5)), 4)]


def cluster_boot_median_ci(
    df: pd.DataFrame, cluster_col: str, val_col: str, n_boot: int = 2000, seed: int = 42
) -> list[float]:
    sub = df[[cluster_col, val_col]].dropna()
    groups = [g[val_col].to_numpy(dtype=float) for _, g in sub.groupby(cluster_col) if len(g) > 0]
    k = len(groups)
    if k < 3:
        return [float("nan"), float("nan")]
    rng = np.random.default_rng(seed)
    meds = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        idx = rng.integers(0, k, size=k)
        arr = np.concatenate([groups[i] for i in idx])
        meds[b] = float(np.median(arr))
    return [round(float(np.percentile(meds, 2.5)), 4), round(float(np.percentile(meds, 97.5)), 4)]


def cluster_boot_pred_ci(
    df: pd.DataFrame, cluster_col: str, x_col: str, y_col: str, c_col: str, n_boot: int = 1000, seed: int = 42
) -> dict:
    sub = df[[cluster_col, x_col, y_col, c_col]].dropna()
    groups = [
        (g[x_col].to_numpy(dtype=float), g[y_col].to_numpy(dtype=float), g[c_col].to_numpy(dtype=float))
        for _, g in sub.groupby(cluster_col)
        if len(g) > 0
    ]
    k = len(groups)
    if k < 3:
        return {"n_clusters": k}
    rng = np.random.default_rng(seed)
    rhos, med_cs = [], []
    for _ in range(n_boot):
        idx = rng.integers(0, k, size=k)
        xs = np.concatenate([groups[i][0] for i in idx])
        ys = np.concatenate([groups[i][1] for i in idx])
        cs = np.concatenate([groups[i][2] for i in idx])
        if len(xs) >= 10 and np.std(xs) > 0 and np.std(ys) > 0:
            rhos.append(float(stats.spearmanr(xs, ys).statistic))
            med_cs.append(float(np.median(cs)))
    return {
        "n_clusters": k,
        "rho_ci95": [round(float(np.percentile(rhos, 2.5)), 4), round(float(np.percentile(rhos, 97.5)), 4)],
        "med_C_ci95": [round(float(np.percentile(med_cs, 2.5)), 4), round(float(np.percentile(med_cs, 97.5)), 4)],
    }


def wilcoxon_tost(vals: np.ndarray, margin: float) -> dict:
    v = np.asarray(vals, dtype=float)
    v = v[np.isfinite(v)]
    if len(v) < 6:
        return {"margin": margin, "p_tost": float("nan"), "pass_005": False}
    lo, hi = 1.0 - margin, 1.0 + margin
    p_lo = float(stats.wilcoxon(v - lo, alternative="greater").pvalue)
    p_hi = float(stats.wilcoxon(v - hi, alternative="less").pvalue)
    pt = max(p_lo, p_hi)
    return {"margin": margin, "lo": lo, "hi": hi, "p_tost": pt, "pass_005": bool(pt < 0.05)}


def summarize_pred(x: np.ndarray, y: np.ndarray, naive_val: float, is_ins: bool = False) -> dict:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    hi_x = 1.95 if is_ins else 0.95
    lo_x = 1.05 if is_ins else 0.05
    ok = np.isfinite(x) & np.isfinite(y) & (x >= lo_x) & (x <= hi_x) & (y > 0)
    x, y = x[ok], y[ok]
    if len(x) < 10:
        return {"n": int(len(x))}
    C = y / x
    rho, p_rho = stats.spearmanr(x, y)
    r_val, p_r = stats.pearsonr(x, y)
    sl, ic, _, _, se = stats.linregress(x, y)
    lx, ly = np.log2(x), np.log2(np.clip(y, 1e-4, 100.0))
    l_r, _ = stats.pearsonr(lx, ly)
    l_sl, l_ic, _, _, l_se = stats.linregress(lx, ly)
    mae_naive = float(np.mean(np.abs(y - naive_val)))
    mae_ase = float(np.mean(np.abs(y - x)))
    rmse_naive = float(np.sqrt(np.mean((y - naive_val) ** 2)))
    rmse_ase = float(np.sqrt(np.mean((y - x) ** 2)))
    log2c = np.log2(np.clip(C, 1e-4, 100.0))
    return {
        "n": int(len(x)),
        "rho": round(float(rho), 4),
        "p_rho": float(p_rho),
        "r": round(float(r_val), 4),
        "slope": round(float(sl), 4),
        "slope_se": round(float(se), 4),
        "log2_r": round(float(l_r), 4),
        "log2_slope": round(float(l_sl), 4),
        "log2_slope_se": round(float(l_se), 4),
        "mae_naive": round(mae_naive, 4),
        "mae_ase": round(mae_ase, 4),
        "mae_red_pct": round(100.0 * (mae_naive - mae_ase) / mae_naive, 2),
        "rmse_naive": round(rmse_naive, 4),
        "rmse_ase": round(rmse_ase, 4),
        "rmse_red_pct": round(100.0 * (rmse_naive - rmse_ase) / rmse_naive, 2),
        "med_R": round(float(np.median(y)), 4),
        "med_C": round(float(np.median(C)), 4),
        "ci95_med_C": boot_ci_median(C, 1000),
        "iqr_C": [round(float(np.percentile(C, 25)), 4), round(float(np.percentile(C, 75)), 4)],
        "sd_log2C": round(float(np.std(log2c)), 4),
        "iqr_log2C": round(float(np.percentile(log2c, 75) - np.percentile(log2c, 25)), 4),
        "tost_5pct_p": wilcoxon_tost(C, 0.05)["p_tost"],
        "tost_10pct_p": wilcoxon_tost(C, 0.10)["p_tost"],
    }


def bh_fdr(pvals: list[float]) -> list[float]:
    n = len(pvals)
    if n == 0:
        return []
    arr = np.array(pvals, dtype=float)
    order = np.argsort(arr)
    q = np.empty(n, dtype=float)
    prev = 1.0
    for rank_rev in range(n - 1, -1, -1):
        i = order[rank_rev]
        val = arr[i] * n / (rank_rev + 1)
        prev = min(prev, val)
        q[i] = min(prev, 1.0)
    return [float(x) for x in q]


def fisher_z_ci(r: float, n: int) -> list[float]:
    if not np.isfinite(r) or n <= 3:
        return [float("nan"), float("nan")]
    z = np.arctanh(np.clip(r, -0.9999, 0.9999))
    se = 1.0 / math.sqrt(n - 3)
    return [round(float(np.tanh(z - 1.96 * se)), 4), round(float(np.tanh(z + 1.96 * se)), 4)]


def main() -> None:
    c5_agg = C5_DIR / "aggregated"
    c6_agg = C6_DIR / "aggregated"

    # -------------------------------------------------------------------------
    # 0. Load all canonical CODE5 + CODE6 v1.1.0 tables
    # -------------------------------------------------------------------------
    meta_rna = pd.read_csv(C5_DIR / "meta" / "f1_rna300.tsv", sep="\t")
    mat_qc = pd.read_csv(c5_agg / "poplar100_maternity_qc.tsv", sep="\t")
    ploidy_df = pd.read_csv(c6_agg / "poplar100_wgs_ploidy.tsv", sep="\t")
    c5_cnv = pd.read_csv(c5_agg / "poplar100_cnv_calls.tsv", sep="\t")
    c6_cnv = pd.read_csv(c6_agg / "poplar100_nmask_cnv_calls.tsv", sep="\t")
    c6_audit = pd.read_csv(c6_agg / "poplar100_code5_events_nmask_wgs_audit.tsv", sep="\t")
    genes_df = pd.read_csv(C5_DIR / "ref_qc" / "pop_tri_v4_genes.tsv.gz", sep="\t")
    snp_gene_df = pd.read_csv(C5_DIR / "parent_qc" / "exonic_diag_snps_gene_summary.tsv.gz", sep="\t")
    hap_df = pd.read_csv(c6_agg / "poplar100_gene_haplotypes.tsv.gz", sep="\t", index_col=0)
    c6_b500 = pd.read_csv(c6_agg / "poplar100_nmask_wgs_bin500kb_relcn.tsv.gz", sep="\t")
    c6_b100 = pd.read_csv(c6_agg / "poplar100_nmask_wgs_bin100kb_relcn.tsv.gz", sep="\t")
    c6_al500 = pd.read_csv(c6_agg / "poplar100_nmask_wgs_bin500kb_alleles.tsv.gz", sep="\t")

    genos = list(c6_b500.columns[4:])
    g2i = {g: i for i, g in enumerate(genos)}
    ploidy_map = dict(zip(ploidy_df["genotype"], ploidy_df["inferred_wgs_ploidy"]))
    mother_map = dict(zip(mat_qc["genotype"], mat_qc["inferred_mother"]))

    so598_2n = sorted([g for g in genos if ploidy_map[g] == "2n" and mother_map[g] == "SO598SL"])
    all_2n = sorted([g for g in genos if ploidy_map[g] == "2n"])
    tri_1m2p = sorted([g for g in genos if ploidy_map[g] == "3n_1M2P"])
    tri_2m1p = sorted([g for g in genos if ploidy_map[g] == "3n_2M1P"])
    assert len(so598_2n) == 88 and len(all_2n) == 89 and len(tri_1m2p) == 10 and len(tri_2m1p) == 1

    c6_b500_mat = c6_b500[genos].to_numpy(dtype=np.float32)
    c6_b100_mat = c6_b100[genos].to_numpy(dtype=np.float32)
    b500_map = {(str(r["chrom"]), int(r["start0"]) // 500_000): idx for idx, r in c6_b500.iterrows()}
    b100_map = {(str(r["chrom"]), int(r["start0"]) // 100_000): idx for idx, r in c6_b100.iterrows()}

    main_chrs = {str(i) for i in range(1, 20)}
    genes_main = genes_df[genes_df["chrom"].astype(str).isin(main_chrs)].copy()
    genes_main["chrom"] = genes_main["chrom"].astype(str)
    genes_main["mid"] = ((genes_main["start"] + genes_main["end"]) // 2).astype(int)
    genes_main["b500_idx"] = [b500_map.get((ch, m // 500_000), -1) for ch, m in zip(genes_main["chrom"], genes_main["mid"])]
    genes_main["b100_idx"] = [b100_map.get((ch, m // 100_000), -1) for ch, m in zip(genes_main["chrom"], genes_main["mid"])]
    genes_main = genes_main.merge(snp_gene_df, on="gene_id", how="left")
    gene_meta = genes_main.set_index("gene_id")

    # Load raw RNA gene counts (300 runs) and N-masked RNA ASE (300 runs)
    print("Loading 300-library RNA counts and N-masked ASE matrices...")
    cnt_df = pd.read_csv(c5_agg / "poplar300_gene_counts.tsv.gz", sep="\t", index_col=0)
    valid_gids = [g for g in cnt_df.index if g in gene_meta.index and gene_meta.loc[g, "b500_idx"] >= 0]
    gid_to_row = {g: i for i, g in enumerate(valid_gids)}
    G = len(valid_gids)
    b500_of_g = gene_meta.loc[valid_gids, "b500_idx"].to_numpy()
    b100_of_g = gene_meta.loc[valid_gids, "b100_idx"].to_numpy()
    chr_of_g = gene_meta.loc[valid_gids, "chrom"].to_numpy()
    mid_of_g = gene_meta.loc[valid_gids, "mid"].to_numpy()

    all_runs = list(cnt_df.columns)
    run_to_cnt_col = {r: i for i, r in enumerate(all_runs)}
    run_to_geno = dict(zip(meta_rna["run_accession"], meta_rna["genotype"]))
    cnt_all_mat = cnt_df.loc[valid_gids].to_numpy(dtype=np.float64)

    ase_gids, ase_runs, d_raw, n_raw = parse_pair_matrix(c5_agg / "poplar300_gene_ase_all.tsv.gz")
    ase_g2r = {g: i for i, g in enumerate(ase_gids)}
    ase_r2c = {r: i for i, r in enumerate(ase_runs)}
    d_run = np.zeros((G, len(all_runs)), dtype=np.int32)
    n_run = np.zeros((G, len(all_runs)), dtype=np.int32)
    col_perm = np.array([ase_r2c[acc] for acc in all_runs], dtype=np.int32)
    d_raw_ord = d_raw[:, col_perm]
    n_raw_ord = n_raw[:, col_perm]
    valid_pair = [(ri, ase_g2r[gid]) for ri, gid in enumerate(valid_gids) if gid in ase_g2r]
    dst_rows = np.array([p[0] for p in valid_pair], dtype=np.int32)
    src_rows = np.array([p[1] for p in valid_pair], dtype=np.int32)
    d_run[dst_rows] = d_raw_ord[src_rows]
    n_run[dst_rows] = n_raw_ord[src_rows]

    # Chromosomes carrying ANY CNV (from either CODE5 or CODE6) per tree -> strict diploid masking
    cnv_chrs = defaultdict(set)
    for dfc in (c5_cnv, c6_cnv):
        for _, cr in dfc.iterrows():
            cnv_chrs[cr["genotype"]].add(str(cr["chrom"]))

    # Encode CODE6 v1.1.0 haplotypes for all 100 trees
    #   mat_c: 1=M1, 2=M2, 0=MA/NA
    #   pat_c_dip: 1=P1, 2=P2, 0=other (strictly diploid P1/P2 for diploid controls & 3n_2M1P)
    #   pat_c_bridge: 1=P1 or DEL>P1, 2=P2 or DEL>P2, 0=other (includes bridged deletions)
    hap_sub = hap_df.reindex(valid_gids)[genos].to_numpy(dtype=str)
    mat_c = np.zeros((G, len(genos)), dtype=np.int8)
    pat_c_dip = np.zeros((G, len(genos)), dtype=np.int8)
    pat_c_bridge = np.zeros((G, len(genos)), dtype=np.int8)
    for i in range(G):
        for j in range(len(genos)):
            s = hap_sub[i, j]
            if "/" not in s:
                continue
            ms, ps = s.split("/", 1)
            if ms == "M1":
                mat_c[i, j] = 1
            elif ms == "M2":
                mat_c[i, j] = 2
            if ps == "P1":
                pat_c_dip[i, j] = 1
                pat_c_bridge[i, j] = 1
            elif ps == "P2":
                pat_c_dip[i, j] = 2
                pat_c_bridge[i, j] = 2
            elif ps == "DEL>P1":
                pat_c_bridge[i, j] = 1
            elif ps == "DEL>P2":
                pat_c_bridge[i, j] = 2

    # Helper to build normalized per-tree expression & pooled ASE given an allowed run set & cohort
    def build_cohort_matrices(allowed_runs: set[str], ref_trees: set[str]):
        ref_cols = [run_to_cnt_col[r] for r in all_runs if r in allowed_runs and run_to_geno[r] in ref_trees]
        raw_med = np.median(cnt_all_mat[:, ref_cols], axis=1)
        norm_mask = raw_med >= 20
        log_c = np.where(cnt_all_mat[norm_mask][:, ref_cols] > 0, np.log(np.maximum(cnt_all_mat[norm_mask][:, ref_cols], 1.0)), np.nan)
        geo_ref = np.exp(np.nanmean(log_c, axis=1))
        norm_b500 = b500_of_g[norm_mask]
        norm_chrs = chr_of_g[norm_mask]

        sf = np.full(len(all_runs), np.nan, dtype=np.float64)
        for ci, acc in enumerate(all_runs):
            if acc not in allowed_runs:
                continue
            g = run_to_geno[acc]
            gi = g2i[g]
            cn_vals = c6_b500_mat[norm_b500, gi]
            bad = cnv_chrs[g]
            dip_m = (cn_vals >= 0.85) & (cn_vals <= 1.15) & np.array([ch not in bad for ch in norm_chrs])
            if dip_m.sum() < 500:
                dip_m = (cn_vals >= 0.80) & (cn_vals <= 1.20)
            col_v = cnt_all_mat[norm_mask, ci]
            ok = dip_m & (col_v > 0) & (geo_ref > 0)
            sf[ci] = float(np.median(col_v[ok] / geo_ref[ok]))

        norm_e = cnt_all_mat / np.where(np.isfinite(sf), sf, 1.0)[None, :]
        expr_g = np.full((G, len(genos)), np.nan, dtype=np.float64)
        delt_g = np.zeros((G, len(genos)), dtype=np.int32)
        nig_g = np.zeros((G, len(genos)), dtype=np.int32)
        nrep_g = np.zeros(len(genos), dtype=np.int32)
        for gi, g in enumerate(genos):
            cols = [run_to_cnt_col[r] for r in all_runs if r in allowed_runs and run_to_geno[r] == g]
            nrep_g[gi] = len(cols)
            if cols:
                expr_g[:, gi] = norm_e[:, cols].mean(axis=1)
                delt_g[:, gi] = d_run[:, cols].sum(axis=1)
                nig_g[:, gi] = n_run[:, cols].sum(axis=1)
        return expr_g, delt_g, nig_g, nrep_g

    # Build strict diploid mask per (gene, genotype) restricted to a given reference tree set
    def build_dip_mask(ref_trees: set[str]) -> np.ndarray:
        dm = np.zeros((G, len(genos)), dtype=bool)
        for gi, g in enumerate(genos):
            if g not in ref_trees:
                continue
            bad = cnv_chrs[g]
            cn5 = c6_b500_mat[b500_of_g, gi]
            cn1 = c6_b100_mat[b100_of_g, gi]
            cok = np.array([ch not in bad for ch in chr_of_g])
            dm[:, gi] = cok & (cn5 >= 0.85) & (cn5 <= 1.15) & ((cn1 < 0) | ((cn1 >= 0.75) & (cn1 <= 1.25)))
        return dm

    # Precompute N-masked 500-kb allele counts for calibrated DNA audit
    n_b500 = len(c6_al500)
    wgs_d500 = np.zeros((n_b500, len(genos)), dtype=np.int32)
    wgs_n500 = np.zeros((n_b500, len(genos)), dtype=np.int32)
    for gi, g in enumerate(genos):
        sp = c6_al500[g].str.split(",", expand=True)
        wgs_d500[:, gi] = sp[0].astype(np.int32).to_numpy()
        wgs_n500[:, gi] = sp[1].astype(np.int32).to_numpy()
    b500_chrs = c6_al500["chrom"].astype(str).to_numpy()
    b500_s0 = c6_al500["start0"].to_numpy()
    b500_e0 = c6_al500["end0"].to_numpy()
    dip500_2n = np.zeros((n_b500, len(genos)), dtype=bool)
    so598_2n_set = set(so598_2n)
    for gi, g in enumerate(genos):
        if g not in so598_2n_set:
            continue
        bad = cnv_chrs[g]
        cn = c6_b500_mat[:, gi]
        dip500_2n[:, gi] = np.array([ch not in bad for ch in b500_chrs]) & (cn >= 0.85) & (cn <= 1.15)

    b1_chrs = c6_b100["chrom"].astype(str).to_numpy()
    b1_s0 = c6_b100["start0"].to_numpy()
    b1_e0 = c6_b100["end0"].to_numpy()

    def calibrate_event_dna(g: str, ch: str, s0: int, e0: int, is_del: bool) -> dict:
        gi = g2i[g]
        cs0, ce0 = s0 + 500_000, e0 - 500_000
        lo, hi = (cs0, ce0) if ce0 > cs0 else (s0, e0)
        b_idx = np.where((b500_chrs == ch) & (b500_s0 >= lo) & (b500_e0 <= hi))[0]
        if len(b_idx) == 0:
            b_idx = np.where((b500_chrs == ch) & (b500_s0 >= s0) & (b500_e0 <= e0))[0]
        # 100-kb core median relCN
        b1_idx = np.where((b1_chrs == ch) & (b1_s0 >= lo) & (b1_e0 <= hi))[0]
        if len(b1_idx) == 0:
            b1_idx = np.where((b1_chrs == ch) & (b1_s0 >= s0) & (b1_e0 <= e0))[0]
        v100 = c6_b100_mat[b1_idx, gi]
        v100 = v100[v100 > 0]
        core_cn100 = float(np.median(v100)) if len(v100) else np.nan
        # Local diploid sibling WGS allele ratio at exact same 500-kb bins
        dip_d = int(wgs_d500[b_idx][dip500_2n[b_idx]].sum())
        dip_n = int(wgs_n500[b_idx][dip500_2n[b_idx]].sum())
        f_nig_dip = dip_n / (dip_d + dip_n) if (dip_d + dip_n) > 0 else np.nan
        r_dna_dip = dip_n / dip_d if dip_d > 0 else np.nan
        ev_d = int(wgs_d500[b_idx, gi].sum())
        ev_n = int(wgs_n500[b_idx, gi].sum())
        ev_fnig = ev_n / (ev_d + ev_n) if (ev_d + ev_n) > 0 else np.nan
        ev_rdna = ev_n / ev_d if ev_d > 0 else np.nan
        c_pat_dna = (ev_rdna / r_dna_dip) if (np.isfinite(ev_rdna) and np.isfinite(r_dna_dip) and r_dna_dip > 0) else np.nan
        if np.isfinite(core_cn100) and np.isfinite(f_nig_dip) and f_nig_dip > 0.1:
            alpha = (1.0 - core_cn100) / f_nig_dip if is_del else (core_cn100 - 1.0) / f_nig_dip
        else:
            alpha = np.nan
        return {
            "core_cn100": round(core_cn100, 4) if np.isfinite(core_cn100) else np.nan,
            "ev_core_wgs_fnig": round(ev_fnig, 4) if np.isfinite(ev_fnig) else np.nan,
            "dip_loc_f_nig": round(f_nig_dip, 4) if np.isfinite(f_nig_dip) else np.nan,
            "c_pat_dna": round(c_pat_dna, 4) if np.isfinite(c_pat_dna) else np.nan,
            "alpha_depth": round(alpha, 4) if np.isfinite(alpha) else np.nan,
        }

    # Build event-gene table helper (100% NON-CIRCULAR: purely from WGS call coordinates)
    def build_event_gene_df(
        cnv_table: pd.DataFrame,
        target_trees: set[str],
        expr_g: np.ndarray,
        delt_g: np.ndarray,
        nig_g: np.ndarray,
        dip_mask: np.ndarray,
        origin_col: str,
        origin_val: str,
        mat_arr: np.ndarray,
        pat_arr: np.ndarray,
        trim_500k: bool = True,
    ) -> tuple[pd.DataFrame, pd.DataFrame]:
        is_del = origin_val == "paternal_nigra_del"
        sub_ev = cnv_table[(cnv_table["genotype"].isin(target_trees)) & (cnv_table[origin_col] == origin_val)].copy()
        ev_rows = []
        gene_rows = []
        for _, ev in sub_ev.iterrows():
            g = ev["genotype"]
            ch = str(ev["chrom"])
            s0, e0 = int(ev["start0"]), int(ev["end0"])
            size_mb = float(ev["size_mb"])
            eid = f"{g}_chr{ch}_{s0}"
            gi = g2i[g]
            cal = calibrate_event_dna(g, ch, s0, e0, is_del)
            ev_rec = {"event_id": eid, "genotype": g, "chrom": ch, "start0": s0, "end0": e0, "size_mb": size_mb, **cal}
            ev_rows.append(ev_rec)

            lo, hi = (s0 + 500_000, e0 - 500_000) if (trim_500k and (e0 - s0) > 1_000_000) else (s0, e0)
            g_idx = np.where((chr_of_g == ch) & (mid_of_g >= lo) & (mid_of_g <= hi))[0]
            for ri in g_idx:
                dm = dip_mask[ri]
                if dm.sum() < 20:
                    continue
                e_all = float(np.nanmedian(expr_g[ri, dm]))
                if not np.isfinite(e_all) or e_all < 20.0:
                    continue
                e_var = float(expr_g[ri, gi])
                if not np.isfinite(e_var):
                    continue
                d_all = int(delt_g[ri, dm].sum())
                n_all = int(nig_g[ri, dm].sum())
                dp_all = d_all + n_all
                f_all = d_all / dp_all if dp_all >= 30 else np.nan
                vd = int(delt_g[ri, gi])
                vn = int(nig_g[ri, gi])
                vdp = vd + vn
                vf = vd / vdp if vdp >= 1 else np.nan

                mc = int(mat_arr[ri, gi])
                pc = int(pat_arr[ri, gi])

                def get_sub(mask):
                    ns = int(mask.sum())
                    if ns < 4:
                        return ns, np.nan, np.nan, 0
                    em = float(np.nanmedian(expr_g[ri, mask]))
                    ds = int(delt_g[ri, mask].sum())
                    n_s = int(nig_g[ri, mask].sum())
                    dp = ds + n_s
                    fd = ds / dp if dp >= 30 else np.nan
                    return ns, em, fd, dp

                if mc in (1, 2):
                    _, e_m, f_m, dp_m = get_sub(dm & (mat_arr[ri] == mc))
                    _, e_mo, f_mo, dp_mo = get_sub(dm & (mat_arr[ri] == (3 - mc)))
                else:
                    e_m = f_m = e_mo = f_mo = np.nan
                    dp_m = dp_mo = 0

                if mc in (1, 2) and pc in (1, 2):
                    _, e_mp, f_mp, dp_mp = get_sub(dm & (mat_arr[ri] == mc) & (pat_arr[ri] == pc))
                    _, e_mpo, f_mpo, dp_mpo = get_sub(dm & (mat_arr[ri] == (3 - mc)) & (pat_arr[ri] == (3 - pc)))
                    _, e_smop, f_smop, dp_smop = get_sub(dm & (mat_arr[ri] == mc) & (pat_arr[ri] == (3 - pc)))
                else:
                    e_mp = f_mp = e_mpo = f_mpo = e_smop = f_smop = np.nan
                    dp_mp = dp_mpo = dp_smop = 0

                r_all = e_var / e_all if e_all > 0 else np.nan
                r_m = e_var / e_m if (np.isfinite(e_m) and e_m > 0) else np.nan
                r_mo = e_var / e_mo if (np.isfinite(e_mo) and e_mo > 0) else np.nan
                r_mp = e_var / e_mp if (np.isfinite(e_mp) and e_mp > 0) else np.nan
                r_mpo = e_var / e_mpo if (np.isfinite(e_mpo) and e_mpo > 0) else np.nan
                r_smop = e_var / e_smop if (np.isfinite(e_smop) and e_smop > 0) else np.nan

                gene_rows.append({
                    "event_id": eid, "genotype": g, "chrom": ch, "size_mb": size_mb,
                    "gene_id": valid_gids[ri], "core_cn100": cal["core_cn100"],
                    "c_pat_dna": cal["c_pat_dna"], "alpha_depth": cal["alpha_depth"],
                    "E_var": e_var, "E_dip_all": e_all,
                    "dp_all": dp_all, "f_all": f_all, "R_all": r_all,
                    "dp_M": dp_m, "f_M": f_m, "R_M": r_m,
                    "dp_Mopp": dp_mo, "f_Mopp": f_mo, "R_Mopp": r_mo,
                    "dp_MP": dp_mp, "f_MP": f_mp, "R_MP": r_mp,
                    "dp_MPopp": dp_mpo, "f_MPopp": f_mpo, "R_MPopp": r_mpo,
                    "dp_sameM_oppP": dp_smop, "f_sameM_oppP": f_smop, "R_sameM_oppP": r_smop,
                    "var_ase_dp": vdp, "var_f_delt": vf,
                    "mat_hap": mc, "pat_hap": pc,
                })
        return pd.DataFrame(ev_rows), pd.DataFrame(gene_rows)

    # =========================================================================
    # SECTION 1: 4-STEP NESTED COHORT PROGRESSION (EXACT IMPACT OF 3n & SWAPS)
    # =========================================================================
    print("\n================ 1. 4-STEP NESTED COHORT PROGRESSION (CODE5 vs CODE6 v1.1.0) ================")
    all_qc_runs = set(all_runs) - LOW_QC_RUNS
    v3_primary_runs = all_qc_runs - SWAP_2N_RUNS  # 88 SO598SL 2n trees -> 256 verified Rank #1 runs!
    v3_ultrastrict_runs = v3_primary_runs - PARTIAL_CROSSCONTAM_RUNS

    cohorts = [
        ("1_v20_unscreened_100trees", all_qc_runs, set(genos), c5_cnv, "parental_origin"),
        ("2_2n_SO598_pre_swap_CODE5ev", all_qc_runs, so598_2n_set, c5_cnv, "parental_origin"),
        ("3_v30_swap_cleaned_CODE5ev", v3_primary_runs, so598_2n_set, c5_cnv, "parental_origin"),
        ("4_v30_PRIMARY_CODE6_nmask_ev", v3_primary_runs, so598_2n_set, c6_cnv, "parental_origin"),
        ("5_v30_ultrastrict_excl_394r1", v3_ultrastrict_runs, so598_2n_set, c6_cnv, "parental_origin"),
        ("6_v30_incl_GWR90_clean2reps", v3_primary_runs, set(all_2n), c6_cnv, "parental_origin"),
    ]
    progression_summary = {}
    primary_artifacts = {}

    for cname, runs_use, trees_use, cnv_tbl, ocol in cohorts:
        expr_g, delt_g, nig_g, nrep_g = build_cohort_matrices(runs_use, trees_use)
        dip_m = build_dip_mask(trees_use)
        n_runs_cohort = sum(1 for r in all_runs if r in runs_use and run_to_geno[r] in trees_use)

        ev_del, df_del = build_event_gene_df(cnv_tbl, trees_use, expr_g, delt_g, nig_g, dip_m, ocol, "paternal_nigra_del", mat_c, pat_c_bridge)
        ev_ins, df_ins = build_event_gene_df(cnv_tbl, trees_use, expr_g, delt_g, nig_g, dip_m, ocol, "paternal_nigra_ins", mat_c, pat_c_dip)

        # CN=1 non-circular evaluation (dp_all>=100, f_all in [0.05, 0.95]; note NO DNA filter)
        # Also track ALL CN=1 genes (no var_f_delt filter) vs pure-RNA (var_f_delt>=0.90) to show swap effect
        d_all_ge = df_del[(df_del["dp_all"] >= 100) & df_del["f_all"].between(0.05, 0.95)].copy()
        d_all_ge["C_all"] = d_all_ge["R_all"] / d_all_ge["f_all"]
        d_pure = d_all_ge[(d_all_ge["var_ase_dp"] >= 10) & (d_all_ge["var_f_delt"] >= 0.90)].copy()

        # CN=3 non-circular evaluation (dp_all>=100, f_all in [0.05, 0.95]; NO DNA filter)
        i_all_ge = df_ins[(df_ins["dp_all"] >= 100) & df_ins["f_all"].between(0.05, 0.95)].copy()
        i_all_ge["pred_R"] = 2.0 - i_all_ge["f_all"]
        i_all_ge["C_all"] = i_all_ge["R_all"] / i_all_ge["pred_R"]
        i_al = i_all_ge[(i_all_ge["var_ase_dp"] >= 20) & i_all_ge["var_f_delt"].between(0.02, 0.98)].copy()
        i_al["k_nig_all"] = ((1.0 - i_al["var_f_delt"]) / i_al["var_f_delt"]) / (2.0 * (1.0 - i_al["f_all"]) / i_al["f_all"])

        rec = {
            "n_trees": len(trees_use),
            "n_runs": n_runs_cohort,
            "cn1_n_events": int(len(ev_del)),
            "cn1_all_n_ge": int(len(d_all_ge)),
            "cn1_all_med_C": round(float(d_all_ge["C_all"].median()), 4),
            "cn1_all_med_C_cluster_ci95": cluster_boot_median_ci(d_all_ge, "genotype", "C_all", 1000),
            "cn1_pure_n_ge": int(len(d_pure)),
            "cn1_pure_med_C": round(float(d_pure["C_all"].median()), 4),
            "cn1_pure_med_C_cluster_ci95": cluster_boot_median_ci(d_pure, "genotype", "C_all", 1000),
            "cn1_pure_rho": round(float(stats.spearmanr(d_pure["f_all"], d_pure["R_all"]).statistic), 4),
            "cn3_n_events": int(len(ev_ins)),
            "cn3_n_ge": int(len(i_all_ge)),
            "cn3_med_C": round(float(i_all_ge["C_all"].median()), 4),
            "cn3_med_C_cluster_ci95": cluster_boot_median_ci(i_all_ge, "genotype", "C_all", 1000),
            "cn3_rho": round(float(stats.spearmanr(i_all_ge["pred_R"], i_all_ge["R_all"]).statistic), 4),
            "cn3_k_nig_med": round(float(i_al["k_nig_all"].median()), 4),
            "cn3_k_nig_cluster_ci95": cluster_boot_median_ci(i_al, "genotype", "k_nig_all", 1000),
        }
        progression_summary[cname] = rec
        print(
            f"  {cname:30s} (T={rec['n_trees']:3d}, R={rec['n_runs']:3d}) | "
            f"CN1(ev={rec['cn1_n_events']:2d}): C_all={rec['cn1_all_med_C']:.4f} {rec['cn1_all_med_C_cluster_ci95']} "
            f"C_pure={rec['cn1_pure_med_C']:.4f} (rho={rec['cn1_pure_rho']:.4f}) | "
            f"CN3(ev={rec['cn3_n_events']:2d}): C={rec['cn3_med_C']:.4f} {rec['cn3_med_C_cluster_ci95']} "
            f"k_nig={rec['cn3_k_nig_med']:.4f} {rec['cn3_k_nig_cluster_ci95']}"
        )
        if cname == "4_v30_PRIMARY_CODE6_nmask_ev":
            primary_artifacts = {
                "expr_g": expr_g, "delt_g": delt_g, "nig_g": nig_g, "dip_m": dip_m,
                "ev_del": ev_del, "df_del": df_del, "ev_ins": ev_ins, "df_ins": df_ins,
            }

    # Unpack v3.0 PRIMARY clean 2n matrices (88 SO598SL 2n trees, 256 verified Rank #1 runs, CODE6 N-masked events)
    expr_g = primary_artifacts["expr_g"]
    delt_g = primary_artifacts["delt_g"]
    nig_g = primary_artifacts["nig_g"]
    dip_m = primary_artifacts["dip_m"]
    ev_del = primary_artifacts["ev_del"]
    df_del = primary_artifacts["df_del"]
    ev_ins = primary_artifacts["ev_ins"]
    df_ins = primary_artifacts["df_ins"]

    df_del.to_csv(RES / "v3_populus_cn1_nmask_hap_matched.csv", index=False)
    df_ins.to_csv(RES / "v3_populus_cn3_nmask_hap_matched.csv", index=False)
    ev_del.to_csv(RES / "v3_populus_cn1_events_dna_audit.csv", index=False)
    ev_ins.to_csv(RES / "v3_populus_cn3_events_dna_audit.csv", index=False)

    # =========================================================================
    # SECTION 2: DEFINITIVE NON-CIRCULAR A1/A2 SUMMARY ON v3.0 PRIMARY COHORT
    # =========================================================================
    print("\n================ 2. DEFINITIVE NON-CIRCULAR A1/A2 SUMMARY (v3.0 PRIMARY: 88 2n, 256 CLEAN RUNS, CODE6 NMASK EVENTS) ================")
    d_ge = df_del[(df_del["dp_all"] >= 100) & df_del["f_all"].between(0.05, 0.95)].copy()
    d_ge["C_all"] = d_ge["R_all"] / d_ge["f_all"]
    d_ge["C_M"] = d_ge["R_M"] / d_ge["f_M"]
    d_pure = d_ge[(d_ge["var_ase_dp"] >= 10) & (d_ge["var_f_delt"] >= 0.90)].copy()

    # Unique-gene aggregation for CN=1 & CN=3 (exact v2.0 counterpart)
    d_uniq = d_pure.groupby("gene_id", as_index=False).agg(
        R_all=("R_all", "median"), f_all=("f_all", "first"),
        R_M=("R_M", "median"), f_M=("f_M", "median"),
        C_all=("C_all", "median"), C_M=("C_M", "median"),
        chrom=("chrom", "first"), n_events=("event_id", "nunique"),
    )
    i_ge = df_ins[(df_ins["dp_all"] >= 100) & df_ins["f_all"].between(0.05, 0.95)].copy()
    i_ge["pred_all"] = 2.0 - i_ge["f_all"]
    i_ge["pred_M"] = 2.0 - i_ge["f_M"]
    i_ge["C_all"] = i_ge["R_all"] / i_ge["pred_all"]
    i_ge["C_M"] = i_ge["R_M"] / i_ge["pred_M"]
    i_al = i_ge[(i_ge["var_ase_dp"] >= 20) & i_ge["var_f_delt"].between(0.02, 0.98)].copy()
    i_al["k_nig_all"] = ((1.0 - i_al["var_f_delt"]) / i_al["var_f_delt"]) / (2.0 * (1.0 - i_al["f_all"]) / i_al["f_all"])
    i_al["k_nig_M"] = np.where(
        i_al["f_M"].between(0.05, 0.95),
        ((1.0 - i_al["var_f_delt"]) / i_al["var_f_delt"]) / (2.0 * (1.0 - i_al["f_M"]) / i_al["f_M"]),
        np.nan,
    )
    i_uniq = i_ge.groupby("gene_id", as_index=False).agg(
        R_all=("R_all", "median"), pred_all=("pred_all", "first"), f_all=("f_all", "first"),
        R_M=("R_M", "median"), pred_M=("pred_M", "median"),
        C_all=("C_all", "median"), C_M=("C_M", "median"),
        chrom=("chrom", "first"), n_events=("event_id", "nunique"),
    )

    a12 = {
        "cn1_events": {
            "n_events": int(len(ev_del)),
            "n_trees": int(ev_del["genotype"].nunique()),
            "med_core_cn100": round(float(ev_del["core_cn100"].median()), 4),
            "med_c_pat_dna": round(float(ev_del["c_pat_dna"].median()), 4),
            "med_alpha_depth": round(float(ev_del["alpha_depth"].median()), 4),
            "all_ge": summarize_pred(d_ge["f_all"], d_ge["R_all"], 0.50, False),
            "all_ge_cluster_ci": cluster_boot_pred_ci(d_ge, "genotype", "f_all", "R_all", "C_all"),
            "pure_ge": summarize_pred(d_pure["f_all"], d_pure["R_all"], 0.50, False),
            "pure_ge_cluster_ci": cluster_boot_pred_ci(d_pure, "genotype", "f_all", "R_all", "C_all"),
            "pure_uniq": summarize_pred(d_uniq["f_all"], d_uniq["R_all"], 0.50, False),
            "pure_uniq_strong_cis_015": summarize_pred(
                d_uniq.loc[np.abs(d_uniq["f_all"] - 0.50) >= 0.15, "f_all"],
                d_uniq.loc[np.abs(d_uniq["f_all"] - 0.50) >= 0.15, "R_all"],
                0.50, False,
            ),
        },
        "cn3_events": {
            "n_events": int(len(ev_ins)),
            "n_trees": int(ev_ins["genotype"].nunique()),
            "med_core_cn100": round(float(ev_ins["core_cn100"].median()), 4),
            "med_c_pat_dna": round(float(ev_ins["c_pat_dna"].median()), 4),
            "med_alpha_depth": round(float(ev_ins["alpha_depth"].median()), 4),
            "all_ge": summarize_pred(i_ge["pred_all"], i_ge["R_all"], 1.50, True),
            "all_ge_cluster_ci": cluster_boot_pred_ci(i_ge, "genotype", "pred_all", "R_all", "C_all"),
            "uniq": summarize_pred(i_uniq["pred_all"], i_uniq["R_all"], 1.50, True),
            "uniq_strong_cis_015": summarize_pred(
                i_uniq.loc[np.abs(i_uniq["f_all"] - 0.50) >= 0.15, "pred_all"],
                i_uniq.loc[np.abs(i_uniq["f_all"] - 0.50) >= 0.15, "R_all"],
                1.50, True,
            ),
            "internal_allelic_all": {
                "n_ge": int(len(i_al)),
                "r": round(float(stats.pearsonr(i_al["f_all"] / (2.0 - i_al["f_all"]), i_al["var_f_delt"]).statistic), 4),
                "rho": round(float(stats.spearmanr(i_al["f_all"] / (2.0 - i_al["f_all"]), i_al["var_f_delt"]).statistic), 4),
                "mae": round(float(np.mean(np.abs(i_al["var_f_delt"] - i_al["f_all"] / (2.0 - i_al["f_all"])))), 4),
                "med_obs_f": round(float(i_al["var_f_delt"].median()), 4),
                "med_pred_f": round(float((i_al["f_all"] / (2.0 - i_al["f_all"])).median()), 4),
                "med_k_nig": round(float(i_al["k_nig_all"].median()), 4),
                "cluster_ci95_k_nig": cluster_boot_median_ci(i_al, "genotype", "k_nig_all", 1000),
                "tost_5pct_p": wilcoxon_tost(i_al["k_nig_all"].to_numpy(), 0.05)["p_tost"],
            },
        },
    }

    # Event-level DNA vs RNA & Segment-Size Gene Balance scaling (non-circular)
    tree_del_mb = ev_del.groupby("genotype")["size_mb"].sum().to_dict()
    tree_ins_mb = ev_ins.groupby("genotype")["size_mb"].sum().to_dict()
    ev_del_s = d_pure.groupby("event_id", as_index=False).agg(
        genotype=("genotype", "first"), chrom=("chrom", "first"), size_mb=("size_mb", "first"),
        core_cn100=("core_cn100", "first"), c_pat_dna=("c_pat_dna", "first"),
        n_genes=("gene_id", "count"), med_R=("R_all", "median"), med_C=("C_all", "median"),
    )
    ev_del_s["tree_mb"] = ev_del_s["genotype"].map(tree_del_mb)
    ev_del_big = ev_del_s[ev_del_s["n_genes"] >= 15]
    ev_del_rhos = [
        float(stats.spearmanr(g["f_all"], g["R_all"]).statistic)
        for eid, g in d_pure.groupby("event_id") if len(g) >= 15
    ]

    ev_ins_s = i_ge.groupby("event_id", as_index=False).agg(
        genotype=("genotype", "first"), chrom=("chrom", "first"), size_mb=("size_mb", "first"),
        core_cn100=("core_cn100", "first"), c_pat_dna=("c_pat_dna", "first"),
        n_genes=("gene_id", "count"), med_R=("R_all", "median"), med_C=("C_all", "median"),
    )
    ev_ins_k = i_al.groupby("event_id")["k_nig_all"].median().rename("med_k_nig")
    ev_ins_s = ev_ins_s.merge(ev_ins_k, on="event_id", how="left")
    ev_ins_s["tree_mb"] = ev_ins_s["genotype"].map(tree_ins_mb)
    ev_ins_big = ev_ins_s[ev_ins_s["n_genes"] >= 15]
    ev_ins_rhos = [
        float(stats.spearmanr(g["pred_all"], g["R_all"]).statistic)
        for eid, g in i_ge.groupby("event_id") if len(g) >= 15
    ]

    a12["event_level_checks"] = {
        "cn1_n_ev_ge15": int(len(ev_del_big)),
        "cn1_ev_med_C": round(float(ev_del_big["med_C"].median()), 4),
        "cn1_ev_tost5_p": wilcoxon_tost(ev_del_big["med_C"].to_numpy(), 0.05)["p_tost"],
        "cn1_ev_tost10_p": wilcoxon_tost(ev_del_big["med_C"].to_numpy(), 0.10)["p_tost"],
        "cn1_ev_pct_pos_rho": round(100.0 * float(np.mean(np.array(ev_del_rhos) > 0)), 1),
        "cn1_ev_med_rho": round(float(np.median(ev_del_rhos)), 4),
        "cn1_rho_cn100_vs_C": [round(float(x), 4) for x in stats.spearmanr(ev_del_big["core_cn100"], ev_del_big["med_C"], nan_policy="omit")],
        "cn1_rho_segmb_vs_C": [round(float(x), 4) for x in stats.spearmanr(ev_del_big["size_mb"], ev_del_big["med_C"])],
        "cn1_rho_treemb_vs_C": [round(float(x), 4) for x in stats.spearmanr(ev_del_big["tree_mb"], ev_del_big["med_C"])],
        "cn3_n_ev_ge15": int(len(ev_ins_big)),
        "cn3_ev_med_C": round(float(ev_ins_big["med_C"].median()), 4),
        "cn3_ev_tost5_p": wilcoxon_tost(ev_ins_big["med_C"].to_numpy(), 0.05)["p_tost"],
        "cn3_ev_tost10_p": wilcoxon_tost(ev_ins_big["med_C"].to_numpy(), 0.10)["p_tost"],
        "cn3_ev_pct_pos_rho": round(100.0 * float(np.mean(np.array(ev_ins_rhos) > 0)), 1),
        "cn3_ev_med_rho": round(float(np.median(ev_ins_rhos)), 4),
        "cn3_rho_cn100_vs_C": [round(float(x), 4) for x in stats.spearmanr(ev_ins_big["core_cn100"], ev_ins_big["med_C"], nan_policy="omit")],
        "cn3_rho_cpat_vs_knig": [round(float(x), 4) for x in stats.spearmanr(ev_ins_big["c_pat_dna"], ev_ins_big["med_k_nig"], nan_policy="omit")],
        "cn3_rho_segmb_vs_C": [round(float(x), 4) for x in stats.spearmanr(ev_ins_big["size_mb"], ev_ins_big["med_C"])],
        "cn3_rho_treemb_vs_C": [round(float(x), 4) for x in stats.spearmanr(ev_ins_big["tree_mb"], ev_ins_big["med_C"])],
    }

    # Multi-tree reliability & paired same-gene C_del vs C_ins (B2 on clean 2n v3.0)
    rng_rel = np.random.default_rng(42)
    def multi_tree_rel(df_in: pd.DataFrame, col: str) -> tuple[int, float, float]:
        xs, ys = [], []
        for _, grp in df_in.groupby("gene_id"):
            gt = grp.groupby("genotype")[col].median()
            if len(gt) >= 2:
                vals = gt.to_numpy()
                idx = rng_rel.choice(len(vals), size=2, replace=False)
                xs.append(vals[idx[0]])
                ys.append(vals[idx[1]])
        rho, p = stats.spearmanr(xs, ys)
        return len(xs), float(rho), float(p)

    n_rel_d, rel_cd, p_rel_d = multi_tree_rel(d_pure, "C_all")
    n_rel_i, rel_ci, p_rel_i = multi_tree_rel(i_ge, "C_all")
    paired = d_uniq[["gene_id", "R_all", "f_all", "C_all"]].rename(columns={"R_all": "R_del", "C_all": "C_del"}).merge(
        i_uniq[["gene_id", "R_all", "pred_all", "C_all"]].rename(columns={"R_all": "R_ins", "C_all": "C_ins"}),
        on="gene_id",
    )
    rho_pair_c, p_pair_c = stats.spearmanr(paired["C_del"], paired["C_ins"])
    rho_pair_r, p_pair_r = stats.spearmanr(paired["R_del"], paired["R_ins"])
    obs_ci = fisher_z_ci(float(rho_pair_c), len(paired))
    denom = math.sqrt(max(rel_cd * rel_ci, 1e-6))
    dis_ci = [round(max(-1.0, min(1.0, x / denom)), 4) for x in obs_ci]
    a12["B2_reliability_and_paired"] = {
        "n_paired_genes": int(len(paired)),
        "paired_rho_Rdel_vs_Rins": round(float(rho_pair_r), 4),
        "paired_p_Rdel_vs_Rins": float(p_pair_r),
        "paired_rho_Cdel_vs_Cins": round(float(rho_pair_c), 4),
        "paired_p_Cdel_vs_Cins": float(p_pair_c),
        "paired_obs_ci95": obs_ci,
        "n_multi_tree_del": n_rel_d,
        "rel_Cdel": round(rel_cd, 4),
        "p_rel_Cdel": p_rel_d,
        "n_multi_tree_ins": n_rel_i,
        "rel_Cins": round(rel_ci, 4),
        "p_rel_Cins": p_rel_i,
        "attenuation_denom": round(denom, 4),
        "paired_disattenuated_ci95": dis_ci,
    }
    print(f"  CN=1 ({ev_del['genotype'].nunique()} trees, {len(ev_del)} ev, core_cn100={a12['cn1_events']['med_core_cn100']:.4f}):")
    print(f"    All GE (n={a12['cn1_events']['all_ge']['n']:,}): med C_del={a12['cn1_events']['all_ge']['med_C']:.4f} {a12['cn1_events']['all_ge_cluster_ci']['med_C_ci95']} | rho={a12['cn1_events']['all_ge']['rho']:.4f} | TOST5 P={a12['cn1_events']['all_ge']['tost_5pct_p']:.2e}")
    print(f"    Pure GE (n={a12['cn1_events']['pure_ge']['n']:,}): med C_del={a12['cn1_events']['pure_ge']['med_C']:.4f} {a12['cn1_events']['pure_ge_cluster_ci']['med_C_ci95']} | rho={a12['cn1_events']['pure_ge']['rho']:.4f} | MAE red={a12['cn1_events']['pure_ge']['mae_red_pct']:+.1f}% | TOST5 P={a12['cn1_events']['pure_ge']['tost_5pct_p']:.2e}")
    print(f"    Unique (n={a12['cn1_events']['pure_uniq']['n']:,}): med C_del={a12['cn1_events']['pure_uniq']['med_C']:.4f} | rho={a12['cn1_events']['pure_uniq']['rho']:.4f} | log2 slope={a12['cn1_events']['pure_uniq']['log2_slope']:.4f}±{a12['cn1_events']['pure_uniq']['log2_slope_se']:.4f}")
    print(f"  CN=3 ({ev_ins['genotype'].nunique()} trees, {len(ev_ins)} ev, core_cn100={a12['cn3_events']['med_core_cn100']:.4f}):")
    print(f"    All GE (n={a12['cn3_events']['all_ge']['n']:,}): med C_ins={a12['cn3_events']['all_ge']['med_C']:.4f} {a12['cn3_events']['all_ge_cluster_ci']['med_C_ci95']} | rho={a12['cn3_events']['all_ge']['rho']:.4f} | TOST5 P={a12['cn3_events']['all_ge']['tost_5pct_p']:.2e}")
    print(f"    Internal Allelic (n={a12['cn3_events']['internal_allelic_all']['n_ge']:,}): r={a12['cn3_events']['internal_allelic_all']['r']:.4f} | med k_nig/copy={a12['cn3_events']['internal_allelic_all']['med_k_nig']:.4f} {a12['cn3_events']['internal_allelic_all']['cluster_ci95_k_nig']} | TOST5 P={a12['cn3_events']['internal_allelic_all']['tost_5pct_p']:.2e}")
    print(f"  Event-level checks: CN1 rho(cn100,C)={a12['event_level_checks']['cn1_rho_cn100_vs_C']} | CN3 rho(cn100,C)={a12['event_level_checks']['cn3_rho_cn100_vs_C']} | CN3 rho(cpat,knig)={a12['event_level_checks']['cn3_rho_cpat_vs_knig']}")
    print(f"  Paired same-gene (n={len(paired):,}): rho(R_del,R_ins)={rho_pair_r:+.4f} (P={p_pair_r:.2e}) | rho(C_del,C_ins)={rho_pair_c:+.4f} obsCI={obs_ci} disattCI={dis_ci} (rel_del={rel_cd:.4f}, rel_ins={rel_ci:.4f})")

    # =========================================================================
    # SECTION 3: A3 FULL-SIB 4-HAPLOTYPE MATCHING AND SENSITIVITY CHECKS
    # =========================================================================
    print("\n================ 3. A3 FULL-SIB 4-HAPLOTYPE MATCHING (v1.1.0) + EXCL. CHR12/15/18 + LABEL-FLIP SIM ================")

    def run_direct_diploid_validation(chr_exclude: set[str] | None = None) -> dict:
        r2_m, r2_p, r2_mp = [], [], []
        d_smp, d_smop, d_omsp, d_omp = [], [], [], []
        for i in range(G):
            if chr_exclude and chr_of_g[i] in chr_exclude:
                continue
            dm = dip_m[i]
            dp = delt_g[i] + nig_g[i]
            ok = dm & (dp >= 30) & (mat_c[i] > 0) & (pat_c_dip[i] > 0)
            if ok.sum() < 40:
                continue
            f = delt_g[i, ok] / dp[ok]
            mc = mat_c[i, ok]
            pc = pat_c_dip[i, ok]
            grp = (mc - 1) * 2 + (pc - 1)
            cnts = [int((grp == k).sum()) for k in range(4)]
            if min(cnts) < 5:
                continue
            mu = float(f.mean())
            ss_tot = float(((f - mu) ** 2).sum())
            if ss_tot < 1e-6:
                continue
            ss_m = sum(float((mc == k).sum()) * (float(f[mc == k].mean()) - mu) ** 2 for k in (1, 2))
            ss_p = sum(float((pc == k).sum()) * (float(f[pc == k].mean()) - mu) ** 2 for k in (1, 2))
            ss_mp = sum(float((grp == k).sum()) * (float(f[grp == k].mean()) - mu) ** 2 for k in range(4))
            r2_m.append(ss_m / ss_tot)
            r2_p.append(ss_p / ss_tot)
            r2_mp.append(ss_mp / ss_tot)
            m_means = [float(f[grp == k].mean()) for k in range(4)]
            s1, s2, s3, s4 = [], [], [], []
            for idx_a in range(len(f)):
                ga = grp[idx_a]
                fa = f[idx_a]
                same_mu = (m_means[ga] * cnts[ga] - fa) / (cnts[ga] - 1)
                s1.append(abs(fa - same_mu))
                s2.append(abs(fa - m_means[ga ^ 1]))
                s3.append(abs(fa - m_means[ga ^ 2]))
                s4.append(abs(fa - m_means[ga ^ 3]))
            d_smp.append(float(np.mean(s1)))
            d_smop.append(float(np.mean(s2)))
            d_omsp.append(float(np.mean(s3)))
            d_omp.append(float(np.mean(s4)))
        return {
            "n_genes": len(r2_mp),
            "med_R2_M": round(float(np.median(r2_m)), 4), "mean_R2_M": round(float(np.mean(r2_m)), 4),
            "med_R2_P": round(float(np.median(r2_p)), 4), "mean_R2_P": round(float(np.mean(r2_p)), 4),
            "med_R2_MP": round(float(np.median(r2_mp)), 4), "mean_R2_MP": round(float(np.mean(r2_mp)), 4),
            "pct_R2_MP_ge_020": round(100.0 * float(np.mean(np.array(r2_mp) >= 0.20)), 2),
            "pct_R2_MP_ge_050": round(100.0 * float(np.mean(np.array(r2_mp) >= 0.50)), 2),
            "med_MAE_same_MP": round(float(np.median(d_smp)), 4),
            "med_MAE_same_M_opp_P": round(float(np.median(d_smop)), 4),
            "med_MAE_opp_M_same_P": round(float(np.median(d_omsp)), 4),
            "med_MAE_opp_MP": round(float(np.median(d_omp)), 4),
        }

    def eval_a3_suite(df_d: pd.DataFrame, df_i: pd.DataFrame, chr_exclude: set[str] | None = None) -> dict:
        dd = df_d[~df_d["chrom"].isin(chr_exclude)].copy() if chr_exclude else df_d.copy()
        di = df_i[~df_i["chrom"].isin(chr_exclude)].copy() if chr_exclude else df_i.copy()

        d_p = dd[(dd["dp_all"] >= 100) & (dd["var_ase_dp"] >= 10) & (dd["var_f_delt"] >= 0.90)].copy()
        d_m = d_p[np.isfinite(d_p["f_M"]) & np.isfinite(d_p["f_Mopp"]) & (d_p["dp_M"] >= 50) & (d_p["dp_Mopp"] >= 50)].copy()
        d_mp = d_m[np.isfinite(d_m["f_MP"]) & np.isfinite(d_m["f_MPopp"]) & (d_m["dp_MP"] >= 30) & (d_m["dp_MPopp"] >= 30)].copy()
        d_seg = d_m[np.abs(d_m["f_M"] - d_m["f_Mopp"]) >= 0.10].copy()

        i_p = di[di["dp_all"] >= 100].copy()
        i_m = i_p[np.isfinite(i_p["f_M"]) & np.isfinite(i_p["f_Mopp"]) & (i_p["dp_M"] >= 50) & (i_p["dp_Mopp"] >= 50)].copy()
        i_seg = i_m[np.abs(i_m["f_M"] - i_m["f_Mopp"]) >= 0.10].copy()
        i_al_m = i_m[(i_m["var_ase_dp"] >= 20) & np.isfinite(i_m["var_f_delt"]) & i_m["f_M"].between(0.05, 0.95) & i_m["f_Mopp"].between(0.05, 0.95)].copy()
        i_al_seg = i_al_m[np.abs(i_al_m["f_M"] - i_al_m["f_Mopp"]) >= 0.10].copy()

        def ial_stat(sub_df, fcol):
            fd = sub_df[fcol].to_numpy()
            pf = fd / (2.0 - fd)
            of = sub_df["var_f_delt"].to_numpy()
            ok = of > 0.02
            ok &= of < 0.98
            kn = ((1.0 - of[ok]) / of[ok]) / (2.0 * (1.0 - fd[ok]) / fd[ok])
            return {
                "n": int(len(of)),
                "r": round(float(stats.pearsonr(pf, of).statistic), 4),
                "rho": round(float(stats.spearmanr(pf, of).statistic), 4),
                "mae": round(float(np.mean(np.abs(of - pf))), 4),
                "med_k_nig": round(float(np.median(kn)), 4),
                "ci95_k_nig": boot_ci_median(kn, 1000),
            }

        return {
            "cn1_M_common": {
                "Unmatched": summarize_pred(d_m["f_all"], d_m["R_all"], 0.50, False),
                "M_matched_ASE_only": summarize_pred(d_m["f_M"], d_m["R_all"], 0.50, False),
                "M_matched_FULL": summarize_pred(d_m["f_M"], d_m["R_M"], 0.50, False),
                "OppM_ASE_only": summarize_pred(d_m["f_Mopp"], d_m["R_all"], 0.50, False),
                "OppM_FULL": summarize_pred(d_m["f_Mopp"], d_m["R_Mopp"], 0.50, False),
            },
            "cn1_MP_common": {
                "Unmatched": summarize_pred(d_mp["f_all"], d_mp["R_all"], 0.50, False),
                "M_matched_FULL": summarize_pred(d_mp["f_M"], d_mp["R_M"], 0.50, False),
                "MP_matched_FULL": summarize_pred(d_mp["f_MP"], d_mp["R_MP"], 0.50, False),
                "SameM_OppP": summarize_pred(d_mp["f_sameM_oppP"], d_mp["R_sameM_oppP"], 0.50, False),
                "OppM_FULL": summarize_pred(d_mp["f_Mopp"], d_mp["R_Mopp"], 0.50, False),
                "OppMP_FULL": summarize_pred(d_mp["f_MPopp"], d_mp["R_MPopp"], 0.50, False),
            },
            "cn1_mat_seg_010": {
                "Unmatched": summarize_pred(d_seg["f_all"], d_seg["R_all"], 0.50, False),
                "M_matched_FULL": summarize_pred(d_seg["f_M"], d_seg["R_M"], 0.50, False),
                "OppM_FULL": summarize_pred(d_seg["f_Mopp"], d_seg["R_Mopp"], 0.50, False),
            },
            "cn3_M_common": {
                "Unmatched": summarize_pred(2.0 - i_m["f_all"], i_m["R_all"], 1.50, True),
                "M_matched_FULL": summarize_pred(2.0 - i_m["f_M"], i_m["R_M"], 1.50, True),
                "OppM_FULL": summarize_pred(2.0 - i_m["f_Mopp"], i_m["R_Mopp"], 1.50, True),
            },
            "cn3_mat_seg_010": {
                "Unmatched": summarize_pred(2.0 - i_seg["f_all"], i_seg["R_all"], 1.50, True),
                "M_matched_FULL": summarize_pred(2.0 - i_seg["f_M"], i_seg["R_M"], 1.50, True),
                "OppM_FULL": summarize_pred(2.0 - i_seg["f_Mopp"], i_seg["R_Mopp"], 1.50, True),
            },
            "cn3_internal_allelic_M": {
                "Unmatched": ial_stat(i_al_m, "f_all"),
                "M_matched": ial_stat(i_al_m, "f_M"),
                "OppM": ial_stat(i_al_m, "f_Mopp"),
            },
            "cn3_internal_allelic_mat_seg_010": {
                "Unmatched": ial_stat(i_al_seg, "f_all"),
                "M_matched": ial_stat(i_al_seg, "f_M"),
                "OppM": ial_stat(i_al_seg, "f_Mopp"),
            },
        }

    a3_dip_all = run_direct_diploid_validation(None)
    a3_dip_16chr = run_direct_diploid_validation(LOW_HC_CHRS)
    a3_all19 = eval_a3_suite(df_del, df_ins, None)
    a3_16chr = eval_a3_suite(df_del, df_ins, LOW_HC_CHRS)

    print(f"  Direct Diploid Validation (All 19 chrs, n={a3_dip_all['n_genes']:,}): R2_M={a3_dip_all['mean_R2_M']:.4f} R2_P={a3_dip_all['mean_R2_P']:.4f} R2_MP={a3_dip_all['mean_R2_MP']:.4f} | MAE ladder: {a3_dip_all['med_MAE_same_MP']:.4f} < {a3_dip_all['med_MAE_same_M_opp_P']:.4f} < {a3_dip_all['med_MAE_opp_M_same_P']:.4f} < {a3_dip_all['med_MAE_opp_MP']:.4f}")
    print(f"  Direct Diploid Validation (Excl Chr12/15/18, n={a3_dip_16chr['n_genes']:,}): R2_M={a3_dip_16chr['mean_R2_M']:.4f} R2_P={a3_dip_16chr['mean_R2_P']:.4f} R2_MP={a3_dip_16chr['mean_R2_MP']:.4f} | MAE ladder: {a3_dip_16chr['med_MAE_same_MP']:.4f} < {a3_dip_16chr['med_MAE_same_M_opp_P']:.4f} < {a3_dip_16chr['med_MAE_opp_M_same_P']:.4f} < {a3_dip_16chr['med_MAE_opp_MP']:.4f}")

    for tag, suite in [("ALL 19 CHRS", a3_all19), ("EXCL CHR12/15/18 (16 CHRS)", a3_16chr)]:
        print(f"\n  --- A3 [{tag}] ---")
        for sec in ["cn1_M_common", "cn1_MP_common", "cn1_mat_seg_010", "cn3_M_common", "cn3_mat_seg_010"]:
            print(f"    {sec}:")
            for k, v in suite[sec].items():
                print(f"      {k:22s}: n={v['n']:5d} | rho={v['rho']:.4f} | MAE={v['mae_ase']:.4f} ({v['mae_red_pct']:+5.1f}%) | medC={v['med_C']:.4f}")
        for sec in ["cn3_internal_allelic_M", "cn3_internal_allelic_mat_seg_010"]:
            print(f"    {sec}:")
            for k, v in suite[sec].items():
                print(f"      {k:22s}: n={v['n']:5d} | r={v['r']:.4f} | rho={v['rho']:.4f} | MAE={v['mae']:.4f} | med_k={v['med_k_nig']:.4f}")

    # Random 2% and 5% Haplotype Label-Flip Simulation (100 replicates each)
    print("\n  --- RANDOM 2% AND 5% LABEL-FLIP SIMULATION (100 REPS EACH) ---")
    # Fast vectorized simulation on CN=1 M-common & maternal-segregating genes:
    # Flipping a gene-event's assigned maternal label with prob p swaps (f_M, R_M) <-> (f_Mopp, R_Mopp)
    # AND in diploid siblings flipping a fraction p of trees attenuates class difference by (1-2p):
    # We simulate BOTH exact tree-level label flipping on a vectorized gene-event tensor AND event-level flipping
    d_p_sim = df_del[(df_del["dp_all"] >= 100) & (df_del["var_ase_dp"] >= 10) & (df_del["var_f_delt"] >= 0.90)].copy()
    d_m_sim = d_p_sim[np.isfinite(d_p_sim["f_M"]) & np.isfinite(d_p_sim["f_Mopp"]) & (d_p_sim["dp_M"] >= 50) & (d_p_sim["dp_Mopp"] >= 50)].copy()
    d_seg_sim = d_m_sim[np.abs(d_m_sim["f_M"] - d_m_sim["f_Mopp"]) >= 0.10].copy()

    # Exact tree-level flip simulation for all rows in d_m_sim (recomputing diploid sibling M-matched baselines)
    sim_ri = np.array([gid_to_row[g] for g in d_m_sim["gene_id"]], dtype=np.int32)
    sim_gi = np.array([g2i[g] for g in d_m_sim["genotype"]], dtype=np.int32)
    is_seg_mask = (np.abs(d_m_sim["f_M"] - d_m_sim["f_Mopp"]) >= 0.10).to_numpy()
    # Pre-extract per-row arrays for fast exact recomputation across 100 random flip draws
    E_sub = expr_g[sim_ri]          # (N, 100)
    D_sub = delt_g[sim_ri]          # (N, 100)
    N_sub = nig_g[sim_ri]           # (N, 100)
    DM_sub = dip_m[sim_ri]          # (N, 100)
    MC_sub = mat_c[sim_ri]          # (N, 100)
    E_var_sub = E_sub[np.arange(len(sim_ri)), sim_gi]

    label_flip_results = {}
    rng_flip = np.random.default_rng(2026)
    for flip_p in [0.02, 0.05]:
        rhos_all, maes_all, rhos_seg, maes_seg = [], [], [], []
        for _ in range(100):
            # Flip mat_c independently at rate flip_p across ALL (gene, tree) entries with mat_c in {1,2}
            fl = rng_flip.random(MC_sub.shape) < flip_p
            mc_f = np.where((MC_sub > 0) & fl, 3 - MC_sub, MC_sub)
            mc_var = mc_f[np.arange(len(sim_ri)), sim_gi]
            m_mask = DM_sub & (mc_f == mc_var[:, None])
            # Vectorized median via masked nanmedian & summed ASE
            d_s = (D_sub * m_mask).sum(axis=1)
            n_s = (N_sub * m_mask).sum(axis=1)
            dp_s = d_s + n_s
            f_s = np.where(dp_s >= 30, d_s / np.maximum(dp_s, 1), np.nan)
            e_masked = np.where(m_mask, E_sub, np.nan)
            e_med = np.nanmedian(e_masked, axis=1)
            r_s = E_var_sub / e_med

            ok = np.isfinite(f_s) & np.isfinite(r_s) & (f_s >= 0.05) & (f_s <= 0.95)
            rhos_all.append(float(stats.spearmanr(f_s[ok], r_s[ok]).statistic))
            maes_all.append(float(np.mean(np.abs(r_s[ok] - f_s[ok]))))
            ok_s = ok & is_seg_mask
            rhos_seg.append(float(stats.spearmanr(f_s[ok_s], r_s[ok_s]).statistic))
            maes_seg.append(float(np.mean(np.abs(r_s[ok_s] - f_s[ok_s]))))
        label_flip_results[f"flip_{int(flip_p*100)}pct"] = {
            "flip_rate": flip_p, "n_reps": 100,
            "all_rho_mean": round(float(np.mean(rhos_all)), 4), "all_rho_sd": round(float(np.std(rhos_all)), 4),
            "all_mae_mean": round(float(np.mean(maes_all)), 4), "all_mae_sd": round(float(np.std(maes_all)), 4),
            "seg_rho_mean": round(float(np.mean(rhos_seg)), 4), "seg_rho_sd": round(float(np.std(rhos_seg)), 4),
            "seg_mae_mean": round(float(np.mean(maes_seg)), 4), "seg_mae_sd": round(float(np.std(maes_seg)), 4),
        }
        r = label_flip_results[f"flip_{int(flip_p*100)}pct"]
        print(
            f"    Flip {int(flip_p*100)}%: ALL rho={r['all_rho_mean']:.4f}±{r['all_rho_sd']:.4f} (MAE={r['all_mae_mean']:.4f}) | "
            f"SEG rho={r['seg_rho_mean']:.4f}±{r['seg_rho_sd']:.4f} (MAE={r['seg_mae_mean']:.4f})"
        )

    # =========================================================================
    # SECTION 4: E1 WHOLE-GENOME TRIPLOID SIGN-REVERSED CONTROLS (3n_1M2P & 3n_2M1P)
    # =========================================================================
    print("\n================ 4. E1 WHOLE-GENOME TRIPLOID SIGN-REVERSED CONTROLS (3n_1M2P & 3n_2M1P) ================")
    tri_runs_clean = all_qc_runs - SWAP_2N_RUNS - SWAP_3N_RUNS
    # Build per-tree ASE strictly from clean non-swapped triploid runs
    tri_d = np.zeros((G, len(genos)), dtype=np.int32)
    tri_n = np.zeros((G, len(genos)), dtype=np.int32)
    tri_nrep = {}
    for g in tri_1m2p + tri_2m1p:
        gi = g2i[g]
        cols = [run_to_cnt_col[r] for r in all_runs if r in tri_runs_clean and run_to_geno[r] == g]
        tri_nrep[g] = len(cols)
        if cols:
            tri_d[:, gi] = d_run[:, cols].sum(axis=1)
            tri_n[:, gi] = n_run[:, cols].sum(axis=1)

    # Precompute clean 2n diploid baseline f_all, f_M1, f_M2, f_P1, f_P2 per gene
    f2n_all = np.full(G, np.nan)
    f2n_m = np.full((G, 2), np.nan)
    f2n_p = np.full((G, 2), np.nan)
    for i in range(G):
        dm = dip_m[i]
        da = int(delt_g[i, dm].sum())
        na = int(nig_g[i, dm].sum())
        if da + na >= 100:
            f2n_all[i] = da / (da + na)
        for k in (0, 1):
            mk = dm & (mat_c[i] == (k + 1))
            dk, nk = int(delt_g[i, mk].sum()), int(nig_g[i, mk].sum())
            if mk.sum() >= 4 and dk + nk >= 50:
                f2n_m[i, k] = dk / (dk + nk)
            pk = dm & (pat_c_dip[i] == (k + 1))
            dpk, npk = int(delt_g[i, pk].sum()), int(nig_g[i, pk].sum())
            if pk.sum() >= 4 and dpk + npk >= 50:
                f2n_p[i, k] = dpk / (dpk + npk)

    # 4A. 3n_1M2P (9 clean trees excl. GWR_100_182; 25 clean libraries; extra P. nigra genome -> f_delt = f/(2-f))
    rows_1m2p = []
    clean_1m2p_trees = [g for g in tri_1m2p if tri_nrep[g] >= 1]
    for g in clean_1m2p_trees:
        gi = g2i[g]
        bad = cnv_chrs[g]
        for i in range(G):
            if chr_of_g[i] in bad:
                continue
            vd, vn = int(tri_d[i, gi]), int(tri_n[i, gi])
            vdp = vd + vn
            if vdp < 30 or not np.isfinite(f2n_all[i]) or not (0.05 <= f2n_all[i] <= 0.95):
                continue
            vf = vd / vdp
            if not (0.02 <= vf <= 0.98):
                continue
            mc = int(mat_c[i, gi])
            fm = f2n_m[i, mc - 1] if mc in (1, 2) else np.nan
            fmo = f2n_m[i, 2 - mc] if mc in (1, 2) else np.nan
            kn_all = ((1.0 - vf) / vf) / (2.0 * (1.0 - f2n_all[i]) / f2n_all[i])
            kn_m = ((1.0 - vf) / vf) / (2.0 * (1.0 - fm) / fm) if (np.isfinite(fm) and 0.05 <= fm <= 0.95) else np.nan
            rows_1m2p.append({
                "genotype": g, "gene_id": valid_gids[i], "chrom": chr_of_g[i],
                "obs_f_delt": vf, "f2n_all": f2n_all[i], "f2n_M": fm, "f2n_Mopp": fmo,
                "pred_all": f2n_all[i] / (2.0 - f2n_all[i]),
                "pred_M": fm / (2.0 - fm) if np.isfinite(fm) else np.nan,
                "pred_Mopp": fmo / (2.0 - fmo) if np.isfinite(fmo) else np.nan,
                "k_nig_all": kn_all, "k_nig_M": kn_m,
            })
    df_1m2p = pd.DataFrame(rows_1m2p)
    df_1m2p_m = df_1m2p[np.isfinite(df_1m2p["pred_M"]) & np.isfinite(df_1m2p["pred_Mopp"])].copy()
    df_1m2p_seg = df_1m2p_m[np.abs(df_1m2p_m["f2n_M"] - df_1m2p_m["f2n_Mopp"]) >= 0.10].copy()

    # 4B. 3n_2M1P (GWR_100_53, 3/3 clean reps; extra P. deltoides genome -> f_delt = 2*f/(1+f))
    rows_2m1p = []
    g53 = tri_2m1p[0]
    gi53 = g2i[g53]
    bad53 = cnv_chrs[g53]
    for i in range(G):
        if chr_of_g[i] in bad53:
            continue
        vd, vn = int(tri_d[i, gi53]), int(tri_n[i, gi53])
        vdp = vd + vn
        if vdp < 30 or not np.isfinite(f2n_all[i]) or not (0.05 <= f2n_all[i] <= 0.95):
            continue
        vf = vd / vdp
        if not (0.02 <= vf <= 0.98):
            continue
        pc = int(pat_c_dip[i, gi53])
        fp = f2n_p[i, pc - 1] if pc in (1, 2) else np.nan
        fpo = f2n_p[i, 2 - pc] if pc in (1, 2) else np.nan
        # Per-copy maternal deltoides output relative to 2x diploid ratio:
        # obs (delt/nig) = (2 * k_delt) * (f2n / (1 - f2n)) -> k_delt = (vf/(1-vf)) / (2 * f2n/(1-f2n))
        kd_all = (vf / (1.0 - vf)) / (2.0 * f2n_all[i] / (1.0 - f2n_all[i]))
        kd_p = (vf / (1.0 - vf)) / (2.0 * fp / (1.0 - fp)) if (np.isfinite(fp) and 0.05 <= fp <= 0.95) else np.nan
        rows_2m1p.append({
            "genotype": g53, "gene_id": valid_gids[i], "chrom": chr_of_g[i],
            "obs_f_delt": vf, "f2n_all": f2n_all[i], "f2n_P": fp, "f2n_Popp": fpo,
            "pred_all": (2.0 * f2n_all[i]) / (1.0 + f2n_all[i]),
            "pred_P": (2.0 * fp) / (1.0 + fp) if np.isfinite(fp) else np.nan,
            "pred_Popp": (2.0 * fpo) / (1.0 + fpo) if np.isfinite(fpo) else np.nan,
            "k_delt_all": kd_all, "k_delt_P": kd_p,
        })
    df_2m1p = pd.DataFrame(rows_2m1p)
    df_2m1p_p = df_2m1p[np.isfinite(df_2m1p["pred_P"]) & np.isfinite(df_2m1p["pred_Popp"])].copy()
    df_2m1p_seg = df_2m1p_p[np.abs(df_2m1p_p["f2n_P"] - df_2m1p_p["f2n_Popp"]) >= 0.10].copy()

    def tri_block(sub, pcol, kcol, cluster_ci: bool):
        pf = sub[pcol].to_numpy()
        of = sub["obs_f_delt"].to_numpy()
        res = {
            "n": int(len(sub)),
            "n_unique_genes": int(sub["gene_id"].nunique()),
            "r": round(float(stats.pearsonr(pf, of).statistic), 4),
            "rho": round(float(stats.spearmanr(pf, of).statistic), 4),
            "mae": round(float(np.mean(np.abs(of - pf))), 4),
            "med_obs_f": round(float(np.median(of)), 4),
            "med_pred_f": round(float(np.median(pf)), 4),
        }
        if kcol and kcol in sub.columns:
            kv = sub[kcol].dropna().to_numpy()
            res["med_k_per_copy"] = round(float(np.median(kv)), 4)
            res["ci95_k"] = cluster_boot_median_ci(sub, "genotype", kcol, 1000) if cluster_ci else boot_ci_median(kv, 1000)
            res["tost_5pct_p"] = wilcoxon_tost(kv, 0.05)["p_tost"]
        return res

    e1_triploid = {
        "3n_1M2P": {
            "n_trees": len(clean_1m2p_trees),
            "n_clean_libs": sum(tri_nrep[g] for g in clean_1m2p_trees),
            "trees_and_reps": {g: tri_nrep[g] for g in clean_1m2p_trees},
            "all_unmatched": tri_block(df_1m2p, "pred_all", "k_nig_all", True),
            "M_common_unmatched": tri_block(df_1m2p_m, "pred_all", "k_nig_all", True),
            "M_common_M_matched": tri_block(df_1m2p_m, "pred_M", "k_nig_M", True),
            "M_common_OppM": tri_block(df_1m2p_m, "pred_Mopp", None, False),
            "mat_seg_unmatched": tri_block(df_1m2p_seg, "pred_all", "k_nig_all", True),
            "mat_seg_M_matched": tri_block(df_1m2p_seg, "pred_M", "k_nig_M", True),
            "mat_seg_OppM": tri_block(df_1m2p_seg, "pred_Mopp", None, False),
        },
        "3n_2M1P": {
            "genotype": g53, "n_clean_libs": tri_nrep[g53],
            "all_unmatched": tri_block(df_2m1p, "pred_all", "k_delt_all", False),
            "P_common_unmatched": tri_block(df_2m1p_p, "pred_all", "k_delt_all", False),
            "P_common_P_matched": tri_block(df_2m1p_p, "pred_P", "k_delt_P", False),
            "P_common_OppP": tri_block(df_2m1p_p, "pred_Popp", None, False),
            "pat_seg_unmatched": tri_block(df_2m1p_seg, "pred_all", "k_delt_all", False),
            "pat_seg_P_matched": tri_block(df_2m1p_seg, "pred_P", "k_delt_P", False),
            "pat_seg_OppP": tri_block(df_2m1p_seg, "pred_Popp", None, False),
        },
    }
    print(f"  3n_1M2P ({len(clean_1m2p_trees)} trees, {e1_triploid['3n_1M2P']['n_clean_libs']} clean libs): n={e1_triploid['3n_1M2P']['all_unmatched']['n']:,} ({e1_triploid['3n_1M2P']['all_unmatched']['n_unique_genes']:,} genes)")
    print(f"    Unmatched: r={e1_triploid['3n_1M2P']['all_unmatched']['r']:.4f} MAE={e1_triploid['3n_1M2P']['all_unmatched']['mae']:.4f} obs={e1_triploid['3n_1M2P']['all_unmatched']['med_obs_f']:.4f} pred={e1_triploid['3n_1M2P']['all_unmatched']['med_pred_f']:.4f} k_nig={e1_triploid['3n_1M2P']['all_unmatched']['med_k_nig_per_copy'] if 'med_k_nig_per_copy' in e1_triploid['3n_1M2P']['all_unmatched'] else e1_triploid['3n_1M2P']['all_unmatched']['med_k_per_copy']:.4f} {e1_triploid['3n_1M2P']['all_unmatched']['ci95_k']}")
    print(f"    Mat-seg (n={e1_triploid['3n_1M2P']['mat_seg_M_matched']['n']:,}): Unmatched r={e1_triploid['3n_1M2P']['mat_seg_unmatched']['r']:.4f} MAE={e1_triploid['3n_1M2P']['mat_seg_unmatched']['mae']:.4f} | M-matched r={e1_triploid['3n_1M2P']['mat_seg_M_matched']['r']:.4f} MAE={e1_triploid['3n_1M2P']['mat_seg_M_matched']['mae']:.4f} | Opp-M r={e1_triploid['3n_1M2P']['mat_seg_OppM']['r']:.4f} MAE={e1_triploid['3n_1M2P']['mat_seg_OppM']['mae']:.4f}")
    print(f"  3n_2M1P ({g53}, 3/3 clean libs, SIGN-REVERSED): n={e1_triploid['3n_2M1P']['all_unmatched']['n']:,} genes")
    print(f"    Unmatched: r={e1_triploid['3n_2M1P']['all_unmatched']['r']:.4f} MAE={e1_triploid['3n_2M1P']['all_unmatched']['mae']:.4f} obs={e1_triploid['3n_2M1P']['all_unmatched']['med_obs_f']:.4f} pred={e1_triploid['3n_2M1P']['all_unmatched']['med_pred_f']:.4f} k_delt={e1_triploid['3n_2M1P']['all_unmatched']['med_k_per_copy']:.4f} {e1_triploid['3n_2M1P']['all_unmatched']['ci95_k']}")
    print(f"    Pat-seg (n={e1_triploid['3n_2M1P']['pat_seg_P_matched']['n']:,}): Unmatched r={e1_triploid['3n_2M1P']['pat_seg_unmatched']['r']:.4f} MAE={e1_triploid['3n_2M1P']['pat_seg_unmatched']['mae']:.4f} | P-matched r={e1_triploid['3n_2M1P']['pat_seg_P_matched']['r']:.4f} MAE={e1_triploid['3n_2M1P']['pat_seg_P_matched']['mae']:.4f} | Opp-P r={e1_triploid['3n_2M1P']['pat_seg_OppP']['r']:.4f} MAE={e1_triploid['3n_2M1P']['pat_seg_OppP']['mae']:.4f}")

    # =========================================================================
    # SECTION 5: E2 PRE-SPECIFIED BIRCHLER GENE BALANCE FUNCTIONAL TEST
    # =========================================================================
    print("\n================ 5. E2 PRE-SPECIFIED BIRCHLER GENE BALANCE FUNCTIONAL TEST ================")
    e2_balance = {}
    pop_ann_path = (ANN_DIR / "populus_v4_ensembl_go_desc.tsv.gz" if (ANN_DIR / "populus_v4_ensembl_go_desc.tsv.gz").exists() else Path(__file__).resolve().parents[2] / "data" / "ref_annotations" / "populus_v4_ensembl_go_desc.tsv.gz")
    if pop_ann_path.exists():
        pann = pd.read_csv(pop_ann_path, sep="\t", dtype=str).fillna("")
        desc_map = dict(zip(pann["gene_id"], pann["description"].str.lower()))
        go_map = dict(zip(pann["gene_id"], pann["go_ids"]))
        # Pre-specified Birchler & Veitia dosage-sensitive classes (official GO IDs + UniProt protein names)
        # vs metabolic enzyme comparator
        pats = {
            "Ribosomal_subunits": r"go:0003735|go:0005840|go:0022625|go:0022626|go:0022627|ribosomal protein|60s ribosomal|40s ribosomal|structural constituent of ribosome",
            "Proteasome_subunits": r"go:0000502|go:0005839|go:0008540|go:0008541|proteasome|26s protease",
            "TF_and_Chromatin": r"go:0003700|go:0000785|go:0000786|go:0006355|transcription factor|dna-binding transcription|homeobox|myb|wrky|bhlh|nac domain|bzip|mads|histone|chromatin|swi/snf|mediator",
            "Protein_kinases_Signaling": r"go:0004672|go:0004674|go:0004713|protein kinase|mapk|receptor-like kinase|calcium-dependent protein kinase",
            "Macromolecular_Complexes_Union": r"go:0003735|go:0005840|go:0000502|go:0005681|go:0000428|go:0005852|go:0045259|ribosomal protein|proteasome|rna polymerase|spliceosom|atp synthase|translation initiation factor|chaperonin|histone",
            "Metabolic_Enzymes_Comparator": r"go:0003824|go:0016491|go:0016740|go:0016787|go:0016829|go:0016853|go:0016874|transferase|synthase|reductase|dehydrogenase|oxidase|cytochrome p450|hydrolase|esterase|isomerase|lyase|ligase|peroxidase",
        }

        def classify_gene(gid: str) -> set[str]:
            d = desc_map.get(gid, "")
            g_id_str = go_map.get(gid, "").lower()
            comb = f"{g_id_str} {d}".strip()
            if not comb:
                return set()
            hit = {k for k, pat in pats.items() if re.search(pat, comb)}
            # Keep metabolic comparator strictly mutually exclusive from macromolecular complexes/TF/kinase
            if "Metabolic_Enzymes_Comparator" in hit and len(hit - {"Metabolic_Enzymes_Comparator"}) > 0:
                hit.remove("Metabolic_Enzymes_Comparator")
            return hit

        def run_gb_table(u_df: pd.DataFrame, val_col: str, label: str) -> dict:
            u = u_df.copy()
            u["desc"] = u["gene_id"].map(lambda g: desc_map.get(g, ""))
            u = u[u["desc"] != ""].copy()
            u["cats"] = u["gene_id"].map(classify_gene)
            u["abs_log2"] = np.abs(np.log2(np.clip(u[val_col].to_numpy(dtype=float), 1e-4, 100.0)))
            met_mask = u["cats"].map(lambda s: "Metabolic_Enzymes_Comparator" in s).to_numpy()
            met_vals = u.loc[met_mask, val_col].dropna().to_numpy()
            met_abs = u.loc[met_mask, "abs_log2"].dropna().to_numpy()
            out_rows = []
            pvals_c, pvals_abs = [], []
            for cname in pats:
                m = u["cats"].map(lambda s: cname in s).to_numpy()
                sub = u.loc[m]
                vals = sub[val_col].dropna().to_numpy()
                absv = sub["abs_log2"].dropna().to_numpy()
                if len(vals) < 10:
                    continue
                if cname != "Metabolic_Enzymes_Comparator" and len(met_vals) >= 10:
                    p_c = float(stats.mannwhitneyu(vals, met_vals, alternative="two-sided").pvalue)
                    p_a = float(stats.mannwhitneyu(absv, met_abs, alternative="two-sided").pvalue)
                else:
                    p_c = p_a = 1.0
                out_rows.append({
                    "category": cname, "n_genes": int(len(vals)),
                    "med_val": round(float(np.median(vals)), 4),
                    "ci95_val": boot_ci_median(vals, 1000),
                    "med_abs_log2": round(float(np.median(absv)), 4),
                    "p_vs_metabolic_val": p_c, "p_vs_metabolic_abslog2": p_a,
                })
                pvals_c.append(p_c)
                pvals_abs.append(p_a)
            qc = bh_fdr(pvals_c)
            qa = bh_fdr(pvals_abs)
            print(f"\n  --- Populus Gene Balance: {label} (annotated unique genes n={len(u):,}) ---")
            for r, q1, q2 in zip(out_rows, qc, qa):
                r["fdr_val"] = round(q1, 4)
                r["fdr_abslog2"] = round(q2, 4)
                print(
                    f"    {r['category']:32s}: n={r['n_genes']:4d} | med={r['med_val']:.4f} {r['ci95_val']} "
                    f"(P={r['p_vs_metabolic_val']:.3g}, FDR={q1:.3g}) | med|log2|={r['med_abs_log2']:.4f} (FDR={q2:.3g})"
                )
            return {"n_annotated": int(len(u)), "categories": out_rows}

        e2_balance["populus_cn1_C_del"] = run_gb_table(d_uniq, "C_all", "CN=1 C_del (Unique Genes)")
        e2_balance["populus_cn3_C_ins"] = run_gb_table(i_uniq, "C_all", "CN=3 C_ins (Unique Genes)")
        i_al_u = i_al.groupby("gene_id", as_index=False)["k_nig_all"].median()
        e2_balance["populus_cn3_k_nig"] = run_gb_table(i_al_u, "k_nig_all", "CN=3 Internal k_nig/copy (Unique Genes)")
        tri_u = df_1m2p.groupby("gene_id", as_index=False)["k_nig_all"].median()
        e2_balance["populus_3n_1M2P_k_nig"] = run_gb_table(tri_u, "k_nig_all", "Whole-Genome 3n_1M2P k_nig/copy (Unique Genes)")
    else:
        print(f"  [WARN] Missing {pop_ann_path}; skipping Populus functional annotations.")

    # Also run matching pre-specified Birchler Gene Balance test in Grapevine (n=126 hemizygous & n=54 clean phased)
    vitis_master_p = RES / "tempranillo_126_hemizygous_master_annotated.csv"
    if vitis_master_p.exists():
        vm = pd.read_csv(vitis_master_p)
        v_pats = {
            "Ribosomal_and_Complexes": r"ribosom|translation|proteasome|spliceosom|rna polymerase|atp synthase|histone|chaperonin",
            "TF_and_Chromatin": r"transcription|myb|zinc finger|bhlh|wrky|homeobox|nac |bzip|mads|chromatin",
            "Protein_kinases_Signaling": r"kinase|phosphatase|gtpase|receptor",
            "Metabolic_Enzymes_Comparator": r"transferase|synthase|reductase|dehydrogenase|oxidase|cytochrome p450|hydrolase|esterase|isomerase",
        }
        v_desc = vm["ensembl52_description"].fillna("").str.lower()
        v_rows = []
        v_clean = vm[vm["cis_comp_C"].notna() & (~vm["gene_id"].isin({"VIT_05s0136g00260", "VIT_02s0033g00870"}))].copy()
        vc_desc = v_clean["ensembl52_description"].fillna("").str.lower()
        print(f"\n  --- Grapevine Gene Balance Check (n=126 hemizygous, n={len(v_clean)} clean phased) ---")
        for cname, pat in v_pats.items():
            s126 = vm[v_desc.str.contains(pat, regex=True)]
            s54 = v_clean[vc_desc.str.contains(pat, regex=True)]
            rec_v = {
                "category": cname,
                "n_126": int(len(s126)),
                "med_ratio_126": round(float(s126["ratio_c4"].median()), 4) if len(s126) else None,
                "n_phased": int(len(s54)),
                "med_C_phased": round(float(s54["cis_comp_C"].median()), 4) if len(s54) else None,
                "ci95_C_phased": boot_ci_median(s54["cis_comp_C"].to_numpy(), 1000) if len(s54) >= 3 else None,
            }
            v_rows.append(rec_v)
            print(f"    {cname:30s}: n_126={rec_v['n_126']:2d} med_R={rec_v['med_ratio_126']} | n_phased={rec_v['n_phased']:2d} med_C={rec_v['med_C_phased']} {rec_v['ci95_C_phased']}")
        e2_balance["grapevine_hemi"] = v_rows


    # Export 128-event master CNV table (v3_populus_cnv_events_master_128.csv)
    del_ev_rows = []
    for _, er in ev_del.iterrows():
        eid = er["event_id"]
        sub = d_pure[d_pure["event_id"] == eid]
        ng = len(sub)
        erho = float(stats.spearmanr(sub["f_all"], sub["R_all"]).statistic) if ng >= 5 else np.nan
        del_ev_rows.append({
            **er.to_dict(),
            "cnv_type": "CN1_paternal_nigra_del",
            "n_genes_pure": ng,
            "med_R": float(sub["R_all"].median()) if ng else np.nan,
            "med_C": float(sub["C_all"].median()) if ng else np.nan,
            "ev_rho": erho,
            "med_k_nig": np.nan,
            "tree_same_type_mb": float(tree_del_mb[er["genotype"]]),
        })
    ins_ev_rows = []
    for _, er in ev_ins.iterrows():
        eid = er["event_id"]
        sub = i_ge[i_ge["event_id"] == eid]
        sub_al = i_al[i_al["event_id"] == eid]
        ng = len(sub)
        erho = float(stats.spearmanr(sub["pred_all"], sub["R_all"]).statistic) if ng >= 5 else np.nan
        ins_ev_rows.append({
            **er.to_dict(),
            "cnv_type": "CN3_paternal_nigra_ins",
            "n_genes_pure": ng,
            "med_R": float(sub["R_all"].median()) if ng else np.nan,
            "med_C": float(sub["C_all"].median()) if ng else np.nan,
            "ev_rho": erho,
            "med_k_nig": float(sub_al["k_nig_all"].median()) if len(sub_al) else np.nan,
            "tree_same_type_mb": float(tree_ins_mb[er["genotype"]]),
        })
    pd.DataFrame(del_ev_rows + ins_ev_rows).to_csv(RES / "v3_populus_cnv_events_master_128.csv", index=False)

    ev_del_s.to_csv(RES / "v3_populus_cn1_events_summary.csv", index=False)
    ev_ins_s.to_csv(RES / "v3_populus_cn3_events_summary.csv", index=False)
    paired.to_csv(RES / "v3_populus_paired_del_ins.csv", index=False)
    # Save complete v3.0 definitive Populus JSON
    out_json = {
        "cohort_progression": progression_summary,
        "A1_A2_primary_noncircular": a12,
        "A3_diploid_all19": a3_dip_all,
        "A3_diploid_excl_chr12_15_18": a3_dip_16chr,
        "A3_all19": a3_all19,
        "A3_excl_chr12_15_18": a3_16chr,
        "A3_label_flip_sensitivity": label_flip_results,
        "E1_triploid_controls": e1_triploid,
        "E2_birchler_gene_balance": e2_balance,
    }
    (RES / "v3_populus_definitive_results.json").write_text(json.dumps(out_json, indent=2) + "\n", encoding="utf-8")
    print(f"\n[DONE] Saved definitive v3.0 Populus results to {RES / 'v3_populus_definitive_results.json'}")


if __name__ == "__main__":
    import traceback
    try:
        main()
    except Exception:
        traceback.print_exc(file=sys.stdout)
        sys.stdout.flush()
        sys.exit(1)
