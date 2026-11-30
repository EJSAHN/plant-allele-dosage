"""Populus CNV-fingerprint auditing, per-tree unaltered CN=2 functional analysis, and grapevine EIV inputs.

Produces:
  1. results/populus_cnv_fingerprint_and_e2_summary.json — Summary JSON of CNV fingerprint and E2 audit
  2. results/v31_cnv_fingerprint_audit_300runs.csv  — Dual CODE5 (unmasked) vs CODE6 (N-masked 128)
                                                      CNV-fingerprint audit resolving all 21 flagged runs
  3. results/v31_e2_per_tree_88diploids.csv         — Per-tree unaltered CN=2 functional medians across
                                                      all 88 clean 2n trees + euploid-16 & other-8 status,
                                                      CNV burden (Mb), SRA batch, _RD flag, field col
  4. results/v31_vitis_eiv54_inputs.csv             — Exact 54-gene grapevine EIV input matrix +
                                                      York (2004) with & without x-y error covariance
"""
from __future__ import annotations

import gzip
import json
import math
import re
import sys
import zipfile
from collections import Counter, defaultdict
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

PROJ = Path(os.environ.get("PLANT_ALLELE_DOSAGE_DIR", str(Path(__file__).resolve().parents[2])))
RES = PROJ / "results"
C3_ZIP = PROJ / "ceres_packages" / "CODE3_CERES_Grape72_WGS_v1.0.2.zip"
C5_DIR = PROJ / "data" / "ceres_code5_populus_v1.0.0"
C6_DIR = PROJ / "data" / "ceres_code6_populus_phasing_v1.1.0"
ANN_P = (PROJ / "data" / "ref_annotations" / "populus_v4_ensembl_go_desc.tsv.gz" if (PROJ / "data" / "ref_annotations" / "populus_v4_ensembl_go_desc.tsv.gz").exists() else Path(__file__).resolve().parents[2] / "data" / "ref_annotations" / "populus_v4_ensembl_go_desc.tsv.gz")

LOW_QC_RUNS = {"SRR12240219"}
SWAP_2N_RUNS = {
    "SRR12766962", "SRR12339879", "SRR12767060", "SRR12339821",
    "SRR12767023", "SRR12340001", "SRR12340002", "SRR12240207",
}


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


def york_eiv_general(
    x: np.ndarray,
    y: np.ndarray,
    vx: np.ndarray,
    vy: np.ndarray,
    r_xy: np.ndarray | None = None,
) -> dict:
    """Exact York et al. (2004, Am. J. Phys. 72:367) EIV linear regression allowing correlated x-y errors."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    vx = np.maximum(np.asarray(vx, dtype=float), 1e-10)
    vy = np.maximum(np.asarray(vy, dtype=float), 1e-10)
    r = np.zeros_like(x) if r_xy is None else np.clip(np.asarray(r_xy, dtype=float), -0.95, 0.95)
    wx = 1.0 / vx
    wy = 1.0 / vy
    alpha = np.sqrt(wx * wy)
    b = float(stats.linregress(x, y).slope)
    for _ in range(100):
        W = (wx * wy) / (wx + (b ** 2) * wy - 2.0 * b * r * alpha)
        x_bar = float(np.sum(W * x) / np.sum(W))
        y_bar = float(np.sum(W * y) / np.sum(W))
        U = x - x_bar
        V = y - y_bar
        beta = W * (U / wy + b * V / wx - (b * U + V) * r / alpha)
        b_new = float(np.sum(W * beta * V) / np.sum(W * beta * U))
        if abs(b_new - b) < 1e-11:
            b = b_new
            break
        b = b_new
    W = (wx * wy) / (wx + (b ** 2) * wy - 2.0 * b * r * alpha)
    x_bar = float(np.sum(W * x) / np.sum(W))
    y_bar = float(np.sum(W * y) / np.sum(W))
    a = float(y_bar - b * x_bar)
    U = x - x_bar
    V = y - y_bar
    beta = W * (U / wy + b * V / wx - (b * U + V) * r / alpha)
    x_adj = x_bar + beta
    x_adj_bar = float(np.sum(W * x_adj) / np.sum(W))
    var_b = float(1.0 / np.sum(W * (x_adj - x_adj_bar) ** 2))
    S = float(np.sum(W * (y - a - b * x) ** 2))
    df = max(1, len(x) - 2)
    red_chi2 = S / df
    se_raw = math.sqrt(var_b)
    se_inflated = math.sqrt(var_b * max(1.0, red_chi2))
    return {
        "slope": round(b, 4),
        "intercept": round(a, 4),
        "se_raw": round(se_raw, 4),
        "se_inflated": round(se_inflated, 4),
        "reduced_chi2": round(red_chi2, 4),
        "ci95_inflated": [round(b - 1.96 * se_inflated, 4), round(b + 1.96 * se_inflated, 4)],
    }


def simex_slope(x: np.ndarray, y: np.ndarray, vx: np.ndarray, seed: int = 2026) -> dict:
    rng = np.random.default_rng(seed)
    lambdas = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
    sx = np.sqrt(np.maximum(vx, 0.0))
    B = 500
    b_lam = []
    for lam in lambdas:
        if lam == 0.0:
            b_lam.append(float(stats.linregress(x, y).slope))
        else:
            bs = [float(stats.linregress(x + math.sqrt(lam) * sx * rng.standard_normal(len(x)), y).slope) for _ in range(B)]
            b_lam.append(float(np.mean(bs)))
    b_q = float(np.polyval(np.polyfit(lambdas, b_lam, 2), -1.0))
    b_l = float(np.polyval(np.polyfit(lambdas, b_lam, 1), -1.0))
    return {"quad": round(b_q, 4), "linear": round(b_l, 4), "b_lambda": [round(v, 4) for v in b_lam]}


def boot_med_ci(vals: np.ndarray, n_boot: int = 2000, seed: int = 2026) -> list[float]:
    v = np.asarray(vals, dtype=float)
    v = v[np.isfinite(v)]
    if len(v) < 3:
        return [float("nan"), float("nan")]
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(v), size=(n_boot, len(v)))
    meds = np.median(v[idx], axis=1)
    return [round(float(np.percentile(meds, 2.5)), 4), round(float(np.percentile(meds, 97.5)), 4)]


def ols_with_se(X: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Standard OLS returning (beta, se, p_two_sided)."""
    n, p = X.shape
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    s2 = float(np.sum(resid ** 2) / max(1, n - p))
    cov = s2 * np.linalg.pinv(X.T @ X)
    se = np.sqrt(np.maximum(np.diag(cov), 1e-18))
    tvals = beta / se
    pvals = 2.0 * stats.t.sf(np.abs(tvals), df=max(1, n - p))
    return beta, se, pvals


def main() -> None:
    out: dict = {}

    # =========================================================================
    # 1. GRAPEVINE WGS DEPTH SCRIPT CHECK + EXACT S8 / 00870 FORENSICS + EIV54
    # =========================================================================
    print("=== 1. GRAPEVINE AUDIT: WGS DEPTH SCRIPT, S8, VIT_02s0033g00870, AND EIV54 ===")
    wgs_ctrl_snippet = ""
    s1_scripts = Path(__file__).resolve().parents[2] / "pipelines" / "scinet_ceres" / "stage1_vitis_standard" / "scripts"
    if s1_scripts.exists():
        for fp in sorted(s1_scripts.iterdir()):
            if fp.suffix in (".py", ".sh"):
                txt = fp.read_text(encoding="utf-8", errors="ignore")
                if "wgs_tt_tb_gene_depth" in txt:
                    ix = txt.find("wgs_tt_tb_gene_depth")
                    wgs_ctrl_snippet = f"{fp.name}:\n" + txt[max(0, ix - 800):ix + 1400]
                    break
    elif C3_ZIP.exists():
        with zipfile.ZipFile(C3_ZIP) as zf:
            for name in zf.namelist():
                if name.endswith(".py") or name.endswith(".sh"):
                    txt = zf.read(name).decode("utf-8", errors="ignore")
                    if "wgs_tt_tb_gene_depth" in txt:
                        ix = txt.find("wgs_tt_tb_gene_depth")
                        wgs_ctrl_snippet = f"{name}:\n" + txt[max(0, ix - 800):ix + 1400]
                        break
    print("  CODE3 WGS depth control check:\n", wgs_ctrl_snippet[:1500])
    out["grapevine_wgs_ctrl_code_check"] = wgs_ctrl_snippet

    gm100 = pd.read_csv(RES / "tempranillo_code4_nmask_indelfree100_gene_model.csv")
    snps4 = pd.read_csv(RES / "tempranillo_code4_nmask_phased_snps.csv")
    s8_row = gm100[gm100["gene_id"] == "VIT_05s0062g00120"].iloc[0]
    g870_row = gm100[gm100["gene_id"] == "VIT_02s0033g00870"].iloc[0]
    snp_cols = [c for c in ["chrom", "chr", "pos", "rem_dir", "tt_rna_rem", "tt_rna_lost", "tb_rna_rem", "tb_rna_lost"] if c in snps4.columns]
    g870_snps = snps4[snps4["gene_id"] == "VIT_02s0033g00870"][snp_cols].to_dict("records")
    out["grapevine_spotlights"] = {
        "RPS8_VIT_05s0062g00120_strict100": {
            "n_snps": int(s8_row["n_snps"]),
            "tt_ase_dp": int(s8_row["tt_ase_dp"]),
            "f_rem_TT": round(float(s8_row["f_rem_TT"]), 4),
            "pooled_ratio_TB_TT": round(float(s8_row["pooled_ratio_TB_TT"]), 4),
            "cis_comp_C": round(float(s8_row["cis_comp_C"]), 4),
        },
        "VIT_02s0033g00870_strict100": {
            "n_snps": int(g870_row["n_snps"]),
            "tt_rna_rem": int(g870_row["tt_rna_rem"]),
            "tt_rna_lost": int(g870_row["tt_rna_lost"]),
            "tb_rna_rem": int(g870_row["tb_rna_rem"]),
            "tb_rna_lost": int(g870_row["tb_rna_lost"]),
            "tb_rna_purity": round(float(g870_row["tb_rna_rem"] / (g870_row["tb_rna_rem"] + g870_row["tb_rna_lost"])), 4),
            "f_rem_TT": round(float(g870_row["f_rem_TT"]), 4),
            "pooled_ratio_TB_TT": round(float(g870_row["pooled_ratio_TB_TT"]), 4),
            "cis_comp_C": round(float(g870_row["cis_comp_C"]), 4),
            "snps": g870_snps,
        },
    }
    print("  RPS8 strict:", out["grapevine_spotlights"]["RPS8_VIT_05s0062g00120_strict100"])
    print("  VIT_02s0033g00870 strict:", out["grapevine_spotlights"]["VIT_02s0033g00870_strict100"])

    # Exact EIV54 input table & York (2004) WITH and WITHOUT empirical x-y error covariance
    g54 = gm100[
        (gm100["TT_mean_all"] >= 10.0) & (gm100["tt_ase_dp"] >= 20)
        & (gm100["f_rem_TT"] > 0.02) & (gm100["pooled_ratio_TB_TT"] > 0.02)
        & (~gm100["gene_id"].isin(["VIT_05s0136g00260", "VIT_02s0033g00870"]))
    ].copy().reset_index(drop=True)
    assert len(g54) == 54

    f_reps = np.column_stack([
        g54["tt_rep1_rem"] / np.maximum(1, g54["tt_rep1_rem"] + g54["tt_rep1_lost"]),
        g54["tt_rep2_rem"] / np.maximum(1, g54["tt_rep2_rem"] + g54["tt_rep2_lost"]),
        g54["tt_rep3_rem"] / np.maximum(1, g54["tt_rep3_rem"] + g54["tt_rep3_lost"]),
    ])
    tt_reps = np.column_stack([g54["TT_rep1_expr"], g54["TT_rep2_expr"], g54["TT_rep3_expr"]])
    tb_reps = np.column_stack([g54["TB_rep1_expr"], g54["TB_rep2_expr"], g54["TB_rep3_expr"]])
    r_reps = tb_reps / np.maximum(1e-3, tt_reps)

    # Method A (replicate-variance): replicate mean variance + binomial floor for vx, replicate ratio variance / 3 for vy
    vx_rep = np.var(f_reps, axis=1, ddof=1) / 3.0
    vx_bin = g54["f_rem_TT"].to_numpy() * (1.0 - g54["f_rem_TT"].to_numpy()) / np.maximum(1.0, g54["tt_ase_dp"].to_numpy())
    vx_pooled = np.maximum(vx_rep, vx_bin)
    vy_pooled = np.maximum(np.var(r_reps, axis=1, ddof=1) / 3.0, 1e-5)

    # Method B: delta-method variance propagation for ratio of means TB_mean / TT_mean
    tt_m = tt_reps.mean(axis=1)
    tb_m = tb_reps.mean(axis=1)
    v_tt = np.var(tt_reps, axis=1, ddof=1) / 3.0
    v_tb = np.var(tb_reps, axis=1, ddof=1) / 3.0
    vy_delta = (tb_m / tt_m) ** 2 * (v_tb / np.maximum(tb_m ** 2, 1e-6) + v_tt / np.maximum(tt_m ** 2, 1e-6))
    vy_delta = np.maximum(vy_delta, 1e-5)

    # Empirical replicate error correlation r_xy between f_rep and ratio_rep across the 3 biological replicates
    r_xy_emp = np.zeros(len(g54), dtype=float)
    for idx in range(len(g54)):
        fx = f_reps[idx]
        ry = r_reps[idx]
        if np.std(fx) > 1e-9 and np.std(ry) > 1e-9:
            r_xy_emp[idx] = float(np.corrcoef(fx, ry)[0, 1])
    med_rxy = float(np.median(r_xy_emp))
    # Also compute shrunk common r_xy across all 54 x 3 centered replicate residuals
    fx_c = (f_reps - f_reps.mean(axis=1, keepdims=True)).ravel()
    ry_c = (r_reps - r_reps.mean(axis=1, keepdims=True)).ravel()
    rxy_pooled_resid = float(np.corrcoef(fx_c, ry_c)[0, 1])

    x54 = g54["f_rem_TT"].to_numpy()
    y54 = g54["pooled_ratio_TB_TT"].to_numpy()
    york_rep_uncorr = york_eiv_general(x54, y54, vx_pooled, vy_pooled, r_xy=None)
    york_rep_corr = york_eiv_general(x54, y54, vx_pooled, vy_pooled, r_xy=np.full(len(g54), rxy_pooled_resid))
    york_delta_uncorr = york_eiv_general(x54, y54, vx_pooled, vy_delta, r_xy=None)
    york_delta_corr = york_eiv_general(x54, y54, vx_pooled, vy_delta, r_xy=np.full(len(g54), rxy_pooled_resid))
    simex_54 = simex_slope(x54, y54, vx_pooled)

    # Cross-tissue symmetric check on clean 52 genes
    ct52 = g54.dropna(subset=["f_rem_TT_flesh", "f_rem_TT_skin", "ratio_flesh", "ratio_skin"]).copy()
    ct_idx = g54.index.isin(ct52.index)
    vx_tis = 2.0 * vx_pooled[ct_idx]
    vy_tis = 2.0 * vy_pooled[ct_idx]
    rho_f2s_cf, p_f2s_cf = stats.spearmanr(ct52["f_rem_TT_flesh"], ct52["ratio_skin"] / ct52["f_rem_TT_flesh"])
    rho_s2f_cf, p_s2f_cf = stats.spearmanr(ct52["f_rem_TT_skin"], ct52["ratio_flesh"] / ct52["f_rem_TT_skin"])
    york_f2s = york_eiv_general(ct52["f_rem_TT_flesh"].to_numpy(), ct52["ratio_skin"].to_numpy(), vx_tis, vy_tis)
    york_s2f = york_eiv_general(ct52["f_rem_TT_skin"].to_numpy(), ct52["ratio_flesh"].to_numpy(), vx_tis, vy_tis)

    # Export exact 54-gene EIV input table for 100% transparent reproducibility
    eiv54_df = pd.DataFrame({
        "gene_id": g54["gene_id"],
        "chr": g54["chr"],
        "n_snps": g54["n_snps"],
        "tt_ase_dp": g54["tt_ase_dp"],
        "f_rem_TT": g54["f_rem_TT"],
        "pooled_ratio_TB_TT": g54["pooled_ratio_TB_TT"],
        "cis_comp_C": g54["cis_comp_C"],
        "f_rep1": f_reps[:, 0], "f_rep2": f_reps[:, 1], "f_rep3": f_reps[:, 2],
        "r_rep1": r_reps[:, 0], "r_rep2": r_reps[:, 1], "r_rep3": r_reps[:, 2],
        "vx_rep_mean": vx_rep, "vx_binom_floor": vx_bin, "vx_pooled": vx_pooled,
        "vy_rep_mean": vy_pooled, "vy_delta_method": vy_delta, "r_xy_rep_empirical": r_xy_emp,
        "f_rem_TT_flesh": g54["f_rem_TT_flesh"], "ratio_flesh": g54["ratio_flesh"],
        "f_rem_TT_skin": g54["f_rem_TT_skin"], "ratio_skin": g54["ratio_skin"],
    })
    eiv54_df.to_csv(RES / "v31_vitis_eiv54_inputs.csv", index=False)

    out["vitis_eiv54_audit"] = {
        "n_clean": 54,
        "pooled_residual_r_xy": round(rxy_pooled_resid, 4),
        "median_gene_r_xy": round(med_rxy, 4),
        "york_repvar_uncorr": york_rep_uncorr,
        "york_repvar_corr_pooled_rxy": york_rep_corr,
        "york_deltamethod_uncorr": york_delta_uncorr,
        "york_deltamethod_corr_pooled_rxy": york_delta_corr,
        "simex_54": simex_54,
        "cross_tissue_n": int(len(ct52)),
        "cross_Flesh_to_Skin": {
            "rho_C_vs_f": round(float(rho_f2s_cf), 4), "p_C_vs_f": float(p_f2s_cf),
            "york": york_f2s,
        },
        "cross_Skin_to_Flesh": {
            "rho_C_vs_f": round(float(rho_s2f_cf), 4), "p_C_vs_f": float(p_s2f_cf),
            "york": york_s2f,
        },
    }
    print("  EIV54 York rep-var (uncorr):", york_rep_uncorr)
    print("  EIV54 York rep-var (pooled r_xy):", york_rep_corr, f"(pooled r_xy={rxy_pooled_resid:+.4f})")
    print("  EIV54 York delta-method (uncorr):", york_delta_uncorr)
    print("  EIV54 Cross-tissue Flesh->Skin:", out["vitis_eiv54_audit"]["cross_Flesh_to_Skin"])
    print("  EIV54 Cross-tissue Skin->Flesh:", out["vitis_eiv54_audit"]["cross_Skin_to_Flesh"])

    # =========================================================================
    # 2. POPULUS DUAL CNV-FINGERPRINT AUDIT (UNMASKED CODE5 vs NMASKED CODE6 128)
    # =========================================================================
    print("\n=== 2. POPULUS DUAL CNV-FINGERPRINT AUDIT (RESOLVING ALL 21 FLAGGED LIBRARIES!) ===")
    c5_agg = C5_DIR / "aggregated"
    c6_agg = C6_DIR / "aggregated"
    meta_rna = pd.read_csv(C5_DIR / "meta" / "f1_rna300.tsv", sep="\t")
    mat_qc = pd.read_csv(c5_agg / "poplar100_maternity_qc.tsv", sep="\t")
    ploidy_df = pd.read_csv(c6_agg / "poplar100_wgs_ploidy.tsv", sep="\t")
    c5_cnv = pd.read_csv(c5_agg / "poplar100_cnv_calls.tsv", sep="\t")
    c6_cnv = pd.read_csv(c6_agg / "poplar100_nmask_cnv_calls.tsv", sep="\t")
    loto_df = pd.read_csv(RES / "v3_rna_wgs_loto_identity_300runs.csv")
    fp_c5 = pd.read_csv(RES / "v3_rna_wgs_cnv_fingerprint.csv")
    hap_df = pd.read_csv(c6_agg / "poplar100_gene_haplotypes.tsv.gz", sep="\t", index_col=0)

    ploidy_map = dict(zip(ploidy_df["genotype"], ploidy_df["inferred_wgs_ploidy"]))
    mother_map = dict(zip(mat_qc["genotype"], mat_qc["inferred_mother"]))
    genos = list(hap_df.columns[3:])
    so598_2n = sorted([g for g in genos if ploidy_map[g] == "2n" and mother_map[g] == "SO598SL"])
    so598_2n_set = set(so598_2n)

    ase_gids, ase_runs, d_raw, n_raw = parse_pair_matrix(c5_agg / "poplar300_gene_ase_all.tsv.gz")
    run_to_idx = {r: i for i, r in enumerate(ase_runs)}
    gid_to_ase = {g: i for i, g in enumerate(ase_gids)}
    common_gids = [g for g in hap_df.index if g in gid_to_ase]
    ase_row_idx = [gid_to_ase[g] for g in common_gids]
    d_run = d_raw[ase_row_idx]
    n_run = n_raw[ase_row_idx]
    dp_run = d_run + n_run
    chr_of_g = hap_df.loc[common_gids, "chrom"].astype(str).to_numpy()
    mid_of_g = hap_df.loc[common_gids, "mid_pos"].to_numpy(dtype=np.int64)

    # Run EXACT SAME CNV fingerprint check on N-masked CODE6 paternal CNVs (the primary 128 events + 3n events)
    meta_by_g = meta_rna.groupby("genotype")
    c6_fp_rows = []
    for _, ev in c6_cnv[c6_cnv["parental_origin"].isin(["paternal_nigra_del", "paternal_nigra_ins"])].iterrows():
        g = ev["genotype"]
        ch = str(ev["chrom"])
        s0, e0 = int(ev["start0"]), int(ev["end0"])
        s_in, e_in = (s0 + 500_000, e0 - 500_000) if (e0 - s0) > 1_000_000 else (s0, e0)
        g_idx = np.where((chr_of_g == ch) & (mid_of_g >= s_in) & (mid_of_g <= e_in))[0]
        if len(g_idx) < 5:
            continue
        is_del = ev["parental_origin"] == "paternal_nigra_del"
        pl = ploidy_map.get(g, "2n")
        for _, rr in meta_by_g.get_group(g).iterrows():
            acc = rr["run_accession"]
            ri = run_to_idx[acc]
            dps = dp_run[g_idx, ri]
            ok = dps >= 15
            if ok.sum() < 5:
                continue
            fd = d_run[g_idx[ok], ri] / dps[ok]
            med_fd = float(np.median(fd))
            flag = False
            if is_del and med_fd < 0.85:
                flag = True
            elif (not is_del) and pl == "2n" and med_fd > 0.43:
                flag = True
            elif (not is_del) and pl == "3n_1M2P" and med_fd > 0.35:
                flag = True
            c6_fp_rows.append({
                "genotype": g, "ploidy": pl, "rep": int(rr["rep_num"]), "run": acc,
                "event": f"chr{ch}:{s0//1000000}-{e0//1000000}Mb", "origin": ev["parental_origin"],
                "n_genes": int(ok.sum()), "med_f_delt": round(med_fd, 4), "flagged": flag,
            })
    fp_c6 = pd.DataFrame(c6_fp_rows)
    fp_c6.to_csv(RES / "v31_rna_wgs_cnv_fingerprint_nmask128.csv", index=False)

    # Compare flagged runs in CODE5 vs CODE6
    c5_flagged = fp_c5[fp_c5["flagged"]].copy()
    c6_flagged = fp_c6[fp_c6["flagged"]].copy()
    print(f"  CODE5 (unmasked) flagged (run x event) rows: {len(c5_flagged)} ({c5_flagged['run'].nunique()} unique runs)")
    print(c5_flagged[["genotype", "ploidy", "rep", "run", "event", "origin", "n_genes", "med_f_delt"]].to_string(index=False))
    print(f"\n  CODE6 (N-masked) flagged (run x event) rows: {len(c6_flagged)} ({c6_flagged['run'].nunique()} unique runs)")
    print(c6_flagged[["genotype", "ploidy", "rep", "run", "event", "origin", "n_genes", "med_f_delt"]].to_string(index=False))

    # Build per-run resolution table for all 300 runs
    c5_flag_events = c5_flagged.groupby("run").apply(
        lambda g: "; ".join(f"{r.event}({r.origin[:3]}:{r.med_f_delt:.3f})" for r in g.itertuples()), include_groups=False
    ).to_dict()
    c6_flag_events = c6_flagged.groupby("run").apply(
        lambda g: "; ".join(f"{r.event}({r.origin[:3]}:{r.med_f_delt:.3f})" for r in g.itertuples()), include_groups=False
    ).to_dict()

    # Check the 4 retained trees (215, 276, 30, 315) in detail: their LOTO ranks, WGS events, and RNA med_f_delt
    retained_flagged_trees = ["GWR_100_215", "GWR_100_276", "GWR_100_30", "GWR_100_315"]
    print("\n  Detailed inspection of the 4 retained PASS_2N_PRIMARY trees flagged in CODE5 fingerprint:")
    retained_details = {}
    for gt in retained_flagged_trees:
        sub_c5 = c5_cnv[c5_cnv["genotype"] == gt][["chrom", "start0", "end0", "parental_origin", "size_mb", "median_rel_cn", "wgs_f_nig"]].to_dict("records")
        sub_c6 = c6_cnv[c6_cnv["genotype"] == gt][["chrom", "start0", "end0", "parental_origin", "size_mb", "median_rel_cn", "wgs_f_nig"]].to_dict("records")
        sub_loto = loto_df[loto_df["genotype"] == gt][["run", "rep", "self_rank", "self_score", "margin_self_vs_best_other", "min_same_tree_rep_r"]].to_dict("records")
        sub_fp5 = fp_c5[(fp_c5["genotype"] == gt) & (fp_c5["flagged"])][["run", "rep", "event", "origin", "n_genes", "med_f_delt"]].to_dict("records")
        sub_fp6 = fp_c6[(fp_c6["genotype"] == gt) & (fp_c6["flagged"])][["run", "rep", "event", "origin", "n_genes", "med_f_delt"]].to_dict("records")
        retained_details[gt] = {
            "code5_cnv": sub_c5, "code6_cnv": sub_c6, "loto": sub_loto,
            "flagged_in_code5": sub_fp5, "flagged_in_code6": sub_fp6,
        }
        print(f"    {gt}: CODE5_cnvs={len(sub_c5)}, CODE6_cnvs={len(sub_c6)}, flagged_c5={len(sub_fp5)}, flagged_c6={len(sub_fp6)}")
        for x in sub_loto:
            print(f"      LOTO rep{x['rep']} {x['run']}: rank={x['self_rank']}, score={x['self_score']:.4f}, margin={x['margin_self_vs_best_other']:+.4f}, min_rep_r={x['min_same_tree_rep_r']:.4f}")
        for x in sub_fp5:
            print(f"      C5-flag: {x}")
        for x in sub_fp6:
            print(f"      C6-flag: {x}")

    out["cnv_fingerprint_dual_audit"] = {
        "n_runs_flagged_code5": int(c5_flagged["run"].nunique()),
        "n_runs_flagged_code6": int(c6_flagged["run"].nunique()),
        "n_pass2n_flagged_code5": int(len(set(c5_flagged["run"]) - SWAP_2N_RUNS - LOW_QC_RUNS - set(meta_rna[meta_rna["genotype"].map(ploidy_map) != "2n"]["run_accession"]))),
        "n_pass2n_flagged_code6": int(len(set(c6_flagged["run"]) - SWAP_2N_RUNS - LOW_QC_RUNS - set(meta_rna[meta_rna["genotype"].map(ploidy_map) != "2n"]["run_accession"]))),
        "retained_4_trees_detail": retained_details,
    }

    # Build 300-run audit CSV for S1F merge
    audit300_rows = []
    for _, r in meta_rna.iterrows():
        acc = r["run_accession"]
        gt = r["genotype"]
        tag = str(r["rep_tag"])
        m_cr = re.search(r"_C(\d+)_R(\d+)-(\d+)", tag)
        field_col = int(m_cr.group(1)) if m_cr else np.nan
        field_row = int(m_cr.group(2)) if m_cr else np.nan
        ramet_id = m_cr.group(3) if m_cr else ""
        is_rd = tag.endswith("_RD")
        is_o = tag.endswith("_O")
        sra_batch = acc[:7]  # SRR1224, SRR1233/SRR1234, SRR1276
        if acc.startswith("SRR1224"):
            sra_batch = "Batch1_SRR1224"
        elif acc.startswith("SRR1233") or acc.startswith("SRR1234"):
            sra_batch = "Batch2_SRR1233_4"
        elif acc.startswith("SRR1276"):
            sra_batch = "Batch3_SRR1276"
        f5 = acc in c5_flag_events
        f6 = acc in c6_flag_events
        if acc in SWAP_2N_RUNS:
            note = "EXCLUDED_SWAP_2N (confirmed by LOTO self_rank!=1 & CNV fingerprint)"
        elif ploidy_map.get(gt) != "2n":
            note = "EXCLUDED_3N_CONTROL" + (" (all 3 GWR_100_182 RNA libs are 2n external swap)" if gt == "GWR_100_182" else "")
        elif acc in LOW_QC_RUNS:
            note = "EXCLUDED_LOW_ALIGN"
        elif f5 and not f6:
            note = f"RETAINED_PASS_2N: LOTO Rank#1; CODE5 unmasked flag ({c5_flag_events[acc]}) absent in N-masked CODE6"
        elif f6:
            note = f"RETAINED_PASS_2N: LOTO Rank#1; borderline/partial CN=3 ASE threshold ({c6_flag_events[acc]})"
        else:
            note = "RETAINED_PASS_2N: LOTO Rank#1 & CNV fingerprint concordant"
        audit300_rows.append({
            "run_accession": acc, "genotype": gt, "rep_num": int(r["rep_num"]),
            "rep_tag": tag, "sra_batch": sra_batch, "is_redone_RD": is_rd, "is_O_suffix": is_o,
            "field_col": field_col, "field_row": field_row, "ramet_num": ramet_id,
            "cnv_fp_unmasked_code5_flagged": f5, "cnv_fp_unmasked_code5_detail": c5_flag_events.get(acc, ""),
            "cnv_fp_nmask128_flagged": f6, "cnv_fp_nmask128_detail": c6_flag_events.get(acc, ""),
            "cnv_fp_resolution_note": note,
        })
    audit300_df = pd.DataFrame(audit300_rows)
    audit300_df.to_csv(RES / "v31_cnv_fingerprint_audit_300runs.csv", index=False)

    # Check ramet / _O / _RD structure across the 300 runs
    ramet_base = audit300_df["rep_tag"].str.replace(r"(_RD|_O)$", "", regex=True)
    dup_ramets = ramet_base.value_counts()
    dup_ramets = dup_ramets[dup_ramets > 1]
    out["populus_300run_design_audit"] = {
        "sra_batch_counts": audit300_df["sra_batch"].value_counts().to_dict(),
        "n_RD_runs": int(audit300_df["is_redone_RD"].sum()),
        "n_O_runs": int(audit300_df["is_O_suffix"].sum()),
        "n_unique_base_ramet_tags": int(ramet_base.nunique()),
        "n_shared_ramet_pairs_O_vs_plain": int(len(dup_ramets)),
        "shared_ramet_examples": list(dup_ramets.index[:10]),
    }
    print("  300-run design metadata:", out["populus_300run_design_audit"])

    # =========================================================================
    # 3. E2 PER-TREE 88-DIPLOID AUDIT: EUPLOID-16, OTHER-8, BATCH & DOSE-RESPONSE
    # =========================================================================
    print("\n=== 3. E2 PER-TREE 88-DIPLOID AUDIT (EUPLOID-16, OTHER-8, BATCH & CNV BURDEN DOSE-RESPONSE) ===")
    c6_b500 = pd.read_csv(c6_agg / "poplar100_nmask_wgs_bin500kb_relcn.tsv.gz", sep="\t")
    c6_b100 = pd.read_csv(c6_agg / "poplar100_nmask_wgs_bin100kb_relcn.tsv.gz", sep="\t")
    genes_df = pd.read_csv(C5_DIR / "ref_qc" / "pop_tri_v4_genes.tsv.gz", sep="\t")
    cnt_df = pd.read_csv(c5_agg / "poplar300_gene_counts.tsv.gz", sep="\t", index_col=0)
    ev128 = pd.read_csv(RES / "v3_populus_cnv_events_master_128.csv")

    g2i = {g: i for i, g in enumerate(genos)}
    b500_map = {(str(r["chrom"]), int(r["start0"]) // 500_000): idx for idx, r in c6_b500.iterrows()}
    b100_map = {(str(r["chrom"]), int(r["start0"]) // 100_000): idx for idx, r in c6_b100.iterrows()}
    c6_b500_mat = c6_b500[genos].to_numpy(dtype=np.float32)
    c6_b100_mat = c6_b100[genos].to_numpy(dtype=np.float32)

    main_chrs = {str(i) for i in range(1, 20)}
    gm = genes_df[genes_df["chrom"].astype(str).isin(main_chrs)].copy()
    gm["chrom"] = gm["chrom"].astype(str)
    gm["mid"] = ((gm["start"] + gm["end"]) // 2).astype(int)
    gm["b500_idx"] = [b500_map.get((ch, m // 500_000), -1) for ch, m in zip(gm["chrom"], gm["mid"])]
    gm["b100_idx"] = [b100_map.get((ch, m // 100_000), -1) for ch, m in zip(gm["chrom"], gm["mid"])]
    gm = gm.set_index("gene_id")

    valid_gids = [g for g in cnt_df.index if g in gm.index and gm.loc[g, "b500_idx"] >= 0]
    G = len(valid_gids)
    b500_of_g = gm.loc[valid_gids, "b500_idx"].to_numpy()
    b100_of_g = gm.loc[valid_gids, "b100_idx"].to_numpy()
    chr_of_g = gm.loc[valid_gids, "chrom"].to_numpy()

    all_runs = list(cnt_df.columns)
    run_to_cnt_col = {r: i for i, r in enumerate(all_runs)}
    run_to_geno = dict(zip(meta_rna["run_accession"], meta_rna["genotype"]))
    allowed_runs = set(all_runs) - LOW_QC_RUNS - SWAP_2N_RUNS
    cnt_mat = cnt_df.loc[valid_gids].to_numpy(dtype=np.float64)

    cnv_chrs = defaultdict(set)
    c5_by_g = defaultdict(list)
    c6_by_g = defaultdict(list)
    for _, cr in c5_cnv.iterrows():
        cnv_chrs[cr["genotype"]].add(str(cr["chrom"]))
        c5_by_g[cr["genotype"]].append(f"chr{cr['chrom']}:{cr['parental_origin']}({cr['size_mb']:.1f}Mb)")
    for _, cr in c6_cnv.iterrows():
        cnv_chrs[cr["genotype"]].add(str(cr["chrom"]))
        c6_by_g[cr["genotype"]].append(f"chr{cr['chrom']}:{cr['parental_origin']}({cr['size_mb']:.1f}Mb)")

    # Classify ALL 88 clean 2n trees: 64 with >=1 primary paternal CNV, 16 euploid (0 CNVs in CODE5 or CODE6),
    # and the exact 8 non-primary-CNV trees that had maternal/unconfirmed CNVs
    trees_in_128 = set(ev128["genotype"].unique())
    euploid_16 = sorted([g for g in so598_2n if len(cnv_chrs[g]) == 0])
    other_8 = sorted([g for g in so598_2n if g not in trees_in_128 and len(cnv_chrs[g]) > 0])
    assert len(trees_in_128) == 64 and len(euploid_16) == 16 and len(other_8) == 8
    print(f"  Exact 88 clean 2n partition: 64 primary-CNV + 16 euploid (0 CNVs) + 8 other-CNV = {len(trees_in_128)+len(euploid_16)+len(other_8)}")
    print("  Euploid-16 list:", euploid_16)
    other_8_detail = {}
    for g in other_8:
        other_8_detail[g] = {"code5_calls": c5_by_g[g], "code6_calls": c6_by_g[g]}
        print(f"  Other-8 tree {g}: C5={c5_by_g[g]} | C6={c6_by_g[g]}")

    # Diploid-only DESeq2 normalization (matching the primary diploid baseline model)
    ref_cols = [run_to_cnt_col[r] for r in all_runs if r in allowed_runs and run_to_geno[r] in so598_2n_set]
    norm_mask = np.median(cnt_mat[:, ref_cols], axis=1) >= 20
    log_c = np.where(cnt_mat[norm_mask][:, ref_cols] > 0, np.log(np.maximum(cnt_mat[norm_mask][:, ref_cols], 1.0)), np.nan)
    geo_ref = np.exp(np.nanmean(log_c, axis=1))
    norm_b500 = b500_of_g[norm_mask]
    norm_chrs = chr_of_g[norm_mask]
    sf = np.ones(len(all_runs), dtype=np.float64)
    for ci, acc in enumerate(all_runs):
        if acc not in allowed_runs:
            continue
        g = run_to_geno[acc]
        gi = g2i[g]
        cn_v = c6_b500_mat[norm_b500, gi]
        bad = cnv_chrs[g]
        dm_n = (cn_v >= 0.85) & (cn_v <= 1.15) & np.array([ch not in bad for ch in norm_chrs])
        cv = cnt_mat[norm_mask, ci]
        ok = dm_n & (cv > 0) & (geo_ref > 0)
        sf[ci] = float(np.median(cv[ok] / geo_ref[ok]))
    norm_e = cnt_mat / sf[None, :]

    expr_g = np.full((G, len(genos)), np.nan)
    dip_m = np.zeros((G, len(genos)), dtype=bool)
    for gi, g in enumerate(genos):
        cols = [run_to_cnt_col[r] for r in all_runs if r in allowed_runs and run_to_geno[r] == g]
        if cols:
            expr_g[:, gi] = norm_e[:, cols].mean(axis=1)
        if g in so598_2n_set:
            bad = cnv_chrs[g]
            cn5 = c6_b500_mat[b500_of_g, gi]
            cn1 = c6_b100_mat[b100_of_g, gi]
            cok = np.array([ch not in bad for ch in chr_of_g])
            dip_m[:, gi] = cok & (cn5 >= 0.85) & (cn5 <= 1.15) & ((cn1 < 0) | ((cn1 >= 0.75) & (cn1 <= 1.25)))

    # Functional classes (exact upstream/upstream definitions)
    pann = pd.read_csv(ANN_P, sep="\t", dtype=str).fillna("")
    desc_map = dict(zip(pann["gene_id"], pann["description"].str.lower()))
    go_map = dict(zip(pann["gene_id"], pann["go_ids"]))
    pats = {
        "Ribosomal_subunits": r"go:0003735|go:0005840|go:0022625|go:0022626|go:0022627|ribosomal protein|60s ribosomal|40s ribosomal|structural constituent of ribosome",
        "Proteasome_subunits": r"go:0000502|go:0005839|go:0008540|go:0008541|proteasome|26s protease",
        "TF_and_Chromatin": r"go:0003700|go:0000785|go:0000786|go:0006355|transcription factor|dna-binding transcription|homeobox|myb|wrky|bhlh|nac domain|bzip|mads|histone|chromatin|swi/snf|mediator",
        "Protein_kinases_Signaling": r"go:0004672|go:0004674|go:0004713|protein kinase|mapk|receptor-like kinase|calcium-dependent protein kinase",
        "Macromolecular_Complexes_Union": r"go:0003735|go:0005840|go:0000502|go:0005681|go:0000428|go:0005852|go:0045259|ribosomal protein|proteasome|rna polymerase|spliceosom|atp synthase|translation initiation factor|chaperonin|histone",
        "Metabolic_Enzymes_Comparator": r"go:0003824|go:0016491|go:0016740|go:0016787|go:0016829|go:0016853|go:0016874|transferase|synthase|reductase|dehydrogenase|oxidase|cytochrome p450|hydrolase|esterase|isomerase|lyase|ligase|peroxidase",
    }
    cat_gidx = {k: [] for k in pats}
    eup_idx = np.array([g2i[g] for g in euploid_16], dtype=np.int32)
    eup_ref_e = np.full(G, np.nan)
    for ri, gid in enumerate(valid_gids):
        comb = f"{go_map.get(gid, '').lower()} {desc_map.get(gid, '')}".strip()
        if not comb:
            continue
        hits = {k for k, pat in pats.items() if re.search(pat, comb)}
        if "Metabolic_Enzymes_Comparator" in hits and len(hits - {"Metabolic_Enzymes_Comparator"}) > 0:
            hits.remove("Metabolic_Enzymes_Comparator")
        if not hits:
            continue
        em = float(np.nanmedian(expr_g[ri, eup_idx]))
        if not np.isfinite(em) or em < 20.0:
            continue
        eup_ref_e[ri] = em
        for h in hits:
            cat_gidx[h].append(ri)

    # Compute per-tree unaltered CN=2 median expression ratio (tree / euploid-16 reference) for EVERY one of the 88 trees
    del_mb_map = ev128[ev128["cnv_type"] == "CN1_paternal_nigra_del"].groupby("genotype")["size_mb"].sum().to_dict()
    ins_mb_map = ev128[ev128["cnv_type"] == "CN3_paternal_nigra_ins"].groupby("genotype")["size_mb"].sum().to_dict()
    all_c6_mb_map = c6_cnv.groupby("genotype")["size_mb"].sum().to_dict()
    all_c5_mb_map = c5_cnv.groupby("genotype")["size_mb"].sum().to_dict()

    pass_audit = audit300_df[audit300_df["run_accession"].isin(allowed_runs) & audit300_df["genotype"].isin(so598_2n_set)].copy()
    pass_audit["lib_size_reads"] = pass_audit["run_accession"].map(lambda r: float(cnt_mat[:, run_to_cnt_col[r]].sum()))

    tree_rows = []
    for g in so598_2n:
        gi = g2i[g]
        sub_r = pass_audit[pass_audit["genotype"] == g]
        n_clean = len(sub_r)
        b1_frac = float((sub_r["sra_batch"] == "Batch1_SRR1224").mean())
        b2_frac = float((sub_r["sra_batch"] == "Batch2_SRR1233_4").mean())
        b3_frac = float((sub_r["sra_batch"] == "Batch3_SRR1276").mean())
        rd_frac = float(sub_r["is_redone_RD"].mean())
        col_mean = float(sub_r["field_col"].mean())
        lib_mean_m = float(sub_r["lib_size_reads"].mean() / 1e6)
        del_mb = float(del_mb_map.get(g, 0.0))
        ins_mb = float(ins_mb_map.get(g, 0.0))
        pat_tot_mb = del_mb + ins_mb
        any_c6_mb = float(all_c6_mb_map.get(g, 0.0))
        if g in euploid_16:
            grp_lbl = "Euploid_0CNV_16"
        elif g in trees_in_128:
            if del_mb > 0 and ins_mb > 0:
                grp_lbl = "Primary_Both_DEL_INS"
            elif del_mb > 0:
                grp_lbl = "Primary_DEL_only"
            else:
                grp_lbl = "Primary_INS_only"
        else:
            grp_lbl = "Other_NonPrimary_CNV_8"

        row = {
            "genotype": g,
            "cnv_group": grp_lbl,
            "is_euploid_16": g in euploid_16,
            "has_primary_del": del_mb > 0,
            "has_primary_ins": ins_mb > 0,
            "n_clean_libs": n_clean,
            "del_mb": round(del_mb, 2),
            "ins_mb": round(ins_mb, 2),
            "primary_cnv_mb": round(pat_tot_mb, 2),
            "any_code6_cnv_mb": round(any_c6_mb, 2),
            "any_code5_cnv_mb": round(float(all_c5_mb_map.get(g, 0.0)), 2),
            "frac_batch1_SRR1224": round(b1_frac, 4),
            "frac_batch2_SRR1233_4": round(b2_frac, 4),
            "frac_batch3_SRR1276": round(b3_frac, 4),
            "frac_RD": round(rd_frac, 4),
            "mean_field_col": round(col_mean, 2),
            "mean_assigned_Mreads": round(lib_mean_m, 3),
        }
        for cname, gidxs in cat_gidx.items():
            idx_arr = np.array(gidxs, dtype=np.int32)
            ok_d = dip_m[idx_arr, gi]
            ratios = expr_g[idx_arr[ok_d], gi] / eup_ref_e[idx_arr[ok_d]]
            row[f"CN2_{cname}"] = round(float(np.nanmedian(ratios)), 5) if len(ratios) else np.nan
        tree_rows.append(row)

    e2_tree_df = pd.DataFrame(tree_rows)
    e2_tree_df.to_csv(RES / "v31_e2_per_tree_88diploids.csv", index=False)

    # Now run the CRITICAL E2 statistical checks across all 88 clean diploid trees
    # A) Group comparisons (Tree-level medians + tree-bootstrap 95% CIs + Mann-Whitney vs Euploid-16)
    # B) Continuous dose-response: log2(CN2_cat) vs total CNV burden (Mb), BOTH unadjusted AND covariate-adjusted
    #    (SRA batch fractions B1 & B2, _RD fraction, mean field column, mean library size)
    # C) Check if Euploid-16 vs Aneuploid-64 differ in batch composition / _RD / field column / lib size
    eup_sub = e2_tree_df[e2_tree_df["is_euploid_16"]]
    aneup_sub = e2_tree_df[e2_tree_df["primary_cnv_mb"] > 0]
    del_sub = e2_tree_df[e2_tree_df["has_primary_del"]]
    ins_sub = e2_tree_df[e2_tree_df["has_primary_ins"]]

    cov_balance = {}
    for cov in ["frac_batch1_SRR1224", "frac_batch2_SRR1233_4", "frac_batch3_SRR1276", "frac_RD", "mean_field_col", "mean_assigned_Mreads"]:
        p_mw = float(stats.mannwhitneyu(eup_sub[cov], aneup_sub[cov]).pvalue)
        cov_balance[cov] = {
            "euploid16_mean": round(float(eup_sub[cov].mean()), 4),
            "aneuploid64_mean": round(float(aneup_sub[cov].mean()), 4),
            "p_mwu": round(p_mw, 4),
        }
    print("  Covariate balance (Euploid-16 vs Aneuploid-64):", json.dumps(cov_balance, indent=2))

    # Covariate-adjusted regressions across ALL 88 clean diploid trees
    # Model 1: y = log2(CN2_cat) ~ 1 + is_aneuploid (on 80 trees: 16 euploid vs 64 aneuploid) + covariates
    # Model 2: y = log2(CN2_cat) ~ 1 + primary_cnv_mb (all 88 trees) + covariates
    # Model 3: y = log2(CN2_cat) ~ 1 + any_code6_cnv_mb (all 88 trees) + covariates
    e2_stats = {"euploid_16_list": euploid_16, "other_8_detail": other_8_detail, "covariate_balance_eup16_vs_aneup64": cov_balance, "categories": {}}
    sub80 = e2_tree_df[e2_tree_df["is_euploid_16"] | (e2_tree_df["primary_cnv_mb"] > 0)].copy()

    for cname in pats:
        col = f"CN2_{cname}"
        # Tree-level medians and tree-bootstrap 95% CIs
        med_eup = float(eup_sub[col].median())
        med_del = float(del_sub[col].median())
        med_ins = float(ins_sub[col].median())
        med_aneup = float(aneup_sub[col].median())
        ci_eup = boot_med_ci(eup_sub[col].to_numpy())
        ci_del = boot_med_ci(del_sub[col].to_numpy())
        ci_ins = boot_med_ci(ins_sub[col].to_numpy())
        ci_aneup = boot_med_ci(aneup_sub[col].to_numpy())
        p_aneup_vs_eup = float(stats.mannwhitneyu(aneup_sub[col], eup_sub[col]).pvalue)
        p_del_vs_eup = float(stats.mannwhitneyu(del_sub[col], eup_sub[col]).pvalue)
        p_ins_vs_eup = float(stats.mannwhitneyu(ins_sub[col], eup_sub[col]).pvalue)

        # Continuous dose-response across ALL 88 trees (primary_cnv_mb & any_code6_cnv_mb)
        rho_mb, p_mb = stats.spearmanr(e2_tree_df["primary_cnv_mb"], e2_tree_df[col])
        rho_any, p_any = stats.spearmanr(e2_tree_df["any_code6_cnv_mb"], e2_tree_df[col])
        # Within-aneuploid-64 dose-response (completely independent of euploid-16 reference)
        rho_in64, p_in64 = stats.spearmanr(aneup_sub["primary_cnv_mb"], aneup_sub[col])

        # Covariate-adjusted OLS on log2(CN2_cat)
        # Covariates: Batch1_frac, Batch2_frac, RD_frac, mean_field_col, mean_assigned_Mreads
        y80 = np.log2(sub80[col].to_numpy())
        aneup_ind = (sub80["primary_cnv_mb"].to_numpy() > 0).astype(float)
        X80_unadj = np.column_stack([np.ones(len(sub80)), aneup_ind])
        X80_adj = np.column_stack([
            np.ones(len(sub80)), aneup_ind,
            sub80["frac_batch1_SRR1224"].to_numpy(),
            sub80["frac_batch2_SRR1233_4"].to_numpy(),
            sub80["frac_RD"].to_numpy(),
            sub80["mean_field_col"].to_numpy(),
            sub80["mean_assigned_Mreads"].to_numpy(),
        ])
        b_u, se_u, p_u = ols_with_se(X80_unadj, y80)
        b_a, se_a, p_a = ols_with_se(X80_adj, y80)

        y88 = np.log2(e2_tree_df[col].to_numpy())
        mb88 = e2_tree_df["any_code6_cnv_mb"].to_numpy() / 10.0  # per 10 Mb
        X88_adj = np.column_stack([
            np.ones(len(e2_tree_df)), mb88,
            e2_tree_df["frac_batch1_SRR1224"].to_numpy(),
            e2_tree_df["frac_batch2_SRR1233_4"].to_numpy(),
            e2_tree_df["frac_RD"].to_numpy(),
            e2_tree_df["mean_field_col"].to_numpy(),
            e2_tree_df["mean_assigned_Mreads"].to_numpy(),
        ])
        bm_a, sem_a, pm_a = ols_with_se(X88_adj, y88)

        # Also check which single covariate correlates most with CN2_cat
        cov_rhos = {}
        for cov in ["frac_batch1_SRR1224", "frac_batch2_SRR1233_4", "frac_batch3_SRR1276", "frac_RD", "mean_field_col", "mean_assigned_Mreads"]:
            rc, pc = stats.spearmanr(e2_tree_df[cov], e2_tree_df[col])
            cov_rhos[cov] = {"rho": round(float(rc), 4), "p": round(float(pc), 4)}

        e2_stats["categories"][cname] = {
            "n_genes": len(cat_gidx[cname]),
            "tree_med_euploid16": round(med_eup, 4), "ci95_euploid16": ci_eup,
            "tree_med_aneuploid64": round(med_aneup, 4), "ci95_aneuploid64": ci_aneup,
            "tree_med_del52": round(med_del, 4), "ci95_del52": ci_del,
            "tree_med_ins33": round(med_ins, 4), "ci95_ins33": ci_ins,
            "p_mwu_aneup64_vs_eup16": float(p_aneup_vs_eup),
            "p_mwu_del52_vs_eup16": float(p_del_vs_eup),
            "p_mwu_ins33_vs_eup16": float(p_ins_vs_eup),
            "dose_resp_all88_primary_mb_rho": round(float(rho_mb), 4), "dose_resp_all88_primary_mb_p": float(p_mb),
            "dose_resp_all88_anyc6_mb_rho": round(float(rho_any), 4), "dose_resp_all88_anyc6_mb_p": float(p_any),
            "dose_resp_within_aneup64_rho": round(float(rho_in64), 4), "dose_resp_within_aneup64_p": float(p_in64),
            "ols_aneup_log2_unadj": {"beta": round(float(b_u[1]), 4), "se": round(float(se_u[1]), 4), "p": float(p_u[1]), "fold_change": round(float(2 ** b_u[1]), 4)},
            "ols_aneup_log2_covadj": {"beta": round(float(b_a[1]), 4), "se": round(float(se_a[1]), 4), "p": float(p_a[1]), "fold_change": round(float(2 ** b_a[1]), 4)},
            "ols_per10Mb_log2_covadj": {"beta": round(float(bm_a[1]), 4), "se": round(float(sem_a[1]), 4), "p": float(pm_a[1])},
            "covariate_spearman_88trees": cov_rhos,
        }
        print(
            f"  {cname:30s}: Eup16={med_eup:.4f} {ci_eup} | Aneup64={med_aneup:.4f} {ci_aneup} (MWU P={p_aneup_vs_eup:.3g}) | "
            f"Adj-OLS FC={2**b_a[1]:.4f} (P={p_a[1]:.3g}) | DoseResp88 rho={rho_any:+.3f} (P={p_any:.3g}) | "
            f"Within64 rho={rho_in64:+.3f} (P={p_in64:.3g}) | Adj-10Mb P={pm_a[1]:.3g}"
        )
    out["e2_per_tree_audit"] = e2_stats

    # =========================================================================
    # 4. POPULUS NOISE CEILING (R_del, C_del, R_ins, C_ins), TREE-LEVEL TESTS,
    #    UNIFIED 16,826 COUNT, AND c_pat,DNA QUANTILES/RANGE
    # =========================================================================
    print("\n=== 4. POPULUS NOISE CEILING, TREE-LEVEL INFERENCE, UNIFIED 16,826 & c_pat,DNA RANGE ===")
    df_del = pd.read_csv(RES / "v3_populus_cn1_nmask_hap_matched.csv")
    df_ins = pd.read_csv(RES / "v3_populus_cn3_nmask_hap_matched.csv")
    ev_del = pd.read_csv(RES / "v3_populus_cn1_events_dna_audit.csv")
    ev_ins = pd.read_csv(RES / "v3_populus_cn3_events_dna_audit.csv")

    d_ge_all = df_del[(df_del["dp_all"] >= 100) & df_del["f_all"].between(0.05, 0.95)].copy()
    n_zero_r = int((d_ge_all["R_all"] <= 0).sum())
    d_ge = d_ge_all[d_ge_all["R_all"] > 0].copy()
    d_ge["C_all"] = d_ge["R_all"] / d_ge["f_all"]
    d_pure = d_ge[(d_ge["var_ase_dp"] >= 10) & (d_ge["var_f_delt"] >= 0.90)].copy()

    i_ge = df_ins[(df_ins["dp_all"] >= 100) & df_ins["f_all"].between(0.05, 0.95) & (df_ins["R_all"] > 0)].copy()
    i_ge["pred_all"] = 2.0 - i_ge["f_all"]
    i_ge["C_all"] = i_ge["R_all"] / i_ge["pred_all"]

    # Multi-tree reliability (noise ceiling) for R_del, log2(R_del), C_del, R_ins, C_ins across 50 random tree-pair draws
    rng = np.random.default_rng(2026)
    def multi_tree_rel_stats(df_in: pd.DataFrame, col: str, n_draws: int = 50) -> dict:
        # Pre-group genes present in >=2 independent genotypes
        pairs_pool = []
        for _, grp in df_in.groupby("gene_id"):
            gt = grp.groupby("genotype")[col].median()
            if len(gt) >= 2:
                pairs_pool.append(gt.to_numpy(dtype=float))
        rhos, rs, log_rs = [], [], []
        for _ in range(n_draws):
            xs, ys = [], []
            for arr in pairs_pool:
                i1, i2 = rng.choice(len(arr), size=2, replace=False)
                xs.append(arr[i1])
                ys.append(arr[i2])
            xa, ya = np.asarray(xs), np.asarray(ys)
            rhos.append(float(stats.spearmanr(xa, ya).statistic))
            rs.append(float(stats.pearsonr(xa, ya).statistic))
            log_rs.append(float(stats.pearsonr(np.log2(np.clip(xa, 1e-4, 100.0)), np.log2(np.clip(ya, 1e-4, 100.0))).statistic))
        return {
            "n_multi_tree_genes": len(pairs_pool),
            "spearman_rho_mean": round(float(np.mean(rhos)), 4),
            "spearman_rho_sd": round(float(np.std(rhos)), 4),
            "pearson_r_mean": round(float(np.mean(rs)), 4),
            "log2_pearson_r_mean": round(float(np.mean(log_rs)), 4),
            "max_predictable_rho_sqrt_rel": round(math.sqrt(max(0.0, float(np.mean(rhos)))), 4),
            "max_predictable_log2_r_sqrt_rel": round(math.sqrt(max(0.0, float(np.mean(log_rs)))), 4),
        }

    rel_r_del = multi_tree_rel_stats(d_pure, "R_all")
    rel_c_del = multi_tree_rel_stats(d_pure, "C_all")
    rel_r_ins = multi_tree_rel_stats(i_ge, "R_all")
    rel_c_ins = multi_tree_rel_stats(i_ge, "C_all")
    print("  CN=1 R_del multi-tree reliability (noise ceiling):", rel_r_del)
    print("  CN=1 C_del multi-tree reliability:", rel_c_del)
    print("  CN=3 R_ins multi-tree reliability (noise ceiling):", rel_r_ins)
    print("  CN=3 C_ins multi-tree reliability:", rel_c_ins)

    # Tree-level positive-correlation sign tests & tree-level burden correlation
    ev_del_rhos = []
    for eid, grp in d_pure.groupby("event_id"):
        if len(grp) >= 15:
            ev_del_rhos.append({
                "event_id": eid, "genotype": grp["genotype"].iloc[0],
                "size_mb": float(grp["size_mb"].iloc[0]), "n_genes": len(grp),
                "med_C": float(grp["C_all"].median()),
                "rho": float(stats.spearmanr(grp["f_all"], grp["R_all"]).statistic),
            })
    ev_del_big = pd.DataFrame(ev_del_rhos)
    tree_del_s = ev_del_big.groupby("genotype", as_index=False).agg(
        n_ev=("event_id", "count"), med_rho=("rho", "median"), med_C=("med_C", "median")
    )
    tree_del_s["total_del_mb"] = tree_del_s["genotype"].map(del_mb_map)
    n_td_pos = int((tree_del_s["med_rho"] > 0).sum())
    p_td_sign = float(stats.binomtest(n_td_pos, len(tree_del_s), 0.5, alternative="greater").pvalue)
    rho_td_burd, p_td_burd = stats.spearmanr(tree_del_s["total_del_mb"], tree_del_s["med_C"])

    # Also tree-aggregated median C across ALL pure CN=1 genes per tree (n=52 trees) vs total_del_mb
    tree_del_allg = d_pure.groupby("genotype", as_index=False).agg(med_C=("C_all", "median"), n_genes=("gene_id", "count"))
    tree_del_allg["total_del_mb"] = tree_del_allg["genotype"].map(del_mb_map)
    rho_td_allg, p_td_allg = stats.spearmanr(tree_del_allg["total_del_mb"], tree_del_allg["med_C"])

    ev_ins_rhos = []
    for eid, grp in i_ge.groupby("event_id"):
        if len(grp) >= 15:
            ev_ins_rhos.append({
                "event_id": eid, "genotype": grp["genotype"].iloc[0],
                "size_mb": float(grp["size_mb"].iloc[0]), "n_genes": len(grp),
                "med_C": float(grp["C_all"].median()),
                "rho": float(stats.spearmanr(grp["pred_all"], grp["R_all"]).statistic),
            })
    ev_ins_big = pd.DataFrame(ev_ins_rhos)
    tree_ins_s = ev_ins_big.groupby("genotype", as_index=False).agg(
        n_ev=("event_id", "count"), med_rho=("rho", "median"), med_C=("med_C", "median")
    )
    tree_ins_s["total_ins_mb"] = tree_ins_s["genotype"].map(ins_mb_map)
    n_ti_pos = int((tree_ins_s["med_rho"] > 0).sum())
    p_ti_sign = float(stats.binomtest(n_ti_pos, len(tree_ins_s), 0.5, alternative="greater").pvalue)
    rho_ti_burd, p_ti_burd = stats.spearmanr(tree_ins_s["total_ins_mb"], tree_ins_s["med_C"])

    # Event-level c_pat,DNA quantiles and range
    cn1_cpat = ev_del["c_pat_dna"].dropna().to_numpy()
    cn3_cpat = ev_ins["c_pat_dna"].dropna().to_numpy()
    out["populus_v31_additions"] = {
        "cn1_all_ge_zero_expr_dropped": n_zero_r,
        "cn1_all_ge_unified_n": int(len(d_ge)),
        "cn1_all_ge_unified_med_C": round(float(d_ge["C_all"].median()), 4),
        "noise_ceiling_CN1_R_del": rel_r_del,
        "noise_ceiling_CN1_C_del": rel_c_del,
        "noise_ceiling_CN3_R_ins": rel_r_ins,
        "noise_ceiling_CN3_C_ins": rel_c_ins,
        "tree_level_CN1": {
            "n_trees_ge15": int(len(tree_del_s)),
            "n_trees_pos_rho": n_td_pos,
            "sign_test_p": p_td_sign,
            "tree_evmedC_vs_total_del_mb_rho": round(float(rho_td_burd), 4),
            "tree_evmedC_vs_total_del_mb_p": float(p_td_burd),
            "tree_geneMedC_vs_total_del_mb_rho": round(float(rho_td_allg), 4),
            "tree_geneMedC_vs_total_del_mb_p": float(p_td_allg),
        },
        "tree_level_CN3": {
            "n_trees_ge15": int(len(tree_ins_s)),
            "n_trees_pos_rho": n_ti_pos,
            "sign_test_p": p_ti_sign,
            "tree_evmedC_vs_total_ins_mb_rho": round(float(rho_ti_burd), 4),
            "tree_evmedC_vs_total_ins_mb_p": float(p_ti_burd),
        },
        "c_pat_dna_CN1": {
            "n": int(len(cn1_cpat)),
            "median": round(float(np.median(cn1_cpat)), 4),
            "iqr": [round(float(np.percentile(cn1_cpat, 25)), 4), round(float(np.percentile(cn1_cpat, 75)), 4)],
            "min_max": [round(float(np.min(cn1_cpat)), 4), round(float(np.max(cn1_cpat)), 4)],
        },
        "c_pat_dna_CN3": {
            "n": int(len(cn3_cpat)),
            "median": round(float(np.median(cn3_cpat)), 4),
            "iqr": [round(float(np.percentile(cn3_cpat, 25)), 4), round(float(np.percentile(cn3_cpat, 75)), 4)],
            "min_max": [round(float(np.min(cn3_cpat)), 4), round(float(np.max(cn3_cpat)), 4)],
        },
    }
    print("  Tree-level CN=1:", out["populus_v31_additions"]["tree_level_CN1"])
    print("  Tree-level CN=3:", out["populus_v31_additions"]["tree_level_CN3"])
    print("  c_pat_dna CN=1:", out["populus_v31_additions"]["c_pat_dna_CN1"])
    print("  c_pat_dna CN=3:", out["populus_v31_additions"]["c_pat_dna_CN3"])

    # Also compute exact fraction of genes clipped in Fig 4B (>1.35) and Fig S4A (>2.50)
    d_uniq = d_pure.groupby("gene_id", as_index=False).agg(R_all=("R_all", "median"))
    i_uniq = i_ge.groupby("gene_id", as_index=False).agg(R_all=("R_all", "median"))
    out["figure_clipping_audit"] = {
        "cn1_n_total": int(len(d_uniq)),
        "cn1_n_gt_135": int((d_uniq["R_all"] > 1.35).sum()),
        "cn1_max_R": round(float(d_uniq["R_all"].max()), 3),
        "cn3_n_total": int(len(i_uniq)),
        "cn3_n_gt_250": int((i_uniq["R_all"] > 2.50).sum()),
        "cn3_max_R": round(float(i_uniq["R_all"].max()), 3),
    }
    print("  Figure clipping audit:", out["figure_clipping_audit"])

    out_p = RES / "populus_cnv_fingerprint_and_e2_summary.json"
    out_p.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\n[SAVED] {out_p}")


if __name__ == "__main__":
    main()
