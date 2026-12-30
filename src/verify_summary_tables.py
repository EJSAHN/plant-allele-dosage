"""Standalone, self-contained verification script for the Vitis and Populus allelic dosage manuscript.

Independently recomputes from the bundled intermediate CSV tables (zero external paths):
  1. Grapevine 54-gene York et al. (2004) EIV regression (rep-var uncorrelated, rep-var with
     pooled empirical replicate residual correlation r_xy, delta-method ratio variance),
     deterministic quadratic SIMEX (B=500, seed=2026 -> 0.9317; Cook and Stefanski, 1994),
     and symmetric cross-tissue York slopes (n=52) from `v31_vitis_eiv54_inputs.csv`.
  2. Populus 88-tree unaltered diploid (CN=2) functional Gene Balance tests (Euploid-16 vs.
     Aneuploid-64 Mann-Whitney U, covariate-adjusted log2 OLS + HC3 heteroskedasticity-consistent
     SEs/P-values, 88-tree CNV-burden slopes + HC3, and within-64 Spearman correlations) from
     `v31_e2_per_tree_88diploids.csv`.
  3. Populus tree-level equivalence tests (all primary & S1G event-weighted endpoints: tree counts,
     eligible gene totals, medians, seed=2026 bootstrap CIs, Wilcoxon vs 1.0, and raw/log2 TOST
     within +/-5% and +/-2.5%) directly from `v33_tree_level_endpoints.csv`.
  4. Shared-ramet weighting primary-parity assertions (primary_run_equal_256 reproducing exact
     16,826 / 8,211 / 9,370 / 6,987 / 9,151 counts and medians) from `v33_ramet_sensitivity_summary.csv`.
  5. Cross-checks every recomputed metric tightly against `v33_canonical_stats.json`.
"""
from __future__ import annotations

import json
import math
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


def resolve_verif_dir() -> Path:
    root = Path(__file__).resolve().parent.parent
    for cand in [root / "verification", root / "data" / "summary_tables", root / "results"]:
        if (cand / "v33_tree_level_endpoints.csv").exists():
            return cand
    raise FileNotFoundError(f"Cannot find v33_tree_level_endpoints.csv under {root}")


def york_eiv(
    x: np.ndarray,
    y: np.ndarray,
    vx: np.ndarray,
    vy: np.ndarray,
    r_xy: np.ndarray | None = None,
) -> dict:
    """Exact York et al. (2004, Am. J. Phys. 72:367) bivariate EIV linear regression."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    vx = np.maximum(np.asarray(vx, dtype=float), 1e-10)
    vy = np.maximum(np.asarray(vy, dtype=float), 1e-10)
    r = np.zeros_like(x) if r_xy is None else np.clip(np.asarray(r_xy, dtype=float), -0.95, 0.95)
    wx, wy = 1.0 / vx, 1.0 / vy
    alpha = np.sqrt(wx * wy)
    b = float(stats.linregress(x, y).slope)
    for _ in range(100):
        W = (wx * wy) / (wx + (b ** 2) * wy - 2.0 * b * r * alpha)
        xb = float(np.sum(W * x) / np.sum(W))
        yb = float(np.sum(W * y) / np.sum(W))
        U, V = x - xb, y - yb
        beta = W * (U / wy + b * V / wx - (b * U + V) * r / alpha)
        b_new = float(np.sum(W * beta * V) / np.sum(W * beta * U))
        if abs(b_new - b) < 1e-11:
            b = b_new
            break
        b = b_new
    W = (wx * wy) / (wx + (b ** 2) * wy - 2.0 * b * r * alpha)
    xb = float(np.sum(W * x) / np.sum(W))
    yb = float(np.sum(W * y) / np.sum(W))
    a = float(yb - b * xb)
    U, V = x - xb, y - yb
    beta = W * (U / wy + b * V / wx - (b * U + V) * r / alpha)
    x_adj = xb + beta
    x_adj_bar = float(np.sum(W * x_adj) / np.sum(W))
    var_b = float(1.0 / np.sum(W * (x_adj - x_adj_bar) ** 2))
    red_chi2 = float(np.sum(W * (y - a - b * x) ** 2)) / max(1, len(x) - 2)
    se_inf = math.sqrt(var_b * max(1.0, red_chi2))
    return {"slope": round(b, 4), "se_inflated": round(se_inf, 4), "reduced_chi2": round(red_chi2, 4)}


def simex_quad(x: np.ndarray, y: np.ndarray, vx: np.ndarray, B: int = 500, seed: int = 2026) -> float:
    rng = np.random.default_rng(seed)
    lambdas = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
    sx = np.sqrt(np.maximum(vx, 0.0))
    b_lam = []
    for lam in lambdas:
        if lam == 0.0:
            b_lam.append(float(stats.linregress(x, y).slope))
        else:
            bs = [float(stats.linregress(x + math.sqrt(lam) * sx * rng.standard_normal(len(x)), y).slope) for _ in range(B)]
            b_lam.append(float(np.mean(bs)))
    return round(float(np.polyval(np.polyfit(lambdas, b_lam, 2), -1.0)), 4)


def ols_and_hc3(X: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    n, p = X.shape
    df = max(1, n - p)
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ (X.T @ y)
    resid = y - X @ beta
    s2 = float(np.sum(resid ** 2) / df)
    se_ols = np.sqrt(np.maximum(np.diag(s2 * XtX_inv), 1e-18))
    p_ols = 2.0 * stats.t.sf(np.abs(beta / se_ols), df=df)
    h_diag = np.einsum("ij,jk,ik->i", X, XtX_inv, X)
    w_hc3 = (resid / np.maximum(1.0 - h_diag, 1e-6)) ** 2
    cov_hc3 = XtX_inv @ (X.T @ (X * w_hc3[:, None])) @ XtX_inv
    se_hc3 = np.sqrt(np.maximum(np.diag(cov_hc3), 1e-18))
    p_hc3 = 2.0 * stats.t.sf(np.abs(beta / se_hc3), df=df)
    return beta, p_ols, p_hc3


def wilcoxon_tost_raw(vals: np.ndarray, margin: float) -> float:
    """Two one-sided Wilcoxon signed-rank tests on the raw ratio scale within [1 - margin, 1 + margin]."""
    v = np.asarray(vals, dtype=float)
    p_lo = float(stats.wilcoxon(v - (1.0 - margin), alternative="greater").pvalue)
    p_hi = float(stats.wilcoxon(v - (1.0 + margin), alternative="less").pvalue)
    return max(p_lo, p_hi)


def boot_med_ci(vals: np.ndarray, n_boot: int = 2000, seed: int = 2026) -> list[float]:
    v = np.asarray(vals, dtype=float)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(v), size=(n_boot, len(v)))
    meds = np.median(v[idx], axis=1)
    return [round(float(np.percentile(meds, 2.5)), 4), round(float(np.percentile(meds, 97.5)), 4)]


def verify_tree_endpoints(ep_df: pd.DataFrame, te_ref: dict, verbose: bool = True) -> None:
    specs = [
        ("CN1_C_del", "per_tree_all_ge", "cn1_C_del_per_tree_all_ge", 52, 16826),
        ("CN1_C_del", "per_tree_pure", "cn1_C_del_per_tree_pure", 52, None),
        ("CN1_C_del", "s1g_event_weighted", "cn1_C_del_event_weighted", 52, None),
        ("CN3_C_ins", "per_tree_all_ge", "cn3_C_ins_per_tree_all_ge", 33, 9370),
        ("CN3_C_ins", "s1g_event_weighted", "cn3_C_ins_event_weighted", 33, None),
        ("CN3_k_nig", "per_tree_ase20", "cn3_k_nig_per_tree", 33, 9151),
        ("CN3_k_nig", "s1g_event_weighted", "cn3_k_nig_event_weighted", 33, None),
        ("3n_1M2P_k_nig", "per_tree_e1_ase30_nocnv", "triploid_3n_1M2P_9trees_k_nig", 9, 143823),
    ]
    for ep, sch, ref_k, exp_n, exp_gsum in specs:
        sub = ep_df[(ep_df["endpoint"] == ep) & (ep_df["scheme"] == sch)]
        assert len(sub) == exp_n, f"{ep}/{sch}: expected {exp_n} trees, got {len(sub)}"
        if exp_gsum is not None:
            gsum = int(sub["n_eligible_genes"].sum())
            assert gsum == exp_gsum, f"{ep}/{sch}: expected {exp_gsum} eligible gene-obs, got {gsum}"
        vals = sub["value"].to_numpy(dtype=float)
        med = round(float(np.median(vals)), 4)
        ci = boot_med_ci(vals, 2000, 2026)
        p5 = wilcoxon_tost_raw(vals, 0.05)
        p25 = wilcoxon_tost_raw(vals, 0.025)
        p1 = float(stats.wilcoxon(vals - 1.0, alternative="two-sided").pvalue)
        rc = te_ref[ref_k]
        assert abs(med - rc["tree_median"]) < 2e-4, f"{ref_k}: med {med} != {rc['tree_median']}"
        assert abs(ci[0] - rc["tree_ci95"][0]) < 2e-4 and abs(ci[1] - rc["tree_ci95"][1]) < 2e-4
        assert abs(p5 - rc["tost_5pct_p"]) / max(rc["tost_5pct_p"], 1e-15) < 1e-3
        assert abs(p25 - rc["tost_2p5pct_p"]) / max(rc["tost_2p5pct_p"], 1e-15) < 1e-3
        assert abs(p1 - rc["wilcoxon_vs_1_p"]) / max(rc["wilcoxon_vs_1_p"], 1e-15) < 1e-3
        if verbose:
            print(
                f"  {ep:14s} [{sch:24s}]: n={len(sub):2d}, med={med:.4f} {ci} | "
                f"TOST±5% P={p5:.3e} | TOST±2.5% P={p25:.3e} | Wilc vs 1 P={p1:.3g}"
            )


def verify_ramet_parity(ram_df: pd.DataFrame, canon: dict | None = None, verbose: bool = True) -> None:
    p0 = ram_df[ram_df["scheme"] == "primary_run_equal_256"]
    assert len(p0) == 1, "Missing primary_run_equal_256 row in v33_ramet_sensitivity_summary.csv"
    r = p0.iloc[0]
    assert int(r["cn1_all_n_ge"]) == 16826, f"primary_run_equal_256 cn1_all_n_ge={r['cn1_all_n_ge']} != 16826"
    assert int(r["cn1_pure_uniq_n"]) == 8211
    assert int(r["cn3_all_n_ge"]) == 9370
    assert int(r["cn3_uniq_n"]) == 6987
    assert int(r["cn3_int_al_n_ge"]) == 9151
    assert abs(float(r["cn1_all_med_C"]) - 1.0213) < 1e-4
    assert abs(float(r["cn3_all_med_C"]) - 0.9901) < 1e-4
    assert abs(float(r["rib_eup16"]) - 0.9993) < 1e-4
    assert abs(float(r["rib_aneup64"]) - 1.1279) < 1e-4
    if canon is not None:
        rib_ref = canon["populus"]["E2_v32_full_sensitivity"]["Ribosomal_subunits"]
        assert abs(float(r["rib_grp_hc3_p"]) - rib_ref["group_covadj_hc3_p"]) < 1e-3, "rib_grp_hc3_p mismatch"
        assert abs(float(r["rib_10Mb_hc3_p"]) - rib_ref["slope10Mb_anyc6_hc3_p"]) < 1e-3, "rib_10Mb_hc3_p mismatch"
        for _, row in ram_df.iterrows():
            assert float(row["rib_grp_hc3_p"]) <= 0.0073, f"Unexpected ramet rib_grp_hc3_p: {row['scheme']}"
            assert float(row["rib_10Mb_hc3_p"]) <= 0.0056, f"Unexpected ramet rib_10Mb_hc3_p: {row['scheme']}"
            assert float(row["pro_grp_hc3_p"]) <= 0.0012, f"Unexpected ramet pro_grp_hc3_p: {row['scheme']}"
            assert float(row["tf_grp_hc3_p"]) <= 0.0021, f"Unexpected ramet tf_grp_hc3_p: {row['scheme']}"
    if verbose:
        for _, row in ram_df.iterrows():
            print(
                f"  {row['scheme']:32s}: CN1={int(row['cn1_all_n_ge']):,} (C={row['cn1_all_med_C']:.4f}) | "
                f"CN3={int(row['cn3_all_n_ge']):,} (al={int(row['cn3_int_al_n_ge']):,}, C={row['cn3_all_med_C']:.4f}) | "
                f"Rib={row['rib_eup16']:.4f}->{row['rib_aneup64']:.4f} (HC3 Grp={row['rib_grp_hc3_p']:.4f}, 10Mb={row['rib_10Mb_hc3_p']:.4f})"
            )


def main() -> None:
    verif = resolve_verif_dir()
    required_files = [
        "v33_canonical_stats.json",
        "v31_vitis_eiv54_inputs.csv",
        "v31_e2_per_tree_88diploids.csv",
        "v33_tree_level_endpoints.csv",
        "v33_ramet_sensitivity_summary.csv",
        "v40_reclassification_validation_stats.json",
        "v40_reclassification_summary.csv",
        "v40_paired_2783_by_chrom.csv",
        "v40_reclassification_per_tree52.csv",
        "v41_paired_2763_cn3_eval.csv",
        "v41_disjoint_splits_25.csv",
        "v41_whole_tree_bootstrap_500.csv",
    ]
    missing = [fn for fn in required_files if not (verif / fn).exists()]
    if missing:
        raise FileNotFoundError(f"Missing required verification table(s) in {verif}: {missing}")

    canon = json.loads((verif / "v33_canonical_stats.json").read_text(encoding="utf-8"))

    # 1. Grapevine 54-gene EIV verification
    print("=== 1. INDEPENDENT RECOMPUTATION: GRAPEVINE 54-GENE YORK & SIMEX EIV ===")
    eiv_df = pd.read_csv(verif / "v31_vitis_eiv54_inputs.csv")
    assert len(eiv_df) == 54, f"Expected 54 clean genes, got {len(eiv_df)}"
    x = eiv_df["f_rem_TT"].to_numpy()
    y = eiv_df["pooled_ratio_TB_TT"].to_numpy()
    vx = eiv_df["vx_pooled"].to_numpy()
    vy_rep = eiv_df["vy_rep_mean"].to_numpy()
    vy_dm = eiv_df["vy_delta_method"].to_numpy()

    f_reps = eiv_df[["f_rep1", "f_rep2", "f_rep3"]].to_numpy()
    r_reps = eiv_df[["r_rep1", "r_rep2", "r_rep3"]].to_numpy()
    rxy_pooled = float(np.corrcoef(
        (f_reps - f_reps.mean(axis=1, keepdims=True)).ravel(),
        (r_reps - r_reps.mean(axis=1, keepdims=True)).ravel(),
    )[0, 1])

    yk_rep = york_eiv(x, y, vx, vy_rep, r_xy=None)
    yk_corr = york_eiv(x, y, vx, vy_rep, r_xy=np.full(len(x), rxy_pooled))
    yk_dm = york_eiv(x, y, vx, vy_dm, r_xy=None)
    sx_q = simex_quad(x, y, vx, B=500, seed=2026)

    ct = eiv_df.dropna(subset=["f_rem_TT_flesh", "f_rem_TT_skin", "ratio_flesh", "ratio_skin"])
    idx_ct = eiv_df.index.isin(ct.index)
    yk_f2s = york_eiv(ct["f_rem_TT_flesh"].to_numpy(), ct["ratio_skin"].to_numpy(), 2.0 * vx[idx_ct], 2.0 * vy_rep[idx_ct])
    yk_s2f = york_eiv(ct["f_rem_TT_skin"].to_numpy(), ct["ratio_flesh"].to_numpy(), 2.0 * vx[idx_ct], 2.0 * vy_rep[idx_ct])

    if canon is not None:
        ref_eiv = canon["grapevine"]["eiv_v31_audit"]
        assert abs(yk_rep["slope"] - ref_eiv["york_repvar_uncorr"]["slope"]) < 1e-3
        assert abs(yk_corr["slope"] - ref_eiv["york_repvar_corr_pooled_rxy"]["slope"]) < 1e-3
        assert abs(yk_dm["slope"] - ref_eiv["york_deltamethod_uncorr"]["slope"]) < 1e-3
        assert abs(yk_f2s["slope"] - ref_eiv["cross_Flesh_to_Skin"]["york"]["slope"]) < 1e-3
        assert abs(yk_s2f["slope"] - ref_eiv["cross_Skin_to_Flesh"]["york"]["slope"]) < 1e-3
        assert abs(sx_q - canon["grapevine"]["eiv_york_simex"]["pooled_simex_quad_slope"]) < 1e-4
    print(f"  York rep-var uncorr      : {yk_rep['slope']:.4f} +/- {yk_rep['se_inflated']:.4f}")
    print(f"  York rep-var corr (r_xy={rxy_pooled:+.4f}): {yk_corr['slope']:.4f} +/- {yk_corr['se_inflated']:.4f}")
    print(f"  York delta-method uncorr : {yk_dm['slope']:.4f} +/- {yk_dm['se_inflated']:.4f}")
    print(f"  SIMEX quadratic (B=500)  : {sx_q:.4f}")
    print(f"  Cross-tissue (n={len(ct)})     : Flesh->Skin {yk_f2s['slope']:.4f} +/- {yk_f2s['se_inflated']:.4f} | Skin->Flesh {yk_s2f['slope']:.4f} +/- {yk_s2f['se_inflated']:.4f}")
    print("  [PASS] Grapevine EIV models verified!")

    # 2. Populus 88-tree covariate-adjusted CN=2 trans + HC3 verification
    print("\n=== 2. INDEPENDENT RECOMPUTATION: POPULUS 88-TREE CN=2 TRANS (OLS + HC3) ===")
    tdf = pd.read_csv(verif / "v31_e2_per_tree_88diploids.csv")
    assert len(tdf) == 88
    eup = tdf[tdf["is_euploid_16"] == True]
    aneup = tdf[tdf["primary_cnv_mb"] > 0]
    assert len(eup) == 16 and len(aneup) == 64

    sub80 = pd.concat([eup, aneup], ignore_index=True)
    X80 = np.column_stack([
        np.ones(len(sub80)),
        (sub80["primary_cnv_mb"] > 0).astype(float).to_numpy(),
        sub80["frac_batch1_SRR1224"].to_numpy(),
        sub80["frac_batch2_SRR1233_4"].to_numpy(),
        sub80["frac_RD"].to_numpy(),
        sub80["mean_field_col"].to_numpy(),
        sub80["mean_assigned_Mreads"].to_numpy(),
    ])
    X88 = np.column_stack([
        np.ones(len(tdf)),
        tdf["any_code6_cnv_mb"].to_numpy() / 10.0,
        tdf["frac_batch1_SRR1224"].to_numpy(),
        tdf["frac_batch2_SRR1233_4"].to_numpy(),
        tdf["frac_RD"].to_numpy(),
        tdf["mean_field_col"].to_numpy(),
        tdf["mean_assigned_Mreads"].to_numpy(),
    ])

    for cname in ["Ribosomal_subunits", "Proteasome_subunits", "TF_and_Chromatin", "Metabolic_Enzymes_Comparator"]:
        col = f"CN2_{cname}"
        b80, p80_ols, p80_hc3 = ols_and_hc3(X80, np.log2(sub80[col].to_numpy()))
        b88, p88_ols, p88_hc3 = ols_and_hc3(X88, np.log2(tdf[col].to_numpy()))
        rho64, p64 = stats.spearmanr(aneup["any_code6_cnv_mb"], aneup[col])
        fc_adj = float(2.0 ** b80[1])
        if canon is not None:
            rc = canon["populus"]["E2_v32_full_sensitivity"][cname]
            assert abs(fc_adj - rc["group_covadj_fc"]) < 1e-3
            assert abs(p80_hc3[1] - rc["group_covadj_hc3_p"]) < 1e-3
            assert abs(p88_hc3[1] - rc["slope10Mb_anyc6_hc3_p"]) < 1e-3
            assert abs(rho64 - rc["rho64_anyc6"]) < 1e-3
        print(
            f"  {cname:30s}: Grp FC={fc_adj:.3f} (OLS P={p80_ols[1]:.4f}, HC3 P={p80_hc3[1]:.4f}) | "
            f"10Mb (OLS P={p88_ols[1]:.4f}, HC3 P={p88_hc3[1]:.4f}) | In64(anyC6) rho={rho64:+.3f} (P={p64:.3f})"
        )
    print("  [PASS] 88-tree covariate-adjusted OLS + HC3 E2 trans tests verified!")

    # 3. Tree-level equivalence endpoints directly from v33_tree_level_endpoints.csv
    print("\n=== 3. INDEPENDENT RECOMPUTATION: POPULUS TREE-LEVEL EQUIVALENCE (FROM CSV) ===")
    ep_df = pd.read_csv(verif / "v33_tree_level_endpoints.csv")
    if canon is not None:
        verify_tree_endpoints(ep_df, canon["populus"]["tree_level_equivalence"], verbose=True)
    else:
        for (ep, sch), sub in ep_df.groupby(["endpoint", "scheme"]):
            vals = sub["value"].to_numpy(dtype=float)
            print(f"  {ep:14s} [{sch:24s}]: n={len(sub):2d}, med={np.median(vals):.4f}, TOST±5% P={wilcoxon_tost_raw(vals, 0.05):.3e}")
    print("  [PASS] All 8 tree-level equivalence endpoints (primary + S1G) verified from CSV!")

    # 4. Shared-ramet weighting primary-parity verification
    print("\n=== 4. PRIMARY-PARITY CHECK: SHARED-RAMET WEIGHTING SENSITIVITY ===")
    ram_df = pd.read_csv(verif / "v33_ramet_sensitivity_summary.csv")
    verify_ramet_parity(ram_df, canon=canon, verbose=True)
    print("  [PASS] primary_run_equal_256 reproduces 100% of primary counts, medians & E2 HC3 P-values!")

    # 5. Independent recomputation of reclassification screens, 2,763/561 CN=3 paired MAE,
    #    75 disjoint splits, 500 whole-tree resamples, 13/13 chromosomes, and 52 trees
    print("\n=== 5. INDEPENDENT RECOMPUTATION: RECLASSIFICATION, 13/13 CHROMS & CROSS-DOSAGE CN=3 ===")
    v40_raw = (verif / "v40_reclassification_validation_stats.json").read_text(encoding="utf-8")
    v40 = json.loads(v40_raw, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-standard JSON constant: {c}")))
    assert v40["vitis_54_screens"]["ge_140x"]["gained_of_allele_pct"] is None, "Vitis 1.40x gained_of_allele_pct must be null"

    scr_df = pd.read_csv(verif / "v40_reclassification_summary.csv")
    chr_df = pd.read_csv(verif / "v40_paired_2783_by_chrom.csv")
    t52_df = pd.read_csv(verif / "v40_reclassification_per_tree52.csv")
    p2763_df = pd.read_csv(verif / "v41_paired_2763_cn3_eval.csv")
    spl_df = pd.read_csv(verif / "v41_disjoint_splits_25.csv")
    boot_df = pd.read_csv(verif / "v41_whole_tree_bootstrap_500.csv")

    # 5a. Exact integer recomputation of candidate-screen turnover & dropout percentages
    scope_map = {"Vitis (n=54)": "vitis_54_screens", "Populus S1H (n=8,211)": "populus_s1h_8211_screens"}
    for _, row in scr_df.iterrows():
        jblock = v40[scope_map[row["species_scope"]]][row["cutoff"]]
        n_tot = int(row["n"])
        fx_n = int(row["fixed_n"])
        fx_only = int(row["fixed_only_n"])
        al_only = int(row["allele_only_n"])
        recl_n = int(row["reclassified_n"])
        assert fx_only + al_only == recl_n == int(jblock["reclassified_n"])
        recl_pct_calc = 100.0 * recl_n / n_tot
        drop_pct_calc = 100.0 * fx_only / fx_n
        assert abs(recl_pct_calc - float(jblock["reclassified_pct"])) < 0.02
        assert abs(drop_pct_calc - float(jblock["dropped_of_fixed_pct"])) < 0.02
    assert abs(float(v40["populus_s1h_8211_screens"]["ge_125x"]["dropped_of_fixed_pct_1dp"]) - 39.6) < 1e-6

    # 5b. Independent recomputation of primary 2,763 / 561 CN=3 paired MAE reductions from gene CSV
    assert len(p2763_df) == 2763, f"Expected 2763 paired CN=3 genes, got {len(p2763_df)}"
    recl_mask = p2763_df["reclass"].astype(bool)
    recl120_mask = p2763_df["reclass_120"].astype(bool)
    assert int(recl_mask.sum()) == 561, f"Expected 561 directional reclassified genes, got {int(recl_mask.sum())}"
    assert int((recl_mask & recl120_mask).sum()) == 90, "Expected 90 overlap between directional and >=1.20x switches"
    for label, sub, jkey in [
        ("all_paired_ase", p2763_df, "all_paired_ase"),
        ("reclassified_ase", p2763_df[recl_mask], "reclassified_ase"),
    ]:
        ref_j = v40["gene_level_paired_cn3_eval"][jkey]
        assert len(sub) == int(ref_j["n"])
        ef_fix = np.abs(sub["cn3_obs_f_delt"].to_numpy() - 1.0 / 3.0)
        ef_all = np.abs(sub["cn3_obs_f_delt"].to_numpy() - sub["pred_f_cn3"].to_numpy())
        er_fix = np.abs(sub["R_ins"].to_numpy() - 1.5)
        er_all = np.abs(sub["R_ins"].to_numpy() - (2.0 - sub["f_all"].to_numpy()))
        f_red = 100.0 * (float(np.mean(ef_fix)) - float(np.mean(ef_all))) / float(np.mean(ef_fix))
        r_red = 100.0 * (float(np.mean(er_fix)) - float(np.mean(er_all))) / float(np.mean(er_fix))
        closer_n = int(np.sum(ef_all < ef_fix))
        assert abs(f_red - float(ref_j["maternal_frac_mae_red_pct"])) < 0.02, f"{label} f_red {f_red:.4f} != {ref_j['maternal_frac_mae_red_pct']}"
        assert abs(r_red - float(ref_j["total_rna_mae_red_pct"])) < 0.02, f"{label} r_red {r_red:.4f} != {ref_j['total_rna_mae_red_pct']}"
        assert closer_n == int(ref_j["maternal_frac_closer_n"]), f"{label} closer_n {closer_n} != {ref_j['maternal_frac_closer_n']}"

    # 5c. Independent recomputation of all 75 split rows across the 3 split designs
    assert len(spl_df) == 75, f"Expected 75 split rows, got {len(spl_df)}"
    for dname, jkey in [
        ("panel_split_44v44", "disjoint_44v44_diploid_ref_splits_25"),
        ("carrier_excl_21", "disjoint_variant_trees_excl_overlap_25"),
        ("carrier_split_10_11", "disjoint_variant_trees_split_overlap_25"),
    ]:
        sub = spl_df[spl_df["design"] == dname]
        assert len(sub) == 25, f"{dname}: expected 25 rows, got {len(sub)}"
        rj = v40[jkey]
        assert abs(float(sub["gene_all_n"].mean()) - float(rj["gene_all_n_mean"])) < 0.15
        assert abs(float(sub["gene_all_f_mae_red_pct"].mean()) - float(rj["gene_all_f_mae_red_mean_pct"])) < 0.02
        assert abs(float(sub["gene_all_f_mae_red_pct"].std(ddof=1)) - float(rj["gene_all_f_mae_red_sd_pct"])) < 0.02
        assert abs(float(sub["gene_all_r_mae_red_pct"].mean()) - float(rj["gene_all_r_mae_red_mean_pct"])) < 0.02
        assert abs(float(sub["gene_reclass_n"].mean()) - float(rj["gene_reclass_n_mean"])) < 0.15
        assert abs(float(sub["gene_reclass_f_mae_red_pct"].mean()) - float(rj["gene_reclass_f_mae_red_mean_pct"])) < 0.02
        assert abs(float(sub["gene_reclass_f_mae_red_pct"].std(ddof=1)) - float(rj["gene_reclass_f_mae_red_sd_pct"])) < 0.02
        assert abs(float(sub["gene_reclass_r_mae_red_pct"].mean()) - float(rj["gene_reclass_r_mae_red_mean_pct"])) < 0.02
        assert abs(float(sub["tree_all_med_f_mae_red_pct"].mean()) - float(rj["tree_all_med_f_mae_red_mean_pct"])) < 0.02
        assert abs(float(sub["tree_reclass_med_f_mae_red_pct"].mean()) - float(rj["tree_reclass_med_f_mae_red_mean_pct"])) < 0.02
    assert int(v40["disjoint_variant_trees_excl_overlap_25"]["n_overlap_trees_excluded"]) == 21
    assert int(v40["disjoint_variant_trees_excl_overlap_25"]["n_cn1_only_trees"]) == 31
    assert int(v40["disjoint_variant_trees_excl_overlap_25"]["n_cn3_only_trees"]) == 12

    # 5d. Independent recomputation of all 500 whole-tree resamples
    assert len(boot_df) == 500, f"Expected 500 resample rows, got {len(boot_df)}"
    for col, rj in v40["whole_tree_cluster_bootstrap_500"].items():
        vals = boot_df[col].dropna().to_numpy(dtype=float)
        assert len(vals) == int(rj["n_valid"]), f"boot {col} n_valid {len(vals)} != {rj['n_valid']}"
        assert abs(float(np.median(vals)) - float(rj["median"])) < 0.02, f"boot {col} median mismatch"
        assert abs(float(np.percentile(vals, 2.5)) - float(rj["ci95"][0])) < 0.02, f"boot {col} p2.5 mismatch"
        assert abs(float(np.percentile(vals, 97.5)) - float(rj["ci95"][1])) < 0.02, f"boot {col} p97.5 mismatch"

    # 5e. 13/13 paired chromosome opposite rank correlations & 52-tree medians
    assert len(chr_df) == 13 and int((chr_df["rho_f_Rdel"] > 0).sum()) == 13 and int((chr_df["rho_f_Rins"] < 0).sum()) == 13
    assert int(chr_df["n_paired"].sum()) == 2783
    assert len(t52_df) == 52
    assert abs(float(t52_df["directional_partial_reclass_pct"].median()) - float(v40["populus_per_tree52_screens"]["directional_partial"]["median_reclass_pct"])) < 0.02
    assert abs(float(t52_df["ge_120x_drop_of_fixed_pct"].median()) - float(v40["populus_per_tree52_screens"]["ge_120x"]["median_drop_of_fixed_pct"])) < 0.02

    print(
        f"  [PASS] 13/13 paired chromosomes opposite-sign; 52-tree medians verified; "
        f"2,763/561 CN=3 MAE={v40['gene_level_paired_cn3_eval']['all_paired_ase']['maternal_frac_mae_red_pct']:.2f}%/"
        f"{v40['gene_level_paired_cn3_eval']['reclassified_ase']['maternal_frac_mae_red_pct']:.2f}%; "
        f"75 splits & 500 resamples independently recomputed from CSVs!"
    )

    print("\nALL INDEPENDENT CSV VERIFICATIONS PASSED 100%!")


if __name__ == "__main__":
    main()
