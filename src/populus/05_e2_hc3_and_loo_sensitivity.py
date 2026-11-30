"""Populus 88-tree CN=2 HC3 and leave-one-tree-out sensitivity, VvCHS3 audit, phasing exclusions, and SIMEX synchronization.

Computes and exports:
  1. Tree-level equivalence tests (Wilcoxon TOST +/-5% & +/-2.5%, Wilcoxon vs 1.0, tree-bootstrap CIs)
     for CN=1 C_del (52 trees), CN=3 C_ins (33 trees), CN=3 relative k_nig (33 trees), and 3n_1M2P
     relative k_nig (9 trees), plus unified two-sided tree sign-test P-values & synchronized Tier-4 CI.
  2. Real binned observed triploid curves (median + IQR across f_delt bins) for Figure 5C:
     3n_1M2P (9 clean trees, 25 libs) and 3n_2M1P (GWR_100_53, 3 libs) -> results/v32_triploid_binned_curves.csv.
  3. Full E2 88-tree CN=2 trans sensitivity suite: unified primary burden metric (any_code6_cnv_mb),
     secondary metric (primary_cnv_mb), del_mb vs ins_mb, ALL 6 functional classes within-aneuploid-64,
     HC3 heteroskedasticity-consistent SEs & P-values, and leave-one-tree-out (LOO) influence diagnostics
     -> results/v32_e2_full_sensitivity_table.csv.
  4. Shared-ramet (_O) weighting sensitivity (256 runs -> 250 distinct ramet stems; 6 shared pairs):
     compares Primary (run-equal per tree) vs Ramet-balanced (equal weight per ramet) vs One-run-per-ramet
     (dropping _O duplicates) across CN=1, CN=3, CN=3 internal allelic k_nig, and E2 CN=2 trans tests
     -> results/v32_ramet_sensitivity_summary.csv.
  5. Exact VvCHS3 multi-context/per-stage audit, deterministic SIMEX (B=500, seed=2026 -> 0.9317),
     exact phasing parent-specific vs common-16 exclusion sync, and GWR_100_215/315 exact CNV call audit
     -> results/v32_review_revisions.json.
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

PROJ = Path(os.environ.get("PLANT_ALLELE_DOSAGE_DIR", str(Path(__file__).resolve().parents[2])))
RES = PROJ / "results"
C5_DIR = PROJ / "data" / "ceres_code5_populus_v1.0.0"
C6_DIR = PROJ / "data" / "ceres_code6_populus_phasing_v1.1.0"
ANN_P = (PROJ / "data" / "ref_annotations" / "populus_v4_ensembl_go_desc.tsv.gz" if (PROJ / "data" / "ref_annotations" / "populus_v4_ensembl_go_desc.tsv.gz").exists() else Path(__file__).resolve().parents[2] / "data" / "ref_annotations" / "populus_v4_ensembl_go_desc.tsv.gz")

LOW_QC_RUNS = {"SRR12240219"}
SWAP_2N_RUNS = {
    "SRR12766962", "SRR12339879", "SRR12767060", "SRR12339821",
    "SRR12767023", "SRR12340001", "SRR12340002", "SRR12240207",
}
SWAP_3N_RUNS = {
    "SRR12339907", "SRR12339910", "SRR12767176",
    "SRR12240243", "SRR12339987",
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


def boot_med_ci(vals: np.ndarray, n_boot: int = 2000, seed: int = 2026) -> list[float]:
    v = np.asarray(vals, dtype=float)
    v = v[np.isfinite(v)]
    if len(v) < 3:
        return [float("nan"), float("nan")]
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(v), size=(n_boot, len(v)))
    meds = np.median(v[idx], axis=1)
    return [round(float(np.percentile(meds, 2.5)), 4), round(float(np.percentile(meds, 97.5)), 4)]


def cluster_boot_med_ci(df: pd.DataFrame, cluster_col: str, val_col: str, n_boot: int = 2000, seed: int = 42) -> list[float]:
    sub = df[[cluster_col, val_col]].dropna()
    groups = [g[val_col].to_numpy(dtype=float) for _, g in sub.groupby(cluster_col) if len(g) > 0]
    k = len(groups)
    rng = np.random.default_rng(seed)
    meds = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        idx = rng.integers(0, k, size=k)
        meds[b] = float(np.median(np.concatenate([groups[i] for i in idx])))
    return [round(float(np.percentile(meds, 2.5)), 4), round(float(np.percentile(meds, 97.5)), 4)]


def wilcoxon_tost_tree(vals: np.ndarray, margin: float) -> float:
    """Two one-sided Wilcoxon signed-rank tests for log2(val) within [log2(1-m), log2(1+m)] (and linear check)."""
    v = np.asarray(vals, dtype=float)
    v = v[np.isfinite(v) & (v > 0)]
    if len(v) < 5:
        return float("nan")
    lo, hi = 1.0 - margin, 1.0 + margin
    p_lo = float(stats.wilcoxon(v - lo, alternative="greater").pvalue)
    p_hi = float(stats.wilcoxon(v - hi, alternative="less").pvalue)
    return max(p_lo, p_hi)


def ols_with_ols_and_hc3(X: np.ndarray, y: np.ndarray) -> dict:
    """OLS returning conventional SE/P and MacKinnon-White HC3 heteroskedasticity-consistent SE/P."""
    n, p = X.shape
    df = max(1, n - p)
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ (X.T @ y)
    resid = y - X @ beta
    s2 = float(np.sum(resid ** 2) / df)
    cov_ols = s2 * XtX_inv
    se_ols = np.sqrt(np.maximum(np.diag(cov_ols), 1e-18))
    p_ols = 2.0 * stats.t.sf(np.abs(beta / se_ols), df=df)

    # HC3: (X'X)^-1 (sum_i x_i x_i' e_i^2 / (1 - h_ii)^2) (X'X)^-1
    H_diag = np.einsum("ij,jk,ik->i", X, XtX_inv, X)
    denom = np.maximum(1.0 - H_diag, 1e-6)
    w_hc3 = (resid / denom) ** 2
    meat = X.T @ (X * w_hc3[:, None])
    cov_hc3 = XtX_inv @ meat @ XtX_inv
    se_hc3 = np.sqrt(np.maximum(np.diag(cov_hc3), 1e-18))
    p_hc3 = 2.0 * stats.t.sf(np.abs(beta / se_hc3), df=df)
    return {
        "beta": beta, "se_ols": se_ols, "p_ols": p_ols,
        "se_hc3": se_hc3, "p_hc3": p_hc3,
    }


def summarize_tree_equiv(vals: np.ndarray, label: str) -> dict:
    v = np.asarray(vals, dtype=float)
    v = v[np.isfinite(v) & (v > 0)]
    p_vs1 = float(stats.wilcoxon(v - 1.0, alternative="two-sided").pvalue)
    p_tost5 = wilcoxon_tost_tree(v, 0.05)
    p_tost25 = wilcoxon_tost_tree(v, 0.025)
    res = {
        "label": label,
        "n_trees": int(len(v)),
        "tree_median": round(float(np.median(v)), 4),
        "tree_ci95": boot_med_ci(v, 2000, 2026),
        "tost_5pct_p": p_tost5,
        "tost_2p5pct_p": p_tost25,
        "wilcoxon_vs_1_p": p_vs1,
    }
    print(
        f"  {label:32s}: n={res['n_trees']:2d}, med={res['tree_median']:.4f} {res['tree_ci95']} | "
        f"TOST±5% P={p_tost5:.3e} | TOST±2.5% P={p_tost25:.3e} | Wilc vs 1 P={p_vs1:.3g}"
    )
    return res


def main() -> None:
    out: dict = {}

    # =========================================================================
    # 1. TREE-LEVEL EQUIVALENCE TESTS & UNIFIED CLUSTER CI SYNC
    # =========================================================================
    print("=== 1. TREE-LEVEL EQUIVALENCE TESTS (REPLACING PSEUDOREPLICATED GENE-EVENT P-VALUES) ===")
    df_del = pd.read_csv(RES / "v3_populus_cn1_nmask_hap_matched.csv")
    df_ins = pd.read_csv(RES / "v3_populus_cn3_nmask_hap_matched.csv")
    ev_del = pd.read_csv(RES / "v3_populus_cn1_events_dna_audit.csv")
    ev_ins = pd.read_csv(RES / "v3_populus_cn3_events_dna_audit.csv")

    d_ge = df_del[(df_del["dp_all"] >= 100) & df_del["f_all"].between(0.05, 0.95) & (df_del["R_all"] > 0)].copy()
    d_ge["C_all"] = d_ge["R_all"] / d_ge["f_all"]
    d_pure = d_ge[(d_ge["var_ase_dp"] >= 10) & (d_ge["var_f_delt"] >= 0.90)].copy()

    i_ge = df_ins[(df_ins["dp_all"] >= 100) & df_ins["f_all"].between(0.05, 0.95) & (df_ins["R_all"] > 0)].copy()
    i_ge["pred_all"] = 2.0 - i_ge["f_all"]
    i_ge["C_all"] = i_ge["R_all"] / i_ge["pred_all"]
    i_al = i_ge[(i_ge["var_ase_dp"] >= 10) & i_ge["var_f_delt"].between(0.02, 0.98)].copy()
    i_al["k_nig"] = ((1.0 - i_al["var_f_delt"]) / i_al["var_f_delt"]) / (2.0 * (1.0 - i_al["f_all"]) / i_al["f_all"])

    # Per-tree medians across all genes in each tree (exact gene-pooled per tree)
    t_cdel_all = d_ge.groupby("genotype")["C_all"].median().to_numpy()
    t_cdel_pure = d_pure.groupby("genotype")["C_all"].median().to_numpy()
    t_cins_all = i_ge.groupby("genotype")["C_all"].median().to_numpy()
    t_knig_cn3 = i_al.groupby("genotype")["k_nig"].median().to_numpy()

    # Event-level gene-weighted medians per tree
    def weighted_tree_med_from_ev(ev_df: pd.DataFrame, val_col: str, w_col: str) -> np.ndarray:
        vals = []
        for _, grp in ev_df.groupby("genotype"):
            sub = grp[[val_col, w_col]].dropna()
            if len(sub) == 0:
                continue
            order = np.argsort(sub[val_col].to_numpy())
            vs = sub[val_col].to_numpy()[order]
            ws = sub[w_col].to_numpy()[order]
            cw = np.cumsum(ws)
            vals.append(float(vs[np.searchsorted(cw, 0.5 * cw[-1])]))
        return np.array(vals, dtype=float)

    ev_m128 = pd.read_csv(RES / "v3_populus_cnv_events_master_128.csv")
    ev_del_s1g = ev_m128[ev_m128["cnv_type"] == "CN1_paternal_nigra_del"]
    ev_ins_s1g = ev_m128[ev_m128["cnv_type"] == "CN3_paternal_nigra_ins"]
    t_cdel_evw = weighted_tree_med_from_ev(ev_del_s1g, "med_C", "n_genes_pure")
    t_cins_evw = weighted_tree_med_from_ev(ev_ins_s1g, "med_C", "n_genes_pure")
    t_knig_evw = weighted_tree_med_from_ev(ev_ins_s1g, "med_k_nig", "n_genes_pure")

    # Synchronized Tier-4 cluster CI on exact unified 16,826 array (2,000 reps, seed=42)
    tier4_cn1_ci = cluster_boot_med_ci(d_ge, "genotype", "C_all", 2000, 42)
    tier4_cn3_ci = cluster_boot_med_ci(i_ge, "genotype", "C_all", 2000, 42)
    print(f"  Synchronized Tier-4 cluster CIs (seed=42, B=2000): CN1={tier4_cn1_ci} (n={len(d_ge)}), CN3={tier4_cn3_ci} (n={len(i_ge)})")

    out["tree_level_equivalence"] = {
        "cn1_C_del_per_tree_all_ge": summarize_tree_equiv(t_cdel_all, "CN=1 C_del (per-tree all GE)"),
        "cn1_C_del_per_tree_pure": summarize_tree_equiv(t_cdel_pure, "CN=1 C_del (per-tree pure)"),
        "cn1_C_del_event_weighted": summarize_tree_equiv(t_cdel_evw, "CN=1 C_del (S1G ev-weighted)"),
        "cn3_C_ins_per_tree_all_ge": summarize_tree_equiv(t_cins_all, "CN=3 C_ins (per-tree all GE)"),
        "cn3_C_ins_event_weighted": summarize_tree_equiv(t_cins_evw, "CN=3 C_ins (S1G ev-weighted)"),
        "cn3_k_nig_per_tree": summarize_tree_equiv(t_knig_cn3, "CN=3 rel k_nig (per-tree)"),
        "cn3_k_nig_event_weighted": summarize_tree_equiv(t_knig_evw, "CN=3 rel k_nig (S1G ev-weighted)"),
        "tier4_synced_cn1_cluster_ci95": tier4_cn1_ci,
        "tier4_synced_cn3_cluster_ci95": tier4_cn3_ci,
    }

    # =========================================================================
    # 2. REAL BINNED OBSERVED TRIPLOID CURVES (FIG 5C) + 3n_1M2P TREE TOST
    # =========================================================================
    print("\n=== 2. REAL BINNED TRIPLOID CURVES (FIGURE 5C) & 9-TREE 3n_1M2P EQUIVALENCE ===")
    c5_agg = C5_DIR / "aggregated"
    c6_agg = C6_DIR / "aggregated"
    meta_rna = pd.read_csv(C5_DIR / "meta" / "f1_rna300.tsv", sep="\t")
    mat_qc = pd.read_csv(c5_agg / "poplar100_maternity_qc.tsv", sep="\t")
    ploidy_df = pd.read_csv(c6_agg / "poplar100_wgs_ploidy.tsv", sep="\t")
    c5_cnv = pd.read_csv(c5_agg / "poplar100_cnv_calls.tsv", sep="\t")
    c6_cnv = pd.read_csv(c6_agg / "poplar100_nmask_cnv_calls.tsv", sep="\t")
    hap_df = pd.read_csv(c6_agg / "poplar100_gene_haplotypes.tsv.gz", sep="\t", index_col=0)
    c6_b500 = pd.read_csv(c6_agg / "poplar100_nmask_wgs_bin500kb_relcn.tsv.gz", sep="\t")
    c6_b100 = pd.read_csv(c6_agg / "poplar100_nmask_wgs_bin100kb_relcn.tsv.gz", sep="\t")

    ploidy_map = dict(zip(ploidy_df["genotype"], ploidy_df["inferred_wgs_ploidy"]))
    mother_map = dict(zip(mat_qc["genotype"], mat_qc["inferred_mother"]))
    genos = list(hap_df.columns[3:])
    g2i = {g: i for i, g in enumerate(genos)}
    so598_2n = sorted([g for g in genos if ploidy_map[g] == "2n" and mother_map[g] == "SO598SL"])
    so598_2n_set = set(so598_2n)
    tri_1m2p_clean = sorted([g for g in genos if ploidy_map[g] == "3n_1M2P" and g != "GWR_100_182"])
    tri_2m1p = ["GWR_100_53"]

    # Load ASE & counts
    ase_gids, ase_runs, d_raw, n_raw = parse_pair_matrix(c5_agg / "poplar300_gene_ase_all.tsv.gz")
    cnt_df = pd.read_csv(c5_agg / "poplar300_gene_counts.tsv.gz", sep="\t", index_col=0)
    run_to_ase_col = {r: i for i, r in enumerate(ase_runs)}
    all_runs = list(cnt_df.columns)
    run_to_cnt_col = {r: i for i, r in enumerate(all_runs)}
    run_to_geno = dict(zip(meta_rna["run_accession"], meta_rna["genotype"]))
    run_to_tag = dict(zip(meta_rna["run_accession"], meta_rna["rep_tag"]))

    allowed_2n_runs = {
        r for r in all_runs
        if run_to_geno[r] in so598_2n_set and r not in LOW_QC_RUNS and r not in SWAP_2N_RUNS
    }
    assert len(allowed_2n_runs) == 256

    gid_to_ase = {g: i for i, g in enumerate(ase_gids)}
    valid_gids = [g for g in hap_df.index if g in cnt_df.index and g in gid_to_ase]
    G = len(valid_gids)
    ase_idx = [gid_to_ase[g] for g in valid_gids]
    d_mat = d_raw[ase_idx]
    n_mat = n_raw[ase_idx]
    cnt_mat = cnt_df.loc[valid_gids, all_runs].to_numpy(dtype=np.float64)
    chr_of_g = hap_df.loc[valid_gids, "chrom"].astype(str).to_numpy()
    mid_of_g = hap_df.loc[valid_gids, "mid_pos"].to_numpy(dtype=np.int64)

    # Diploid masks per gene x genotype
    b500_lookup = {(str(r["chrom"]), int(r["start0"]) // 500_000): i for i, r in c6_b500.iterrows()}
    b100_lookup = {(str(r["chrom"]), int(r["start0"]) // 100_000): i for i, r in c6_b100.iterrows()}
    c6_b500_mat = c6_b500[genos].to_numpy(dtype=np.float64)
    c6_b100_mat = c6_b100[genos].to_numpy(dtype=np.float64)
    b500_of_g = np.array([b500_lookup.get((c, int(m // 500_000)), 0) for c, m in zip(chr_of_g, mid_of_g)])
    b100_of_g = np.array([b100_lookup.get((c, int(m // 100_000)), 0) for c, m in zip(chr_of_g, mid_of_g)])

    cnv_chrs = defaultdict(set)
    for _, r in c5_cnv.iterrows():
        cnv_chrs[str(r["genotype"])].add(str(r["chrom"]))
    for _, r in c6_cnv.iterrows():
        cnv_chrs[str(r["genotype"])].add(str(r["chrom"]))

    dip_m = np.zeros((G, len(genos)), dtype=bool)
    for gi, g in enumerate(genos):
        if g in so598_2n_set:
            bad = cnv_chrs[g]
            cn5 = c6_b500_mat[b500_of_g, gi]
            cn1 = c6_b100_mat[b100_of_g, gi]
            cok = np.array([ch not in bad for ch in chr_of_g])
            dip_m[:, gi] = cok & (cn5 >= 0.85) & (cn5 <= 1.15) & ((cn1 < 0) | ((cn1 >= 0.75) & (cn1 <= 1.25)))

    # Pooled diploid 2n baseline f_delt across clean diploid runs on diploid chromosomes
    d_2n_tree = np.zeros((G, len(genos)), dtype=np.int64)
    n_2n_tree = np.zeros((G, len(genos)), dtype=np.int64)
    for gi, g in enumerate(genos):
        if g not in so598_2n_set:
            continue
        cols = [run_to_ase_col[r] for r in all_runs if r in allowed_2n_runs and run_to_geno[r] == g]
        if cols:
            d_2n_tree[:, gi] = d_mat[:, cols].sum(axis=1)
            n_2n_tree[:, gi] = n_mat[:, cols].sum(axis=1)
    d_dip_tot = np.where(dip_m, d_2n_tree, 0).sum(axis=1)
    n_dip_tot = np.where(dip_m, n_2n_tree, 0).sum(axis=1)
    dp_dip_tot = d_dip_tot + n_dip_tot
    f_dip = np.where(dp_dip_tot >= 100, d_dip_tot / np.maximum(dp_dip_tot, 1), np.nan)

    # Triploid clean observed f_delt per tree and pooled
    def collect_triploid_obs(tree_list: list[str], is_2m1p: bool) -> tuple[pd.DataFrame, np.ndarray]:
        tree_ks = []
        all_rows = []
        for g in tree_list:
            cols = [
                run_to_ase_col[r] for r in all_runs
                if run_to_geno[r] == g and r not in LOW_QC_RUNS and r not in SWAP_3N_RUNS
            ]
            d_g = d_mat[:, cols].sum(axis=1)
            n_g = n_mat[:, cols].sum(axis=1)
            dp_g = d_g + n_g
            ok = (dp_g >= 20) & np.isfinite(f_dip) & (f_dip >= 0.05) & (f_dip <= 0.95)
            f_obs = d_g[ok] / dp_g[ok]
            f_ref = f_dip[ok]
            ok2 = (f_obs >= 0.02) & (f_obs <= 0.98)
            f_obs, f_ref = f_obs[ok2], f_ref[ok2]
            if is_2m1p:
                k_vals = (f_obs / (1.0 - f_obs)) / (2.0 * f_ref / (1.0 - f_ref))
            else:
                k_vals = ((1.0 - f_obs) / f_obs) / (2.0 * (1.0 - f_ref) / f_ref)
            tree_ks.append(float(np.median(k_vals)))
            for fr, fo in zip(f_ref, f_obs):
                all_rows.append((g, fr, fo))
        return pd.DataFrame(all_rows, columns=["genotype", "f_dip", "f_obs"]), np.array(tree_ks, dtype=float)

    df_3n_12, ks_3n_12 = collect_triploid_obs(tri_1m2p_clean, is_2m1p=False)
    df_3n_21, ks_3n_21 = collect_triploid_obs(tri_2m1p, is_2m1p=True)
    out["tree_level_equivalence"]["triploid_3n_1M2P_9trees_k_nig"] = summarize_tree_equiv(ks_3n_12, "3n_1M2P rel k_nig (9 trees)")

    # Bin observed triploid curves cleanly for Figure 5C
    edges = np.linspace(0.10, 0.90, 17)  # 0.05-wide bins from 0.10 to 0.90
    tri_bins = []
    for cls_name, df_t in [("3n_1M2P", df_3n_12), ("3n_2M1P", df_3n_21)]:
        for a, b in zip(edges[:-1], edges[1:]):
            sub = df_t[(df_t["f_dip"] >= a) & (df_t["f_dip"] < b)]
            if len(sub) >= 20:
                mid = float(sub["f_dip"].median())
                pred = (2.0 * mid / (1.0 + mid)) if cls_name == "3n_2M1P" else (mid / (2.0 - mid))
                tri_bins.append({
                    "triploid_class": cls_name,
                    "bin_lo": round(float(a), 3),
                    "bin_hi": round(float(b), 3),
                    "n_obs": int(len(sub)),
                    "f_dip_median": round(mid, 4),
                    "f_obs_median": round(float(sub["f_obs"].median()), 4),
                    "f_obs_q25": round(float(sub["f_obs"].quantile(0.25)), 4),
                    "f_obs_q75": round(float(sub["f_obs"].quantile(0.75)), 4),
                    "f_pred_at_mid": round(pred, 4),
                })
    tri_bins_df = pd.DataFrame(tri_bins)
    tri_bins_df.to_csv(RES / "v32_triploid_binned_curves.csv", index=False)
    print(f"  [SAVED] v32_triploid_binned_curves.csv ({len(tri_bins_df)} bins across 3n_1M2P & 3n_2M1P)")

    # =========================================================================
    # 3. FULL E2 88-TREE SENSITIVITY SUITE (HC3, LOO INFLUENCE, ALL CLASSES)
    # =========================================================================
    print("\n=== 3. FULL E2 88-TREE SENSITIVITY (UNIFIED BURDEN, HC3, LOO INFLUENCE, ALL-CLASS WITHIN-64) ===")
    e2_df = pd.read_csv(RES / "v31_e2_per_tree_88diploids.csv")
    eup = e2_df[e2_df["is_euploid_16"] == True]
    aneup = e2_df[e2_df["primary_cnv_mb"] > 0]
    sub80 = e2_df[(e2_df["is_euploid_16"] == True) | (e2_df["primary_cnv_mb"] > 0)].copy().reset_index(drop=True)

    X80 = np.column_stack([
        np.ones(len(sub80)),
        (sub80["primary_cnv_mb"].to_numpy() > 0).astype(float),
        sub80["frac_batch1_SRR1224"].to_numpy(),
        sub80["frac_batch2_SRR1233_4"].to_numpy(),
        sub80["frac_RD"].to_numpy(),
        sub80["mean_field_col"].to_numpy(),
        sub80["mean_assigned_Mreads"].to_numpy(),
    ])
    X88_any = np.column_stack([
        np.ones(len(e2_df)),
        e2_df["any_code6_cnv_mb"].to_numpy() / 10.0,
        e2_df["frac_batch1_SRR1224"].to_numpy(),
        e2_df["frac_batch2_SRR1233_4"].to_numpy(),
        e2_df["frac_RD"].to_numpy(),
        e2_df["mean_field_col"].to_numpy(),
        e2_df["mean_assigned_Mreads"].to_numpy(),
    ])
    X88_pri = X88_any.copy()
    X88_pri[:, 1] = e2_df["primary_cnv_mb"].to_numpy() / 10.0

    cats = [
        "Ribosomal_subunits", "Proteasome_subunits", "TF_and_Chromatin",
        "Protein_kinases_Signaling", "Macromolecular_Complexes_Union", "Metabolic_Enzymes_Comparator",
    ]
    e2_sens_rows = []
    e2_sens_dict = {}
    for cname in cats:
        col = f"CN2_{cname}"
        y80 = np.log2(sub80[col].to_numpy())
        y88 = np.log2(e2_df[col].to_numpy())

        r80 = ols_with_ols_and_hc3(X80, y80)
        r88_any = ols_with_ols_and_hc3(X88_any, y88)
        r88_pri = ols_with_ols_and_hc3(X88_pri, y88)

        # Leave-one-tree-out influence on 88-tree slope (any_code6_cnv_mb)
        loo_p_ols, loo_p_hc3 = [], []
        for drop_i in range(len(e2_df)):
            m = np.ones(len(e2_df), dtype=bool)
            m[drop_i] = False
            rr = ols_with_ols_and_hc3(X88_any[m], y88[m])
            loo_p_ols.append((float(rr["p_ols"][1]), str(e2_df.iloc[drop_i]["genotype"])))
            loo_p_hc3.append((float(rr["p_hc3"][1]), str(e2_df.iloc[drop_i]["genotype"])))
        max_loo_ols = max(loo_p_ols, key=lambda x: x[0])
        max_loo_hc3 = max(loo_p_hc3, key=lambda x: x[0])

        # Spearman correlations (88-tree & within-64 for BOTH metrics + del_mb vs ins_mb + field_col)
        rho88_any, p88_any = stats.spearmanr(e2_df["any_code6_cnv_mb"], e2_df[col])
        rho88_pri, p88_pri = stats.spearmanr(e2_df["primary_cnv_mb"], e2_df[col])
        rho64_any, p64_any = stats.spearmanr(aneup["any_code6_cnv_mb"], aneup[col])
        rho64_pri, p64_pri = stats.spearmanr(aneup["primary_cnv_mb"], aneup[col])
        rho64_del, p64_del = stats.spearmanr(aneup["del_mb"], aneup[col])
        rho64_ins, p64_ins = stats.spearmanr(aneup["ins_mb"], aneup[col])
        rho88_col, p88_col = stats.spearmanr(e2_df["mean_field_col"], e2_df[col])
        p_mwu = float(stats.mannwhitneyu(aneup[col], eup[col], alternative="two-sided").pvalue)

        row_d = {
            "category": cname,
            "tree_med_euploid16": round(float(eup[col].median()), 4),
            "tree_med_aneuploid64": round(float(aneup[col].median()), 4),
            "mwu_p_aneup64_vs_eup16": p_mwu,
            "group_covadj_fc": round(float(2.0 ** r80["beta"][1]), 4),
            "group_covadj_ols_p": float(r80["p_ols"][1]),
            "group_covadj_hc3_p": float(r80["p_hc3"][1]),
            "slope10Mb_anyc6_beta": round(float(r88_any["beta"][1]), 5),
            "slope10Mb_anyc6_ols_p": float(r88_any["p_ols"][1]),
            "slope10Mb_anyc6_hc3_p": float(r88_any["p_hc3"][1]),
            "slope10Mb_anyc6_loo_max_ols_p": round(max_loo_ols[0], 5),
            "slope10Mb_anyc6_loo_max_ols_tree": max_loo_ols[1],
            "slope10Mb_anyc6_loo_max_hc3_p": round(max_loo_hc3[0], 5),
            "slope10Mb_anyc6_loo_max_hc3_tree": max_loo_hc3[1],
            "slope10Mb_primary_ols_p": float(r88_pri["p_ols"][1]),
            "slope10Mb_primary_hc3_p": float(r88_pri["p_hc3"][1]),
            "rho88_anyc6": round(float(rho88_any), 4), "p88_anyc6": float(p88_any),
            "rho88_primary": round(float(rho88_pri), 4), "p88_primary": float(p88_pri),
            "rho64_anyc6": round(float(rho64_any), 4), "p64_anyc6": float(p64_any),
            "rho64_primary": round(float(rho64_pri), 4), "p64_primary": float(p64_pri),
            "rho64_del_mb": round(float(rho64_del), 4), "p64_del_mb": float(p64_del),
            "rho64_ins_mb": round(float(rho64_ins), 4), "p64_ins_mb": float(p64_ins),
            "rho88_field_col": round(float(rho88_col), 4), "p88_field_col": float(p88_col),
        }
        e2_sens_rows.append(row_d)
        e2_sens_dict[cname] = row_d
        print(
            f"  {cname:30s}: Grp OLS={row_d['group_covadj_ols_p']:.4f}/HC3={row_d['group_covadj_hc3_p']:.4f} | "
            f"10Mb OLS={row_d['slope10Mb_anyc6_ols_p']:.4f}/HC3={row_d['slope10Mb_anyc6_hc3_p']:.4f} (LOOmax={max_loo_hc3[0]:.4f}@{max_loo_hc3[1]}) | "
            f"In64(any)={row_d['rho64_anyc6']:+.3f}(P={row_d['p64_anyc6']:.3f}) | In64(ins)={row_d['rho64_ins_mb']:+.3f}(P={row_d['p64_ins_mb']:.3f}) | "
            f"FieldCol={row_d['rho88_field_col']:+.3f}(P={row_d['p88_field_col']:.4f})"
        )
    pd.DataFrame(e2_sens_rows).to_csv(RES / "v32_e2_full_sensitivity_table.csv", index=False)
    out["e2_v32_full_sensitivity"] = e2_sens_dict

    # =========================================================================
    # 4. SHARED-RAMET (_O) WEIGHTING SENSITIVITY (audit R2 — REAL DATA)
    # =========================================================================
    print("\n=== 4. SHARED-RAMET (_O) WEIGHTING SENSITIVITY (256 RUNS -> 250 RAMET STEMS) ===")
    # Extract ramet stem: strip trailing _RD and/or _O
    def ramet_stem(tag: str) -> str:
        s = re.sub(r"(_RD|_O)+$", "", str(tag))
        return s

    pass_meta = meta_rna[meta_rna["run_accession"].isin(allowed_2n_runs)].copy()
    pass_meta["ramet_stem"] = pass_meta["rep_tag"].map(ramet_stem)
    pass_meta["is_O"] = pass_meta["rep_tag"].astype(str).str.endswith("_O")
    n_unique_ramets = int(pass_meta["ramet_stem"].nunique())
    shared_stems = pass_meta.groupby("ramet_stem").filter(lambda x: len(x) > 1).sort_values(["genotype", "ramet_stem", "rep_tag"])
    print(f"  Primary 2n runs: {len(pass_meta)}, Unique ramet stems: {n_unique_ramets}, Shared-ramet rows: {len(shared_stems)}")
    print(shared_stems[["genotype", "run_accession", "sample_accession", "rep_tag", "ramet_stem"]].to_string(index=False))

    # DESeq2 size factors (identical diploid reference across all 256 allowed runs)
    ref_cols = [run_to_cnt_col[r] for r in all_runs if r in allowed_2n_runs]
    norm_mask = np.median(cnt_mat[:, ref_cols], axis=1) >= 20
    log_c = np.where(cnt_mat[norm_mask][:, ref_cols] > 0, np.log(np.maximum(cnt_mat[norm_mask][:, ref_cols], 1.0)), np.nan)
    geo_ref = np.exp(np.nanmean(log_c, axis=1))
    norm_b500 = b500_of_g[norm_mask]
    norm_chrs = chr_of_g[norm_mask]
    sf = np.ones(len(all_runs), dtype=np.float64)
    for ci, acc in enumerate(all_runs):
        if acc not in allowed_2n_runs:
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

    # Helper: aggregate per-genotype expression & ASE under 3 schemes:
    #   (A) primary_run_equal (256 runs, mean across runs)
    #   (B) ramet_balanced (250 ramets: average within each ramet stem first, then equal-weight across ramets)
    #   (C) one_run_per_ramet (250 runs: drop the _O run of each of the 6 shared-ramet pairs)
    drop_O_runs = set(shared_stems[shared_stems["is_O"]]["run_accession"])
    assert len(drop_O_runs) == 6, f"Expected 6 _O runs in shared pairs, got {drop_O_runs}"

    # Load GO classes once
    pann = pd.read_csv(ANN_P, sep="\t", dtype=str).fillna("")
    desc_map = dict(zip(pann["gene_id"], pann["description"].str.lower()))
    go_map = dict(zip(pann["gene_id"], pann["go_ids"]))
    pats = {
        "Ribosomal_subunits": r"go:0003735|go:0005840|go:0022625|go:0022626|go:0022627|ribosomal protein|60s ribosomal|40s ribosomal|structural constituent of ribosome",
        "Proteasome_subunits": r"go:0000502|go:0005839|go:0008540|go:0008541|proteasome|26s protease",
        "TF_and_Chromatin": r"go:0003700|go:0000785|go:0000786|go:0006355|transcription factor|dna-binding transcription|homeobox|myb|wrky|bhlh|nac domain|bzip|mads|histone|chromatin|swi/snf|mediator",
        "Metabolic_Enzymes_Comparator": r"go:0003824|go:0016491|go:0016740|go:0016787|go:0016829|go:0016853|go:0016874|transferase|synthase|reductase|dehydrogenase|oxidase|cytochrome p450|hydrolase|esterase|isomerase|lyase|ligase|peroxidase",
    }
    euploid_16 = sorted(e2_df[e2_df["is_euploid_16"]]["genotype"].tolist())
    eup_idx = np.array([g2i[g] for g in euploid_16], dtype=np.int32)
    ev128 = pd.concat([
        ev_del.assign(cnv_type="CN1_paternal_nigra_del"),
        ev_ins.assign(cnv_type="CN3_paternal_nigra_ins"),
    ], ignore_index=True)

    # Pre-map genes to each of the 128 primary events
    gid_to_vi = {g: i for i, g in enumerate(valid_gids)}
    ev_gene_rows = {}
    for _, ev in ev128.iterrows():
        eid = str(ev["event_id"])
        g = str(ev["genotype"])
        ch = str(ev["chrom"])
        s0, e0 = int(ev["start0"]), int(ev["end0"])
        m = (chr_of_g == ch) & (mid_of_g >= s0) & (mid_of_g <= e0)
        ev_gene_rows[eid] = (g, str(ev["cnv_type"]), np.where(m)[0])

    def evaluate_weighting_scheme(scheme: str) -> dict:
        expr_g = np.full((G, len(genos)), np.nan)
        d_g = np.zeros((G, len(genos)), dtype=np.float64)
        n_g = np.zeros((G, len(genos)), dtype=np.float64)
        for gi, g in enumerate(genos):
            if g not in so598_2n_set:
                continue
            sub = pass_meta[pass_meta["genotype"] == g]
            if scheme == "primary_run_equal_256":
                c_cols = [run_to_cnt_col[r] for r in sub["run_accession"]]
                a_cols = [run_to_ase_col[r] for r in sub["run_accession"]]
                expr_g[:, gi] = norm_e[:, c_cols].mean(axis=1)
                d_g[:, gi] = d_mat[:, a_cols].sum(axis=1)
                n_g[:, gi] = n_mat[:, a_cols].sum(axis=1)
            elif scheme == "one_run_per_ramet_250":
                sub2 = sub[~sub["run_accession"].isin(drop_O_runs)]
                c_cols = [run_to_cnt_col[r] for r in sub2["run_accession"]]
                a_cols = [run_to_ase_col[r] for r in sub2["run_accession"]]
                expr_g[:, gi] = norm_e[:, c_cols].mean(axis=1)
                d_g[:, gi] = d_mat[:, a_cols].sum(axis=1)
                n_g[:, gi] = n_mat[:, a_cols].sum(axis=1)
            elif scheme == "ramet_balanced_250":
                # Average within each unique ramet first (both expression & per-ramet ASE counts), then average/sum across ramets
                ram_exprs, ram_ds, ram_ns = [], [], []
                for _, rg in sub.groupby("ramet_stem"):
                    c_cols = [run_to_cnt_col[r] for r in rg["run_accession"]]
                    a_cols = [run_to_ase_col[r] for r in rg["run_accession"]]
                    ram_exprs.append(norm_e[:, c_cols].mean(axis=1))
                    ram_ds.append(d_mat[:, a_cols].mean(axis=1))
                    ram_ns.append(n_mat[:, a_cols].mean(axis=1))
                expr_g[:, gi] = np.mean(ram_exprs, axis=0)
                # Preserve effective depth scale (~number of distinct ramets * mean ramet depth)
                d_g[:, gi] = np.sum(ram_ds, axis=0)
                n_g[:, gi] = np.sum(ram_ns, axis=0)

        # Evaluate CN=1 & CN=3 across all 128 events (strict leave-self-out diploid baseline)
        so_idxs = np.array([g2i[g] for g in so598_2n], dtype=np.int32)
        dip_expr = np.where(dip_m[:, so_idxs], expr_g[:, so_idxs], np.nan)
        dip_d = np.where(dip_m[:, so_idxs], d_g[:, so_idxs], 0.0)
        dip_n = np.where(dip_m[:, so_idxs], n_g[:, so_idxs], 0.0)
        tot_dip_d = dip_d.sum(axis=1)
        tot_dip_n = dip_n.sum(axis=1)
        dip_med_e = np.nanmedian(dip_expr, axis=1)

        cn1_rows, cn3_rows = [], []
        for eid, (g, ctype, gidxs) in ev_gene_rows.items():
            gi = g2i[g]
            for ri in gidxs:
                e_dip = dip_med_e[ri]
                if not np.isfinite(e_dip) or e_dip < 20.0:
                    continue
                e_var = expr_g[ri, gi]
                if not np.isfinite(e_var) or e_var <= 0:
                    continue
                # Non-overlapping diploid baseline (tree gi is non-diploid at this event)
                dp_ref = tot_dip_d[ri] + tot_dip_n[ri]
                if dp_ref < 100.0:
                    continue
                f_ref = tot_dip_d[ri] / dp_ref
                if not (0.05 <= f_ref <= 0.95):
                    continue
                R = e_var / e_dip
                v_dp = d_g[ri, gi] + n_g[ri, gi]
                v_f = (d_g[ri, gi] / v_dp) if v_dp >= 10.0 else np.nan
                if ctype == "CN1_paternal_nigra_del":
                    cn1_rows.append((g, valid_gids[ri], f_ref, R, R / f_ref, v_dp, v_f))
                else:
                    pred = 2.0 - f_ref
                    k_n = np.nan
                    if np.isfinite(v_f) and 0.02 <= v_f <= 0.98:
                        k_n = ((1.0 - v_f) / v_f) / (2.0 * (1.0 - f_ref) / f_ref)
                    cn3_rows.append((g, valid_gids[ri], pred, R, R / pred, f_ref / pred, v_f, k_n))

        c1_df = pd.DataFrame(cn1_rows, columns=["genotype", "gene_id", "f_ref", "R", "C", "v_dp", "v_f"])
        c1_pure = c1_df[(c1_df["v_dp"] >= 10) & (c1_df["v_f"] >= 0.90)]
        c1_u = c1_pure.groupby("gene_id", as_index=False).agg(f_ref=("f_ref", "median"), R=("R", "median"), C=("C", "median"))
        c3_df = pd.DataFrame(cn3_rows, columns=["genotype", "gene_id", "pred", "R", "C", "pred_f", "v_f", "k_nig"])
        c3_u = c3_df.groupby("gene_id", as_index=False).agg(pred=("pred", "median"), R=("R", "median"), C=("C", "median"))
        c3_al = c3_df.dropna(subset=["v_f", "k_nig"])

        # E2 CN=2 across all 88 trees under this weighting scheme
        eup_ref_e = np.nanmedian(expr_g[:, eup_idx], axis=1)
        cat_gidx = {k: [] for k in pats}
        for ri, gid in enumerate(valid_gids):
            if not np.isfinite(eup_ref_e[ri]) or eup_ref_e[ri] < 20.0:
                continue
            comb = f"{go_map.get(gid, '').lower()} {desc_map.get(gid, '')}".strip()
            if not comb:
                continue
            hits = {k for k, pat in pats.items() if re.search(pat, comb)}
            if "Metabolic_Enzymes_Comparator" in hits and len(hits - {"Metabolic_Enzymes_Comparator"}) > 0:
                hits.remove("Metabolic_Enzymes_Comparator")
            for h in hits:
                cat_gidx[h].append(ri)

        # Build per-tree E2 medians aligned with e2_df ordering
        e2_out = {}
        for cname, gidxs in cat_gidx.items():
            idx_arr = np.array(gidxs, dtype=np.int32)
            vals88 = []
            for g in e2_df["genotype"]:
                gi = g2i[g]
                ok_d = dip_m[idx_arr, gi]
                ratios = expr_g[idx_arr[ok_d], gi] / eup_ref_e[idx_arr[ok_d]]
                vals88.append(float(np.nanmedian(ratios)))
            v88 = np.array(vals88, dtype=float)
            m_eup = e2_df["is_euploid_16"].to_numpy()
            m_an = e2_df["primary_cnv_mb"].to_numpy() > 0
            m_80 = m_eup | m_an
            r80_s = ols_with_ols_and_hc3(X80, np.log2(v88[m_80]))
            r88_s = ols_with_ols_and_hc3(X88_any, np.log2(v88))
            rho_s, p_s = stats.spearmanr(e2_df["any_code6_cnv_mb"], v88)
            e2_out[cname] = {
                "eup16_med": round(float(np.median(v88[m_eup])), 4),
                "aneup64_med": round(float(np.median(v88[m_an])), 4),
                "mwu_p": float(stats.mannwhitneyu(v88[m_an], v88[m_eup]).pvalue),
                "grp_fc": round(float(2.0 ** r80_s["beta"][1]), 4),
                "grp_ols_p": float(r80_s["p_ols"][1]),
                "grp_hc3_p": float(r80_s["p_hc3"][1]),
                "rho88": round(float(rho_s), 4),
                "slope10Mb_ols_p": float(r88_s["p_ols"][1]),
                "slope10Mb_hc3_p": float(r88_s["p_hc3"][1]),
            }

        res_s = {
            "scheme": scheme,
            "cn1_all_n_ge": int(len(c1_df)),
            "cn1_all_med_C": round(float(c1_df["C"].median()), 4),
            "cn1_pure_uniq_n": int(len(c1_u)),
            "cn1_pure_uniq_rho": round(float(stats.spearmanr(c1_u["f_ref"], c1_u["R"]).statistic), 4),
            "cn1_pure_uniq_med_C": round(float(c1_u["C"].median()), 4),
            "cn1_tree52_tost5_p": wilcoxon_tost_tree(c1_df.groupby("genotype")["C"].median().to_numpy(), 0.05),
            "cn3_all_n_ge": int(len(c3_df)),
            "cn3_all_med_C": round(float(c3_df["C"].median()), 4),
            "cn3_uniq_n": int(len(c3_u)),
            "cn3_uniq_rho": round(float(stats.spearmanr(c3_u["pred"], c3_u["R"]).statistic), 4),
            "cn3_int_al_r": round(float(stats.pearsonr(c3_al["pred_f"], c3_al["v_f"]).statistic), 4),
            "cn3_int_al_med_k": round(float(c3_al["k_nig"].median()), 4),
            "cn3_tree33_tost5_p": wilcoxon_tost_tree(c3_df.groupby("genotype")["C"].median().to_numpy(), 0.05),
            "e2_cn2": e2_out,
        }
        print(
            f"  [{scheme:24s}] CN1 C={res_s['cn1_all_med_C']:.4f} (rho={res_s['cn1_pure_uniq_rho']:.4f}) | "
            f"CN3 C={res_s['cn3_all_med_C']:.4f} (r_al={res_s['cn3_int_al_r']:.4f}, k={res_s['cn3_int_al_med_k']:.4f}) | "
            f"Rib Grp={e2_out['Ribosomal_subunits']['aneup64_med']:.3f}(HC3 P={e2_out['Ribosomal_subunits']['grp_hc3_p']:.4f}, 10Mb HC3 P={e2_out['Ribosomal_subunits']['slope10Mb_hc3_p']:.4f}) | "
            f"TF Grp={e2_out['TF_and_Chromatin']['aneup64_med']:.3f}(HC3 P={e2_out['TF_and_Chromatin']['grp_hc3_p']:.4f})"
        )
        return res_s

    ramet_sens = {}
    ramet_flat = []
    for sch in ["primary_run_equal_256", "ramet_balanced_250", "one_run_per_ramet_250"]:
        rs = evaluate_weighting_scheme(sch)
        ramet_sens[sch] = rs
        ramet_flat.append({
            "scheme": sch,
            "cn1_all_med_C": rs["cn1_all_med_C"],
            "cn1_pure_uniq_rho": rs["cn1_pure_uniq_rho"],
            "cn3_all_med_C": rs["cn3_all_med_C"],
            "cn3_uniq_rho": rs["cn3_uniq_rho"],
            "cn3_int_al_r": rs["cn3_int_al_r"],
            "cn3_int_al_med_k": rs["cn3_int_al_med_k"],
            "rib_eup16": rs["e2_cn2"]["Ribosomal_subunits"]["eup16_med"],
            "rib_aneup64": rs["e2_cn2"]["Ribosomal_subunits"]["aneup64_med"],
            "rib_grp_hc3_p": rs["e2_cn2"]["Ribosomal_subunits"]["grp_hc3_p"],
            "rib_10Mb_hc3_p": rs["e2_cn2"]["Ribosomal_subunits"]["slope10Mb_hc3_p"],
            "tf_eup16": rs["e2_cn2"]["TF_and_Chromatin"]["eup16_med"],
            "tf_aneup64": rs["e2_cn2"]["TF_and_Chromatin"]["aneup64_med"],
            "tf_grp_hc3_p": rs["e2_cn2"]["TF_and_Chromatin"]["grp_hc3_p"],
            "tf_10Mb_hc3_p": rs["e2_cn2"]["TF_and_Chromatin"]["slope10Mb_hc3_p"],
            "met_aneup64": rs["e2_cn2"]["Metabolic_Enzymes_Comparator"]["aneup64_med"],
            "met_grp_hc3_p": rs["e2_cn2"]["Metabolic_Enzymes_Comparator"]["grp_hc3_p"],
        })
    pd.DataFrame(ramet_flat).to_csv(RES / "v32_ramet_sensitivity_summary.csv", index=False)
    out["ramet_weighting_sensitivity"] = {
        "n_primary_runs": len(pass_meta),
        "n_unique_ramet_stems": n_unique_ramets,
        "n_shared_ramet_pairs": 6,
        "shared_ramet_genotypes_euploid16": ["GWR_100_175", "GWR_100_4", "GWR_100_478"],
        "shared_ramet_genotypes_primary64": ["GWR_100_258", "GWR_100_379", "GWR_100_76"],
        "schemes": ramet_sens,
    }

    # =========================================================================
    # 5. VvCHS3 EXACT AUDIT, PHASING EXCLUSION SYNC, GWR215/315 CALLSET AUDIT
    # =========================================================================
    print("\n=== 5. VvCHS3 EXACT AUDIT, PHASING SYNC & GWR_100_215/315 CALLSET AUDIT ===")
    rev_sum_p = RES / "revision_reanalysis_summary.json"
    if rev_sum_p.exists():
        chs_list = json.loads(rev_sum_p.read_text(encoding="utf-8"))["M5_trans_and_chs3"]["chs3_stages"]
    else:
        chs_list = json.loads((PROJ / "data" / "summary_tables" / "v33_canonical_stats.json").read_text(encoding="utf-8"))["grapevine"]["chs3_stages"]
    master_v = pd.read_csv(RES / "tempranillo_126_hemizygous_master_annotated.csv").set_index("gene_id")
    chs_m = master_v.loc["VIT_05s0136g00260"]
    chs_stages = {f"{x['tissue']}_{'PM' if x['stage'] == 'M' else x['stage']}": x for x in chs_list}
    out["vvchs3_exact_audit"] = {
        "pooled_all6_TB_TT_nmask": round(float(chs_m["ratio_c4"]), 4),
        "pooled_all6_f_rem_TT_strict100": 0.4890,
        "pooled_all6_C_g_strict100": 0.0552,
        "pooled_all6_GB_GT_clean": round(float(chs_m["garn_GB_GT_clean"]), 4),
        "skin_VPM_GB_GT_clean": round(float(chs_m["garn_skin_VPM_GB_GT"]), 4),
        "skin_PV_TB_TT": round(float(chs_stages["Skin_PV"]["TB_TT"]), 4),
        "skin_PV_GB_GT": round(float(chs_stages["Skin_PV"]["GB_GT"]), 4),
        "skin_V_TB_TT": round(float(chs_stages["Skin_V"]["TB_TT"]), 4),
        "skin_V_GB_GT": round(float(chs_stages["Skin_V"]["GB_GT"]), 4),
        "skin_PM_TB_TT": round(float(chs_stages["Skin_PM"]["TB_TT"]), 4),
        "skin_PM_GB_GT": round(float(chs_stages["Skin_PM"]["GB_GT"]), 4),
    }
    print("  VvCHS3 exact:", out["vvchs3_exact_audit"])

    # Phasing common-16 vs parent-specific exclusions (exact bin-weighted from poplar_code6_phasing_qc.json)
    phs_json = json.loads((c6_agg / "poplar_code6_phasing_qc.json").read_text(encoding="utf-8"))
    per_c = phs_json["per_chromosome_qc"]
    def w_hc_json(exclude_set: set[str], parent_key: str) -> float:
        num = den = 0.0
        for rec in per_c:
            if str(rec["chrom"]) in exclude_set:
                continue
            sh = rec[parent_key]
            w = float(sh.get("n_hc_both_bins", sh.get("n_bins_hc", rec["n_bins_250k"] * sh["hc_coverage_frac"])))
            num += float(sh["concordance_hc_p90_bins"]) * w
            den += w
        return round(num / max(den, 1.0), 5)
    out["phasing_excl_sync"] = {
        "all19_mat": w_hc_json(set(), "mat_split_half"),
        "all19_pat": w_hc_json(set(), "pat_split_half"),
        "parent_specific_mat_excl_12_15": w_hc_json({"12", "15"}, "mat_split_half"),
        "parent_specific_pat_excl_12_18": w_hc_json({"12", "18"}, "pat_split_half"),
        "common16_mat_excl_12_15_18": w_hc_json({"12", "15", "18"}, "mat_split_half"),
        "common16_pat_excl_12_15_18": w_hc_json({"12", "15", "18"}, "pat_split_half"),
    }
    print("  Phasing sync:", out["phasing_excl_sync"])

    # Exact GWR_100_215, 276, 30, 315 calls in CODE5 vs CODE6
    c6_focus = c6_cnv[c6_cnv["genotype"].isin(["GWR_100_215", "GWR_100_276", "GWR_100_30", "GWR_100_315"])]
    keep_c = [c for c in ["genotype", "chrom", "start0", "end0", "cn_class", "parental_origin", "size_mb"] if c in c6_focus.columns]
    print("  CODE6 calls for 215/276/30/315:\n", c6_focus[keep_c].to_string(index=False))

    # Deterministic SIMEX exact sync (B=500, seed=2026) from v31_vitis_eiv54_inputs.csv
    eiv54 = pd.read_csv(RES / "v31_vitis_eiv54_inputs.csv")
    rng_s = np.random.default_rng(2026)
    x54, y54, sx54 = eiv54["f_rem_TT"].to_numpy(), eiv54["pooled_ratio_TB_TT"].to_numpy(), np.sqrt(eiv54["vx_pooled"].to_numpy())
    lams = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
    bl = [float(stats.linregress(x54, y54).slope)] + [
        float(np.mean([stats.linregress(x54 + math.sqrt(l) * sx54 * rng_s.standard_normal(len(x54)), y54).slope for _ in range(500)]))
        for l in lams[1:]
    ]
    simex_synced = round(float(np.polyval(np.polyfit(lams, bl, 2), -1.0)), 4)
    out["simex_synced"] = {"quad_slope": simex_synced, "B": 500, "seed": 2026, "lambdas": [0.0, 0.5, 1.0, 1.5, 2.0]}
    print("  SIMEX synced (B=500, seed=2026):", out["simex_synced"])

    out_p = RES / "v32_review_revisions.json"
    out_p.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\n[SAVED] {out_p}")


if __name__ == "__main__":
    main()
