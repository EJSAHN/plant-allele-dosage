"""Populus tree-level equivalence tests, binned triploid curves, CN=3 relative allelic scaling (ASE >= 20),
and shared-ramet weighting sensitivity under synchronized primary filters.

Enforces primary-filter parity across all downstream Populus summaries:
  1. CN=3 relative k_nig per-tree TOST uses exact var_ase_dp >= 20 (n = 9,151 gene-events across 33 trees).
  2. Triploid Fig 5C observed binned curves + 9-tree 3n_1M2P TOST use the primary E1 filter:
     vdp >= 30, excluding chromosomes in cnv_chrs[g], f2n_all in [0.05, 0.95], vf in [0.02, 0.98]
     on the primary valid_gids universe -> asserts exact n = 143,823 (3n_1M2P) and n = 19,609 (3n_2M1P).
  3. Ramet weighting sensitivity (primary_run_equal_256 vs ramet_balanced_250 vs one_run_per_ramet_250)
     uses the primary valid_gids universe, DESeq2 normalization, 500-kb event boundary trimming (>1 Mb),
     dip_mask.sum() >= 20, var_ase_dp >= 20 (CN=3 k_nig), and all 6 GO functional classes:
     asserts primary_run_equal_256 reproduces EXACT primary counts & medians
     (16,826 / 8,211 / 9,370 / 6,987 / 9,151; C_del=1.0213, C_ins=0.9901, Rib 0.9993->1.1279)!
     Also reports fixed-ID weighting comparison holding primary gene-event IDs constant.
  4. Exports standalone per-tree input CSV `results/v33_tree_level_endpoints.csv`
     (columns: endpoint, scheme, genotype, n_eligible_genes, value) so external verifiers can
     recompute every tree-level median, bootstrap CI (seed=2026), Wilcoxon vs 1.0, and raw/log2 TOST!
  5. Produces clean synchronized `results/v33_cnv_fingerprint_audit_300runs.csv` (with corrected
     GWR_100_315 CN=1 sub-segment and GWR_100_215 maternal-overlap notes).
"""
from __future__ import annotations

import gzip
import json
import os
import re
import sys
from collections import defaultdict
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


def wilcoxon_tost_raw(vals: np.ndarray, margin: float) -> float:
    """Two one-sided Wilcoxon signed-rank tests on the raw ratio scale for location within [1 - margin, 1 + margin]."""
    v = np.asarray(vals, dtype=float)
    v = v[np.isfinite(v) & (v > 0)]
    if len(v) < 5:
        return float("nan")
    lo, hi = 1.0 - margin, 1.0 + margin
    p_lo = float(stats.wilcoxon(v - lo, alternative="greater").pvalue)
    p_hi = float(stats.wilcoxon(v - hi, alternative="less").pvalue)
    return max(p_lo, p_hi)


def wilcoxon_tost_log2(vals: np.ndarray, margin: float) -> float:
    """Two one-sided Wilcoxon signed-rank tests on log2(ratio) within [log2(1 - margin), log2(1 + margin)]."""
    v = np.asarray(vals, dtype=float)
    v = v[np.isfinite(v) & (v > 0)]
    if len(v) < 5:
        return float("nan")
    lv = np.log2(v)
    p_lo = float(stats.wilcoxon(lv - np.log2(1.0 - margin), alternative="greater").pvalue)
    p_hi = float(stats.wilcoxon(lv - np.log2(1.0 + margin), alternative="less").pvalue)
    return max(p_lo, p_hi)


def ols_with_ols_and_hc3(X: np.ndarray, y: np.ndarray) -> dict:
    """OLS returning conventional SE/P and MacKinnon-White HC3 heteroskedasticity-consistent SE/P."""
    n, p = X.shape
    df = max(1, n - p)
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ (X.T @ y)
    resid = y - X @ beta
    s2 = float(np.sum(resid ** 2) / df)
    se_ols = np.sqrt(np.maximum(np.diag(s2 * XtX_inv), 1e-18))
    p_ols = 2.0 * stats.t.sf(np.abs(beta / se_ols), df=df)

    H_diag = np.einsum("ij,jk,ik->i", X, XtX_inv, X)
    denom = np.maximum(1.0 - H_diag, 1e-6)
    w_hc3 = (resid / denom) ** 2
    cov_hc3 = XtX_inv @ (X.T @ (X * w_hc3[:, None])) @ XtX_inv
    se_hc3 = np.sqrt(np.maximum(np.diag(cov_hc3), 1e-18))
    p_hc3 = 2.0 * stats.t.sf(np.abs(beta / se_hc3), df=df)
    return {"beta": beta, "se_ols": se_ols, "p_ols": p_ols, "se_hc3": se_hc3, "p_hc3": p_hc3}


def summarize_tree_equiv(vals: np.ndarray, label: str) -> dict:
    v = np.asarray(vals, dtype=float)
    v = v[np.isfinite(v) & (v > 0)]
    p_vs1 = float(stats.wilcoxon(v - 1.0, alternative="two-sided").pvalue)
    p_tost5 = wilcoxon_tost_raw(v, 0.05)
    p_tost25 = wilcoxon_tost_raw(v, 0.025)
    p_tost5_log2 = wilcoxon_tost_log2(v, 0.05)
    p_tost25_log2 = wilcoxon_tost_log2(v, 0.025)
    res = {
        "label": label,
        "n_trees": int(len(v)),
        "tree_median": round(float(np.median(v)), 4),
        "tree_ci95": boot_med_ci(v, 2000, 2026),
        "tost_5pct_p": p_tost5,
        "tost_2p5pct_p": p_tost25,
        "tost_5pct_log2_p": p_tost5_log2,
        "tost_2p5pct_log2_p": p_tost25_log2,
        "wilcoxon_vs_1_p": p_vs1,
    }
    print(
        f"  {label:34s}: n={res['n_trees']:2d}, med={res['tree_median']:.4f} {res['tree_ci95']} | "
        f"TOST±5% P={p_tost5:.3e} (log2 {p_tost5_log2:.3e}) | TOST±2.5% P={p_tost25:.3e} | Wilc vs 1 P={p_vs1:.3g}"
    )
    return res


def main() -> None:
    # Start from existing v32_review_revisions.json (E2 88-tree full sensitivity, VvCHS3, phasing, SIMEX are already verified)
    v32_prev = json.loads((RES / "v32_review_revisions.json").read_text(encoding="utf-8"))
    out = dict(v32_prev)
    endpoint_rows: list[dict] = []

    # =========================================================================
    # 1. PRIMARY-FILTERED TREE-LEVEL EQUIVALENCE TESTS (CN=3 ASE >= 20)
    # =========================================================================
    print("=== 1. TREE-LEVEL EQUIVALENCE TESTS (EXACT PRIMARY FILTERS: CN=3 k_nig ASE >= 20 -> 9,151 GE!) ===")
    df_del = pd.read_csv(RES / "v3_populus_cn1_nmask_hap_matched.csv")
    df_ins = pd.read_csv(RES / "v3_populus_cn3_nmask_hap_matched.csv")
    ev_m128 = pd.read_csv(RES / "v3_populus_cnv_events_master_128.csv")

    d_ge = df_del[(df_del["dp_all"] >= 100) & df_del["f_all"].between(0.05, 0.95) & (df_del["R_all"] > 0)].copy()
    d_ge["C_all"] = d_ge["R_all"] / d_ge["f_all"]
    d_pure = d_ge[(d_ge["var_ase_dp"] >= 10) & (d_ge["var_f_delt"] >= 0.90)].copy()
    assert len(d_ge) == 16826, f"Expected 16,826 CN1 positive GE, got {len(d_ge)}"
    assert d_pure["gene_id"].nunique() == 8211

    i_ge = df_ins[(df_ins["dp_all"] >= 100) & df_ins["f_all"].between(0.05, 0.95) & (df_ins["R_all"] > 0)].copy()
    i_ge["pred_all"] = 2.0 - i_ge["f_all"]
    i_ge["C_all"] = i_ge["R_all"] / i_ge["pred_all"]
    assert len(i_ge) == 9370, f"Expected 9,370 CN3 positive GE, got {len(i_ge)}"
    assert i_ge["gene_id"].nunique() == 6987

    # Exact variant ASE >= 20 threshold matching primary CN=3 internal allelic assay (n = 9,151 GE)
    i_al = i_ge[(i_ge["var_ase_dp"] >= 20) & i_ge["var_f_delt"].between(0.02, 0.98)].copy()
    i_al["k_nig"] = ((1.0 - i_al["var_f_delt"]) / i_al["var_f_delt"]) / (2.0 * (1.0 - i_al["f_all"]) / i_al["f_all"])
    assert len(i_al) == 9151, f"Expected exact 9,151 CN3 internal allelic GE (var_ase_dp>=20), got {len(i_al)}"

    def record_tree_series(df_in: pd.DataFrame, val_col: str, ep: str, sch: str) -> np.ndarray:
        grp = df_in.groupby("genotype")[val_col].agg(["count", "median"]).sort_index()
        for gt, row in grp.iterrows():
            endpoint_rows.append({
                "endpoint": ep, "scheme": sch, "genotype": str(gt),
                "n_eligible_genes": int(row["count"]), "value": round(float(row["median"]), 6),
            })
        return grp["median"].to_numpy(dtype=float)

    t_cdel_all = record_tree_series(d_ge, "C_all", "CN1_C_del", "per_tree_all_ge")
    t_cdel_pure = record_tree_series(d_pure, "C_all", "CN1_C_del", "per_tree_pure")
    t_cins_all = record_tree_series(i_ge, "C_all", "CN3_C_ins", "per_tree_all_ge")
    t_knig_cn3 = record_tree_series(i_al, "k_nig", "CN3_k_nig", "per_tree_ase20")

    def record_ev_weighted(ev_df: pd.DataFrame, val_col: str, w_col: str, ep: str) -> np.ndarray:
        vals = []
        for gt, grp in sorted(ev_df.groupby("genotype")):
            sub = grp[[val_col, w_col]].dropna()
            if len(sub) == 0:
                continue
            order = np.argsort(sub[val_col].to_numpy())
            vs = sub[val_col].to_numpy()[order]
            ws = sub[w_col].to_numpy()[order]
            cw = np.cumsum(ws)
            wmed = float(vs[np.searchsorted(cw, 0.5 * cw[-1])])
            vals.append(wmed)
            endpoint_rows.append({
                "endpoint": ep, "scheme": "s1g_event_weighted", "genotype": str(gt),
                "n_eligible_genes": int(ws.sum()), "value": round(wmed, 6),
            })
        return np.array(vals, dtype=float)

    ev_del_s1g = ev_m128[ev_m128["cnv_type"] == "CN1_paternal_nigra_del"]
    ev_ins_s1g = ev_m128[ev_m128["cnv_type"] == "CN3_paternal_nigra_ins"]
    t_cdel_evw = record_ev_weighted(ev_del_s1g, "med_C", "n_genes_pure", "CN1_C_del")
    t_cins_evw = record_ev_weighted(ev_ins_s1g, "med_C", "n_genes_pure", "CN3_C_ins")
    t_knig_evw = record_ev_weighted(ev_ins_s1g, "med_k_nig", "n_genes_pure", "CN3_k_nig")

    tier4_cn1_ci = cluster_boot_med_ci(d_ge, "genotype", "C_all", 2000, 42)
    tier4_cn3_ci = cluster_boot_med_ci(i_ge, "genotype", "C_all", 2000, 42)
    print(f"  Synchronized Tier-4 cluster CIs (seed=42, B=2000): CN1={tier4_cn1_ci} (n={len(d_ge)}), CN3={tier4_cn3_ci} (n={len(i_ge)})")

    tree_eq = {
        "cn1_C_del_per_tree_all_ge": summarize_tree_equiv(t_cdel_all, "CN=1 C_del (per-tree all GE)"),
        "cn1_C_del_per_tree_pure": summarize_tree_equiv(t_cdel_pure, "CN=1 C_del (per-tree pure)"),
        "cn1_C_del_event_weighted": summarize_tree_equiv(t_cdel_evw, "CN=1 C_del (S1G ev-weighted)"),
        "cn3_C_ins_per_tree_all_ge": summarize_tree_equiv(t_cins_all, "CN=3 C_ins (per-tree all GE)"),
        "cn3_C_ins_event_weighted": summarize_tree_equiv(t_cins_evw, "CN=3 C_ins (S1G ev-weighted)"),
        "cn3_k_nig_per_tree": summarize_tree_equiv(t_knig_cn3, "CN=3 rel k_nig (per-tree ASE>=20)"),
        "cn3_k_nig_event_weighted": summarize_tree_equiv(t_knig_evw, "CN=3 rel k_nig (S1G ev-weighted)"),
        "tier4_synced_cn1_cluster_ci95": tier4_cn1_ci,
        "tier4_synced_cn3_cluster_ci95": tier4_cn3_ci,
    }

    # =========================================================================
    # 2. LOAD EXACT upstream/upstream GENE UNIVERSE & MATRICES (FOR R1 & R2 PARITY)
    # =========================================================================
    print("\n=== 2. LOADING PRIMARY GENE UNIVERSE & MATRICES ===")
    c5_agg = C5_DIR / "aggregated"
    c6_agg = C6_DIR / "aggregated"
    meta_rna = pd.read_csv(C5_DIR / "meta" / "f1_rna300.tsv", sep="\t")
    mat_qc = pd.read_csv(c5_agg / "poplar100_maternity_qc.tsv", sep="\t")
    ploidy_df = pd.read_csv(c6_agg / "poplar100_wgs_ploidy.tsv", sep="\t")
    c5_cnv = pd.read_csv(c5_agg / "poplar100_cnv_calls.tsv", sep="\t")
    c6_cnv = pd.read_csv(c6_agg / "poplar100_nmask_cnv_calls.tsv", sep="\t")
    genes_df = pd.read_csv(C5_DIR / "ref_qc" / "pop_tri_v4_genes.tsv.gz", sep="\t")
    c6_b500 = pd.read_csv(c6_agg / "poplar100_nmask_wgs_bin500kb_relcn.tsv.gz", sep="\t")
    c6_b100 = pd.read_csv(c6_agg / "poplar100_nmask_wgs_bin100kb_relcn.tsv.gz", sep="\t")
    cnt_df = pd.read_csv(c5_agg / "poplar300_gene_counts.tsv.gz", sep="\t", index_col=0)

    genos = list(c6_b500.columns[4:])
    g2i = {g: i for i, g in enumerate(genos)}
    ploidy_map = dict(zip(ploidy_df["genotype"], ploidy_df["inferred_wgs_ploidy"]))
    mother_map = dict(zip(mat_qc["genotype"], mat_qc["inferred_mother"]))
    so598_2n = sorted([g for g in genos if ploidy_map[g] == "2n" and mother_map[g] == "SO598SL"])
    so598_2n_set = set(so598_2n)
    tri_1m2p_clean = sorted([g for g in genos if ploidy_map[g] == "3n_1M2P" and g != "GWR_100_182"])
    tri_2m1p = ["GWR_100_53"]

    c6_b500_mat = c6_b500[genos].to_numpy(dtype=np.float32)
    c6_b100_mat = c6_b100[genos].to_numpy(dtype=np.float32)
    b500_map = {(str(r["chrom"]), int(r["start0"]) // 500_000): idx for idx, r in c6_b500.iterrows()}
    b100_map = {(str(r["chrom"]), int(r["start0"]) // 100_000): idx for idx, r in c6_b100.iterrows()}

    # Primary valid_gids definition (CN=2 expression filter across diploid trees)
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
    mid_of_g = gm.loc[valid_gids, "mid"].to_numpy()

    all_runs = list(cnt_df.columns)
    run_to_cnt_col = {r: i for i, r in enumerate(all_runs)}
    run_to_geno = dict(zip(meta_rna["run_accession"], meta_rna["genotype"]))
    cnt_all_mat = cnt_df.loc[valid_gids].to_numpy(dtype=np.float64)

    ase_gids, ase_runs, d_raw, n_raw = parse_pair_matrix(c5_agg / "poplar300_gene_ase_all.tsv.gz")
    ase_g2r = {g: i for i, g in enumerate(ase_gids)}
    ase_r2c = {r: i for i, r in enumerate(ase_runs)}
    col_perm = np.array([ase_r2c[acc] for acc in all_runs], dtype=np.int32)
    d_raw_ord = d_raw[:, col_perm]
    n_raw_ord = n_raw[:, col_perm]
    d_run = np.zeros((G, len(all_runs)), dtype=np.int32)
    n_run = np.zeros((G, len(all_runs)), dtype=np.int32)
    valid_pair = [(ri, ase_g2r[gid]) for ri, gid in enumerate(valid_gids) if gid in ase_g2r]
    dst_rows = np.array([p[0] for p in valid_pair], dtype=np.int32)
    src_rows = np.array([p[1] for p in valid_pair], dtype=np.int32)
    d_run[dst_rows] = d_raw_ord[src_rows]
    n_run[dst_rows] = n_raw_ord[src_rows]

    cnv_chrs = defaultdict(set)
    for dfc in (c5_cnv, c6_cnv):
        for _, cr in dfc.iterrows():
            cnv_chrs[str(cr["genotype"])].add(str(cr["chrom"]))

    allowed_2n_runs = {
        r for r in all_runs
        if run_to_geno[r] in so598_2n_set and r not in LOW_QC_RUNS and r not in SWAP_2N_RUNS
    }
    assert len(allowed_2n_runs) == 256

    dip_m = np.zeros((G, len(genos)), dtype=bool)
    for gi, g in enumerate(genos):
        if g not in so598_2n_set:
            continue
        bad = cnv_chrs[g]
        cn5 = c6_b500_mat[b500_of_g, gi]
        cn1 = c6_b100_mat[b100_of_g, gi]
        cok = np.array([ch not in bad for ch in chr_of_g])
        dip_m[:, gi] = cok & (cn5 >= 0.85) & (cn5 <= 1.15) & ((cn1 < 0) | ((cn1 >= 0.75) & (cn1 <= 1.25)))

    # =========================================================================
    # 3. synchronized filter: TRIPLOID FIG 5C CURVES & 9-TREE TOST MATCHING EXACT upstream E1 FILTER
    # =========================================================================
    print("\n=== 3. TRIPLOID CURVES & 9-TREE TOST (E1 FILTER: vdp>=30, EXCLUDING CNV CHRS) ===")
    delt_2n = np.zeros((G, len(genos)), dtype=np.int32)
    nig_2n = np.zeros((G, len(genos)), dtype=np.int32)
    for gi, g in enumerate(genos):
        if g not in so598_2n_set:
            continue
        cols = [run_to_cnt_col[r] for r in all_runs if r in allowed_2n_runs and run_to_geno[r] == g]
        if cols:
            delt_2n[:, gi] = d_run[:, cols].sum(axis=1)
            nig_2n[:, gi] = n_run[:, cols].sum(axis=1)

    d_dip_sum = np.where(dip_m, delt_2n, 0).sum(axis=1)
    n_dip_sum = np.where(dip_m, nig_2n, 0).sum(axis=1)
    dp_dip_sum = d_dip_sum + n_dip_sum
    f2n_all = np.where(dp_dip_sum >= 100, d_dip_sum / np.maximum(dp_dip_sum, 1), np.nan)

    tri_runs_clean = set(all_runs) - LOW_QC_RUNS - SWAP_3N_RUNS

    def collect_triploid_exact_e1(tree_list: list[str], is_2m1p: bool) -> tuple[pd.DataFrame, np.ndarray]:
        all_rows = []
        tree_ks = []
        for g in sorted(tree_list):
            bad = cnv_chrs[g]
            cols = [run_to_cnt_col[r] for r in all_runs if r in tri_runs_clean and run_to_geno[r] == g]
            vd_arr = d_run[:, cols].sum(axis=1)
            vn_arr = n_run[:, cols].sum(axis=1)
            vdp_arr = vd_arr + vn_arr
            chr_ok = np.array([ch not in bad for ch in chr_of_g])
            ok = chr_ok & (vdp_arr >= 30) & np.isfinite(f2n_all) & (f2n_all >= 0.05) & (f2n_all <= 0.95)
            idx_ok = np.where(ok)[0]
            vf = vd_arr[idx_ok] / vdp_arr[idx_ok]
            ok2 = (vf >= 0.02) & (vf <= 0.98)
            idx_ok = idx_ok[ok2]
            vf = vf[ok2]
            fr = f2n_all[idx_ok]
            if is_2m1p:
                k_vals = (vf / (1.0 - vf)) / (2.0 * fr / (1.0 - fr))
            else:
                k_vals = ((1.0 - vf) / vf) / (2.0 * (1.0 - fr) / fr)
            tmed = float(np.median(k_vals))
            tree_ks.append(tmed)
            if not is_2m1p:
                endpoint_rows.append({
                    "endpoint": "3n_1M2P_k_nig", "scheme": "per_tree_e1_ase30_nocnv",
                    "genotype": g, "n_eligible_genes": int(len(k_vals)), "value": round(tmed, 6),
                })
            for gi_r, fr_v, fo_v, kv in zip(idx_ok, fr, vf, k_vals):
                all_rows.append((g, valid_gids[gi_r], float(fr_v), float(fo_v), float(kv)))
        return pd.DataFrame(all_rows, columns=["genotype", "gene_id", "f_dip", "f_obs", "k_val"]), np.array(tree_ks, dtype=float)

    df_1m2p_e1, ks_1m2p_e1 = collect_triploid_exact_e1(tri_1m2p_clean, is_2m1p=False)
    df_2m1p_e1, ks_2m1p_e1 = collect_triploid_exact_e1(tri_2m1p, is_2m1p=True)

    # HARD ASSERTIONS: EXACT E1 PARITY WITH PRIMARY ANALYSIS
    assert len(df_1m2p_e1) == 143823, f"Expected 143,823 3n_1M2P E1 obs, got {len(df_1m2p_e1)}"
    assert df_1m2p_e1["gene_id"].nunique() == 22066
    assert len(df_2m1p_e1) == 19609, f"Expected 19,609 3n_2M1P E1 obs, got {len(df_2m1p_e1)}"
    r_12 = float(stats.pearsonr(df_1m2p_e1["f_dip"] / (2.0 - df_1m2p_e1["f_dip"]), df_1m2p_e1["f_obs"]).statistic)
    r_21 = float(stats.pearsonr((2.0 * df_2m1p_e1["f_dip"]) / (1.0 + df_2m1p_e1["f_dip"]), df_2m1p_e1["f_obs"]).statistic)
    assert abs(r_12 - 0.8055) < 5e-4, f"3n_1M2P r mismatch: {r_12}"
    assert abs(r_21 - 0.8546) < 5e-4, f"3n_2M1P r mismatch: {r_21}"
    assert abs(float(df_1m2p_e1["k_val"].median()) - 0.9960) < 5e-4
    assert abs(float(df_2m1p_e1["k_val"].median()) - 1.0015) < 5e-4
    print(f"  [ASSERT PASS] 3n_1M2P exact E1: n={len(df_1m2p_e1):,} ({df_1m2p_e1['gene_id'].nunique():,} genes), r={r_12:.4f}, pooled k={df_1m2p_e1['k_val'].median():.4f}")
    print(f"  [ASSERT PASS] 3n_2M1P exact E1: n={len(df_2m1p_e1):,}, r={r_21:.4f}, pooled k={df_2m1p_e1['k_val'].median():.4f}")

    tree_eq["triploid_3n_1M2P_9trees_k_nig"] = summarize_tree_equiv(ks_1m2p_e1, "3n_1M2P rel k_nig (9t E1 ASE>=30)")
    out["tree_level_equivalence"] = tree_eq

    # Export v33_tree_level_endpoints.csv (standalone verifier input)
    ep_df = pd.DataFrame(endpoint_rows)
    ep_df.to_csv(RES / "v33_tree_level_endpoints.csv", index=False)
    print(f"  [SAVED] v33_tree_level_endpoints.csv ({len(ep_df)} per-tree rows across all endpoints)")

    # Rebuild Fig 5C observed binned curves strictly from exact E1 143,823 & 19,609
    edges = np.linspace(0.10, 0.90, 17)
    tri_bins = []
    for cls_name, df_t in [("3n_1M2P", df_1m2p_e1), ("3n_2M1P", df_2m1p_e1)]:
        for a, b in zip(edges[:-1], edges[1:]):
            sub = df_t[(df_t["f_dip"] >= a) & (df_t["f_dip"] < b)]
            if len(sub) >= 20:
                mid = float(sub["f_dip"].median())
                pred = (2.0 * mid / (1.0 + mid)) if cls_name == "3n_2M1P" else (mid / (2.0 - mid))
                tri_bins.append({
                    "triploid_class": cls_name,
                    "bin_lo": round(float(a), 3), "bin_hi": round(float(b), 3),
                    "n_obs": int(len(sub)),
                    "f_dip_median": round(mid, 4),
                    "f_obs_median": round(float(sub["f_obs"].median()), 4),
                    "f_obs_q25": round(float(sub["f_obs"].quantile(0.25)), 4),
                    "f_obs_q75": round(float(sub["f_obs"].quantile(0.75)), 4),
                    "f_pred_at_mid": round(pred, 4),
                })
    tri_bins_df = pd.DataFrame(tri_bins)
    assert int(tri_bins_df[tri_bins_df["triploid_class"] == "3n_1M2P"]["n_obs"].sum()) <= 143823
    assert int(tri_bins_df[tri_bins_df["triploid_class"] == "3n_2M1P"]["n_obs"].sum()) <= 19609
    tri_bins_df.to_csv(RES / "v33_triploid_binned_curves.csv", index=False)
    print(
        f"  [SAVED] v33_triploid_binned_curves.csv ({len(tri_bins_df)} bins; "
        f"1M2P bin-sum={tri_bins_df[tri_bins_df['triploid_class']=='3n_1M2P']['n_obs'].sum():,} <= 143,823; "
        f"2M1P bin-sum={tri_bins_df[tri_bins_df['triploid_class']=='3n_2M1P']['n_obs'].sum():,} <= 19,609)"
    )

    # =========================================================================
    # 4. SHARED-RAMET (_O) WEIGHTING SENSITIVITY REPRODUCING PRIMARY COUNTS AND MEDIANS
    # =========================================================================
    print("\n=== 4. SHARED-RAMET WEIGHTING SENSITIVITY (PRIMARY PARITY ASSERTED) ===")
    pass_meta = meta_rna[meta_rna["run_accession"].isin(allowed_2n_runs)].copy()
    pass_meta["ramet_stem"] = pass_meta["rep_tag"].astype(str).map(lambda s: re.sub(r"(_RD|_O)+$", "", s))
    pass_meta["is_O"] = pass_meta["rep_tag"].astype(str).str.endswith("_O")
    n_unique_ramets = int(pass_meta["ramet_stem"].nunique())
    shared_stems = pass_meta.groupby("ramet_stem").filter(lambda x: len(x) > 1).sort_values(["genotype", "ramet_stem", "rep_tag"])
    drop_O_runs = set(shared_stems[shared_stems["is_O"]]["run_accession"])
    assert len(pass_meta) == 256 and n_unique_ramets == 250 and len(drop_O_runs) == 6

    # EXACT upstream/upstream DESeq2 size factors on exact valid_gids
    ref_cols = [run_to_cnt_col[r] for r in all_runs if r in allowed_2n_runs]
    norm_mask = np.median(cnt_all_mat[:, ref_cols], axis=1) >= 20
    log_c = np.where(cnt_all_mat[norm_mask][:, ref_cols] > 0, np.log(np.maximum(cnt_all_mat[norm_mask][:, ref_cols], 1.0)), np.nan)
    geo_ref = np.exp(np.nanmean(log_c, axis=1))
    norm_b500 = b500_of_g[norm_mask]
    norm_chrs = chr_of_g[norm_mask]
    sf = np.full(len(all_runs), np.nan, dtype=np.float64)
    for ci, acc in enumerate(all_runs):
        if acc not in allowed_2n_runs:
            continue
        g = run_to_geno[acc]
        gi = g2i[g]
        cn_v = c6_b500_mat[norm_b500, gi]
        bad = cnv_chrs[g]
        dm_n = (cn_v >= 0.85) & (cn_v <= 1.15) & np.array([ch not in bad for ch in norm_chrs])
        if dm_n.sum() < 500:
            dm_n = (cn_v >= 0.80) & (cn_v <= 1.20)
        cv = cnt_all_mat[norm_mask, ci]
        ok = dm_n & (cv > 0) & (geo_ref > 0)
        sf[ci] = float(np.median(cv[ok] / geo_ref[ok]))
    norm_e = cnt_all_mat / np.where(np.isfinite(sf), sf, 1.0)[None, :]

    # EXACT ALL 6 GO functional classes from upstream/upstream (keeping Metabolic comparator strictly identical)
    e2_df = pd.read_csv(RES / "v31_e2_per_tree_88diploids.csv")
    euploid_16 = sorted(e2_df[e2_df["is_euploid_16"]]["genotype"].tolist())
    eup_idx = np.array([g2i[g] for g in euploid_16], dtype=np.int32)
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

    pann = pd.read_csv(ANN_P, sep="\t", dtype=str).fillna("")
    desc_map = dict(zip(pann["gene_id"], pann["description"].str.lower()))
    go_map = dict(zip(pann["gene_id"], pann["go_ids"]))
    pats_6 = {
        "Ribosomal_subunits": r"go:0003735|go:0005840|go:0022625|go:0022626|go:0022627|ribosomal protein|60s ribosomal|40s ribosomal|structural constituent of ribosome",
        "Proteasome_subunits": r"go:0000502|go:0005839|go:0008540|go:0008541|proteasome|26s protease",
        "TF_and_Chromatin": r"go:0003700|go:0000785|go:0000786|go:0006355|transcription factor|dna-binding transcription|homeobox|myb|wrky|bhlh|nac domain|bzip|mads|histone|chromatin|swi/snf|mediator",
        "Protein_kinases_Signaling": r"go:0004672|go:0004674|go:0004713|protein kinase|mapk|receptor-like kinase|calcium-dependent protein kinase",
        "Macromolecular_Complexes_Union": r"go:0003735|go:0005840|go:0000502|go:0005681|go:0000428|go:0005852|go:0045259|ribosomal protein|proteasome|rna polymerase|spliceosom|atp synthase|translation initiation factor|chaperonin|histone",
        "Metabolic_Enzymes_Comparator": r"go:0003824|go:0016491|go:0016740|go:0016787|go:0016829|go:0016853|go:0016874|transferase|synthase|reductase|dehydrogenase|oxidase|cytochrome p450|hydrolase|esterase|isomerase|lyase|ligase|peroxidase",
    }

    # EXACT upstream event coordinates + 500-kb boundary trim on events > 1 Mb
    ev_del_tbl = c6_cnv[(c6_cnv["genotype"].isin(so598_2n_set)) & (c6_cnv["parental_origin"] == "paternal_nigra_del")].copy()
    ev_ins_tbl = c6_cnv[(c6_cnv["genotype"].isin(so598_2n_set)) & (c6_cnv["parental_origin"] == "paternal_nigra_ins")].copy()
    ev_specs = []
    for ctype, tbl in [("CN1", ev_del_tbl), ("CN3", ev_ins_tbl)]:
        for _, ev in tbl.iterrows():
            g = str(ev["genotype"])
            ch = str(ev["chrom"])
            s0, e0 = int(ev["start0"]), int(ev["end0"])
            eid = f"{g}_chr{ch}_{s0}"
            lo, hi = (s0 + 500_000, e0 - 500_000) if (e0 - s0) > 1_000_000 else (s0, e0)
            g_idx = np.where((chr_of_g == ch) & (mid_of_g >= lo) & (mid_of_g <= hi))[0]
            ev_specs.append((eid, g, ctype, g_idx))

    # Fixed primary ID sets from exact upstream outputs for apples-to-apples fixed-ID weighting comparison
    prim_cn1_keys = set(zip(d_ge["event_id"], d_ge["gene_id"]))
    prim_cn1_pure_keys = set(zip(d_pure["event_id"], d_pure["gene_id"]))
    prim_cn3_keys = set(zip(i_ge["event_id"], i_ge["gene_id"]))
    prim_cn3_al_keys = set(zip(i_al["event_id"], i_al["gene_id"]))

    def evaluate_weighting_scheme(scheme: str, fixed_primary_ids: bool = False) -> dict:
        expr_g = np.full((G, len(genos)), np.nan)
        d_g = np.zeros((G, len(genos)), dtype=np.float64)
        n_g = np.zeros((G, len(genos)), dtype=np.float64)
        for gi, g in enumerate(genos):
            if g not in so598_2n_set:
                continue
            sub = pass_meta[pass_meta["genotype"] == g]
            if scheme == "primary_run_equal_256":
                cols = [run_to_cnt_col[r] for r in sub["run_accession"]]
                expr_g[:, gi] = norm_e[:, cols].mean(axis=1)
                d_g[:, gi] = d_run[:, cols].sum(axis=1)
                n_g[:, gi] = n_run[:, cols].sum(axis=1)
            elif scheme == "one_run_per_ramet_250":
                sub2 = sub[~sub["run_accession"].isin(drop_O_runs)]
                cols = [run_to_cnt_col[r] for r in sub2["run_accession"]]
                expr_g[:, gi] = norm_e[:, cols].mean(axis=1)
                d_g[:, gi] = d_run[:, cols].sum(axis=1)
                n_g[:, gi] = n_run[:, cols].sum(axis=1)
            elif scheme == "ramet_balanced_250":
                ram_exprs, ram_ds, ram_ns = [], [], []
                for _, rg in sub.groupby("ramet_stem"):
                    cols = [run_to_cnt_col[r] for r in rg["run_accession"]]
                    ram_exprs.append(norm_e[:, cols].mean(axis=1))
                    ram_ds.append(d_run[:, cols].mean(axis=1))
                    ram_ns.append(n_run[:, cols].mean(axis=1))
                expr_g[:, gi] = np.mean(ram_exprs, axis=0)
                d_g[:, gi] = np.sum(ram_ds, axis=0)
                n_g[:, gi] = np.sum(ram_ns, axis=0)

        # Primary per-gene diploid baseline & filtering
        cn1_rows, cn3_rows = [], []
        for eid, g, ctype, gidxs in ev_specs:
            gi = g2i[g]
            for ri in gidxs:
                gid = valid_gids[ri]
                if fixed_primary_ids:
                    if ctype == "CN1" and (eid, gid) not in prim_cn1_keys:
                        continue
                    if ctype == "CN3" and (eid, gid) not in prim_cn3_keys:
                        continue
                dm = dip_m[ri]
                if dm.sum() < 20:
                    continue
                e_dip = float(np.nanmedian(expr_g[ri, dm]))
                if not np.isfinite(e_dip) or (not fixed_primary_ids and e_dip < 20.0):
                    continue
                e_var = float(expr_g[ri, gi])
                if not np.isfinite(e_var) or e_var <= 0:
                    continue
                d_all = float(d_g[ri, dm].sum())
                n_all = float(n_g[ri, dm].sum())
                dp_all = d_all + n_all
                if not fixed_primary_ids and dp_all < 100.0:
                    continue
                f_ref = d_all / dp_all if dp_all > 0 else np.nan
                if not np.isfinite(f_ref) or (not fixed_primary_ids and not (0.05 <= f_ref <= 0.95)):
                    continue
                R = e_var / e_dip
                v_dp = float(d_g[ri, gi] + n_g[ri, gi])
                v_f = (float(d_g[ri, gi]) / v_dp) if v_dp >= 1.0 else np.nan
                if ctype == "CN1":
                    is_pure = ((eid, gid) in prim_cn1_pure_keys) if fixed_primary_ids else ((v_dp >= 10.0) and np.isfinite(v_f) and (v_f >= 0.90))
                    cn1_rows.append((eid, g, gid, f_ref, R, R / f_ref, is_pure))
                else:
                    pred = 2.0 - f_ref
                    is_al = ((eid, gid) in prim_cn3_al_keys) if fixed_primary_ids else ((v_dp >= 20.0) and np.isfinite(v_f) and (0.02 <= v_f <= 0.98))
                    k_n = ((1.0 - v_f) / v_f) / (2.0 * (1.0 - f_ref) / f_ref) if (is_al and np.isfinite(v_f) and 0.0 < v_f < 1.0) else np.nan
                    cn3_rows.append((eid, g, gid, pred, R, R / pred, f_ref / pred, v_f if is_al else np.nan, k_n))

        c1_df = pd.DataFrame(cn1_rows, columns=["event_id", "genotype", "gene_id", "f_ref", "R", "C", "is_pure"])
        c1_pure = c1_df[c1_df["is_pure"]]
        c1_u = c1_pure.groupby("gene_id", as_index=False).agg(f_ref=("f_ref", "first"), R=("R", "median"), C=("C", "median"))
        c3_df = pd.DataFrame(cn3_rows, columns=["event_id", "genotype", "gene_id", "pred", "R", "C", "pred_f", "v_f", "k_nig"])
        c3_u = c3_df.groupby("gene_id", as_index=False).agg(pred=("pred", "first"), R=("R", "median"), C=("C", "median"))
        c3_al = c3_df.dropna(subset=["v_f", "k_nig"])

        # EXACT upstream E2 CN=2 across all 88 trees (all 6 GO classes, identical covariates X80 & X88_any)
        cat_gidx = {k: [] for k in pats_6}
        eup_ref_e = np.full(G, np.nan)
        for ri, gid in enumerate(valid_gids):
            comb = f"{go_map.get(gid, '').lower()} {desc_map.get(gid, '')}".strip()
            if not comb:
                continue
            hits = {k for k, pat in pats_6.items() if re.search(pat, comb)}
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

        e2_out = {}
        for cname in ["Ribosomal_subunits", "Proteasome_subunits", "TF_and_Chromatin", "Metabolic_Enzymes_Comparator"]:
            idx_arr = np.array(cat_gidx[cname], dtype=np.int32)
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
            rho_s, _ = stats.spearmanr(e2_df["any_code6_cnv_mb"], v88)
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

        t_c1 = c1_df.groupby("genotype")["C"].median().to_numpy()
        t_c3 = c3_df.groupby("genotype")["C"].median().to_numpy()
        t_k3 = c3_al.groupby("genotype")["k_nig"].median().to_numpy()

        res_s = {
            "scheme": scheme + ("_fixed_ids" if fixed_primary_ids else ""),
            "fixed_primary_ids": fixed_primary_ids,
            "cn1_all_n_ge": int(len(c1_df)),
            "cn1_all_med_C": round(float(c1_df["C"].median()), 4),
            "cn1_tree52_med_C": round(float(np.median(t_c1)), 4),
            "cn1_tree52_tost5_p": wilcoxon_tost_raw(t_c1, 0.05),
            "cn1_pure_uniq_n": int(len(c1_u)),
            "cn1_pure_uniq_rho": round(float(stats.spearmanr(c1_u["f_ref"], c1_u["R"]).statistic), 4),
            "cn1_pure_uniq_med_C": round(float(c1_u["C"].median()), 4),
            "cn3_all_n_ge": int(len(c3_df)),
            "cn3_all_med_C": round(float(c3_df["C"].median()), 4),
            "cn3_tree33_med_C": round(float(np.median(t_c3)), 4),
            "cn3_tree33_tost5_p": wilcoxon_tost_raw(t_c3, 0.05),
            "cn3_uniq_n": int(len(c3_u)),
            "cn3_uniq_rho": round(float(stats.spearmanr(c3_u["pred"], c3_u["R"]).statistic), 4),
            "cn3_int_al_n_ge": int(len(c3_al)),
            "cn3_int_al_r": round(float(stats.pearsonr(c3_al["pred_f"], c3_al["v_f"]).statistic), 4),
            "cn3_int_al_med_k": round(float(c3_al["k_nig"].median()), 4),
            "cn3_tree33_med_k": round(float(np.median(t_k3)), 4),
            "cn3_tree33_k_tost5_p": wilcoxon_tost_raw(t_k3, 0.05),
            "e2_cn2": e2_out,
        }
        print(
            f"  [{res_s['scheme']:32s}] CN1={res_s['cn1_all_n_ge']:,} (u={res_s['cn1_pure_uniq_n']:,}, C={res_s['cn1_all_med_C']:.4f}, T={res_s['cn1_tree52_med_C']:.4f}, rho={res_s['cn1_pure_uniq_rho']:.4f}) | "
            f"CN3={res_s['cn3_all_n_ge']:,} (u={res_s['cn3_uniq_n']:,}, al={res_s['cn3_int_al_n_ge']:,}, C={res_s['cn3_all_med_C']:.4f}, r_al={res_s['cn3_int_al_r']:.4f}, k={res_s['cn3_int_al_med_k']:.4f}) | "
            f"Rib={e2_out['Ribosomal_subunits']['eup16_med']:.4f}->{e2_out['Ribosomal_subunits']['aneup64_med']:.4f} (HC3 Grp={e2_out['Ribosomal_subunits']['grp_hc3_p']:.4f}, 10Mb={e2_out['Ribosomal_subunits']['slope10Mb_hc3_p']:.4f})"
        )
        return res_s

    ramet_sens = {}
    ramet_flat = []
    for sch, fix_flag in [
        ("primary_run_equal_256", False),
        ("ramet_balanced_250", False),
        ("one_run_per_ramet_250", False),
        ("ramet_balanced_250", True),
        ("one_run_per_ramet_250", True),
    ]:
        rs = evaluate_weighting_scheme(sch, fixed_primary_ids=fix_flag)
        k_name = rs["scheme"]
        ramet_sens[k_name] = rs
        ramet_flat.append({
            "scheme": k_name,
            "fixed_primary_ids": fix_flag,
            "cn1_all_n_ge": rs["cn1_all_n_ge"],
            "cn1_pure_uniq_n": rs["cn1_pure_uniq_n"],
            "cn1_all_med_C": rs["cn1_all_med_C"],
            "cn1_tree52_med_C": rs["cn1_tree52_med_C"],
            "cn1_pure_uniq_rho": rs["cn1_pure_uniq_rho"],
            "cn3_all_n_ge": rs["cn3_all_n_ge"],
            "cn3_uniq_n": rs["cn3_uniq_n"],
            "cn3_int_al_n_ge": rs["cn3_int_al_n_ge"],
            "cn3_all_med_C": rs["cn3_all_med_C"],
            "cn3_tree33_med_C": rs["cn3_tree33_med_C"],
            "cn3_uniq_rho": rs["cn3_uniq_rho"],
            "cn3_int_al_r": rs["cn3_int_al_r"],
            "cn3_int_al_med_k": rs["cn3_int_al_med_k"],
            "cn3_tree33_med_k": rs["cn3_tree33_med_k"],
            "rib_eup16": rs["e2_cn2"]["Ribosomal_subunits"]["eup16_med"],
            "rib_aneup64": rs["e2_cn2"]["Ribosomal_subunits"]["aneup64_med"],
            "rib_grp_hc3_p": rs["e2_cn2"]["Ribosomal_subunits"]["grp_hc3_p"],
            "rib_10Mb_hc3_p": rs["e2_cn2"]["Ribosomal_subunits"]["slope10Mb_hc3_p"],
            "pro_grp_hc3_p": rs["e2_cn2"]["Proteasome_subunits"]["grp_hc3_p"],
            "tf_eup16": rs["e2_cn2"]["TF_and_Chromatin"]["eup16_med"],
            "tf_aneup64": rs["e2_cn2"]["TF_and_Chromatin"]["aneup64_med"],
            "tf_grp_hc3_p": rs["e2_cn2"]["TF_and_Chromatin"]["grp_hc3_p"],
            "tf_10Mb_hc3_p": rs["e2_cn2"]["TF_and_Chromatin"]["slope10Mb_hc3_p"],
            "met_aneup64": rs["e2_cn2"]["Metabolic_Enzymes_Comparator"]["aneup64_med"],
            "met_grp_hc3_p": rs["e2_cn2"]["Metabolic_Enzymes_Comparator"]["grp_hc3_p"],
        })

    # HARD ASSERTIONS: primary_run_equal_256 MUST MATCH PRIMARY upstream/upstream BIT-FOR-BIT
    p0 = ramet_sens["primary_run_equal_256"]
    assert p0["cn1_all_n_ge"] == 16826, f"CN1 GE mismatch: {p0['cn1_all_n_ge']}"
    assert p0["cn1_pure_uniq_n"] == 8211, f"CN1 uniq mismatch: {p0['cn1_pure_uniq_n']}"
    assert p0["cn3_all_n_ge"] == 9370, f"CN3 GE mismatch: {p0['cn3_all_n_ge']}"
    assert p0["cn3_uniq_n"] == 6987, f"CN3 uniq mismatch: {p0['cn3_uniq_n']}"
    assert p0["cn3_int_al_n_ge"] == 9151, f"CN3 int_al mismatch: {p0['cn3_int_al_n_ge']}"
    assert abs(p0["cn1_all_med_C"] - 1.0213) < 1e-4, f"CN1 med_C mismatch: {p0['cn1_all_med_C']}"
    assert abs(p0["cn3_all_med_C"] - 0.9901) < 1e-4, f"CN3 med_C mismatch: {p0['cn3_all_med_C']}"
    assert abs(p0["cn3_int_al_r"] - 0.8055) < 1e-4, f"CN3 int_al r mismatch: {p0['cn3_int_al_r']}"
    assert abs(p0["cn3_int_al_med_k"] - 0.9878) < 1e-4, f"CN3 int_al k mismatch: {p0['cn3_int_al_med_k']}"
    assert abs(p0["e2_cn2"]["Ribosomal_subunits"]["eup16_med"] - 0.9993) < 1e-4
    assert abs(p0["e2_cn2"]["Ribosomal_subunits"]["aneup64_med"] - 1.1279) < 1e-4
    assert abs(p0["e2_cn2"]["Ribosomal_subunits"]["grp_hc3_p"] - 0.0072) < 2e-4
    assert abs(p0["e2_cn2"]["Ribosomal_subunits"]["slope10Mb_hc3_p"] - 0.0034) < 2e-4
    print("  [ASSERT PASS] primary_run_equal_256 reproduces 100% of primary counts, medians, and E2 HC3 P-values.")

    pd.DataFrame(ramet_flat).to_csv(RES / "v33_ramet_sensitivity_summary.csv", index=False)
    out["ramet_weighting_sensitivity"] = {
        "n_primary_runs": len(pass_meta),
        "n_unique_ramet_stems": n_unique_ramets,
        "n_shared_ramet_pairs": 6,
        "covariates_held_fixed": True,
        "shared_ramet_genotypes_euploid16": ["GWR_100_175", "GWR_100_4", "GWR_100_478"],
        "shared_ramet_genotypes_primary64": ["GWR_100_258", "GWR_100_379", "GWR_100_76"],
        "schemes": ramet_sens,
    }

    # =========================================================================
    # 5. SYNCHRONIZED CLEAN 300-RUN CNV FINGERPRINT AUDIT CSV (NO STALE CN=3 NOTE)
    # =========================================================================
    audit300 = pd.read_csv(RES / "v31_cnv_fingerprint_audit_300runs.csv")
    audit300["ramet_stem"] = audit300["rep_tag"].astype(str).map(lambda s: re.sub(r"(_RD|_O)+$", "", s))
    for idx, row in audit300.iterrows():
        g = str(row["genotype"])
        note = str(row["cnv_fp_resolution_note"])
        if g == "GWR_100_315" and bool(row["cnv_fp_nmask128_flagged"]):
            audit300.at[idx, "cnv_fp_resolution_note"] = (
                "CN=1 sub-segment chr6:22.0-23.5 Mb local allelic discrepancy (f_delt 0.593/0.542 in reps 1-2 vs 0.983 in rep 3); "
                "LOTO Rank #1 self-match sharing both major deletions (chr6:24.5-27.0 & chr12:0-6.5 Mb, f_delt=1.000); "
                "consistent with possible ramet mosaicism, sub-segment breakpoint difference, or local allelic effects; 0 pure CN=1 genes contributed"
            )
        elif g == "GWR_100_215" and bool(row["cnv_fp_unmasked_code5_flagged"]):
            audit300.at[idx, "cnv_fp_resolution_note"] = (
                "Unmasked-reference paternal CN=3 call not supported as a paternal insertion under N-masking "
                "(overlapping maternal call retained in raw scan, excluded from paternal CN=3 primary events); LOTO Rank #1 self-match"
            )
        elif "borderline/partial CN=3" in note:
            audit300.at[idx, "cnv_fp_resolution_note"] = note.replace("borderline/partial CN=3", "local allelic discrepancy")
    assert not audit300["cnv_fp_resolution_note"].astype(str).str.contains("borderline/partial CN=3").any()
    audit300.to_csv(RES / "v33_cnv_fingerprint_audit_300runs.csv", index=False)
    print("  [SAVED] v33_cnv_fingerprint_audit_300runs.csv (0 stale CN=3 notes)")

    (RES / "v33_review_revisions.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\n[DONE] Saved synchronized v3.3 revisions to {RES / 'v33_review_revisions.json'}")


if __name__ == "__main__":
    main()
