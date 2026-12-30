"""Retrospective deletion candidate-screen turnover, cross-dosage CN=3 validation,
disjoint diploid-reference and disjoint variant-tree checks, 500-replicate whole-tree
cluster bootstrap, per-chromosome 13/13 reciprocal slope inversion, and CN=1/CN=3
segment-size threshold sensitivity.

100% relative-path portable (honors PLANT_ALLELE_DOSAGE_DIR, defaults to repository root).
Zero Excel dependency: reads directly from upstream Stage 3/4 exports and downstream CSVs
produced by `src/grapevine/06_nmask_ase_indel_chr9_audit.py` and
`src/populus/02_dosage_and_haplotype_analysis.py`.

Outputs:
  - results/v40_reclassification_validation_stats.json
  - results/v40_reclassification_summary.csv
  - results/v40_paired_2783_by_chrom.csv
  - results/v40_reclassification_per_tree52.csv
"""
from __future__ import annotations

import gzip
import json
import os
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

PROJ = Path(os.environ.get("PLANT_ALLELE_DOSAGE_DIR", str(Path(__file__).resolve().parents[2])))
C5_DIR = PROJ / "data" / "ceres_code5_populus_v1.0.0"
C6_DIR = PROJ / "data" / "ceres_code6_populus_phasing_v1.1.0"
RES = PROJ / "results"

LOW_QC_RUNS = {"SRR12240219"}
SWAP_2N_RUNS = {
    "SRR12766962", "SRR12339879", "SRR12767060", "SRR12339821",
    "SRR12767023", "SRR12340001", "SRR12340002", "SRR12240207",
}


def parse_pair_matrix(path_gz: Path):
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


def screen_metrics(R: np.ndarray, f: np.ndarray, mode: str) -> tuple[np.ndarray, np.ndarray]:
    if mode == "directional_partial":
        naive = (R > 0.5) & (R < 1.0)
        allele = (R > f) & (R < 1.0)
    elif mode == "ge_120x":
        naive = R >= 0.60
        allele = (R / f) >= 1.20
    elif mode == "ge_125x":
        naive = R >= 0.625
        allele = (R / f) >= 1.25
    elif mode == "ge_140x":
        naive = R >= 0.70
        allele = (R / f) >= 1.40
    else:
        raise ValueError(mode)
    return naive, allele


def round_half_up(val: float, ndigits: int = 2) -> float:
    from decimal import Decimal, ROUND_HALF_UP
    if not np.isfinite(val):
        return float("nan")
    q = Decimal("1") if ndigits == 0 else Decimal("0." + "0" * (ndigits - 1) + "1")
    return float(Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP))


def summarize_binary_screen(naive: np.ndarray, allele: np.ndarray) -> dict:
    n = int(len(naive))
    both = int((naive & allele).sum())
    fixed_only = int((naive & (~allele)).sum())
    allele_only = int(((~naive) & allele).sum())
    neither = int(((~naive) & (~allele)).sum())
    reclass = fixed_only + allele_only
    union = both + fixed_only + allele_only
    n_fix = int(naive.sum())
    n_all = int(allele.sum())
    return {
        "n": n,
        "fixed_n": n_fix,
        "allele_n": n_all,
        "both_n": both,
        "fixed_only_n": fixed_only,
        "allele_only_n": allele_only,
        "neither_n": neither,
        "reclassified_n": reclass,
        "reclassified_pct": round_half_up(100.0 * reclass / n, 2) if n else None,
        "dropped_of_fixed_pct": round_half_up(100.0 * fixed_only / n_fix, 2) if n_fix else None,
        "dropped_of_fixed_pct_1dp": round_half_up(100.0 * fixed_only / n_fix, 1) if n_fix else None,
        "gained_of_allele_pct": round_half_up(100.0 * allele_only / n_all, 2) if n_all else None,
        "jaccard": round(both / union, 4) if union else None,
    }


def main() -> None:
    print("=== 1. Vitis vinifera (54 filtered phased genes) retrospective screen ===")
    gm = pd.read_csv(RES / "tempranillo_code4_nmask_indelfree100_gene_model.csv")
    gm54 = gm[~gm["gene_id"].isin(["VIT_05s0136g00260", "VIT_02s0033g00870"])].dropna(
        subset=["f_rem_TT", "pooled_ratio_TB_TT"]
    ).copy()
    assert len(gm54) == 54
    vitis_screens = {}
    R_v = gm54["pooled_ratio_TB_TT"].to_numpy(dtype=float)
    f_v = gm54["f_rem_TT"].to_numpy(dtype=float)
    for mode in ("directional_partial", "ge_120x", "ge_125x", "ge_140x"):
        nv, al = screen_metrics(R_v, f_v, mode)
        s = summarize_binary_screen(nv, al)
        s["s8_in_fixed_only"] = bool((gm54["gene_id"].to_numpy() == "VIT_05s0062g00120")[nv & (~al)].any())
        vitis_screens[mode] = s

    nv0, al0 = screen_metrics(R_v, f_v, "directional_partial")
    vitis_margins = {}
    for mg in (0.025, 0.05):
        far = (np.abs(R_v - 0.5) > mg) & (np.abs(R_v - f_v) > mg)
        recl_far = int(((nv0 != al0) & far).sum())
        vitis_margins[f"margin_{mg}"] = {"reclassified_n": recl_far, "pct_of_54": round(100.0 * recl_far / 54, 2)}

    print("=== 2. Populus CN=1 (8,211 genes) & paired CN=1/CN=3 (2,783 genes, 13 chromosomes) ===")
    cn1_ge = pd.read_csv(RES / "v3_populus_cn1_nmask_hap_matched.csv")
    cn3_ge = pd.read_csv(RES / "v3_populus_cn3_nmask_hap_matched.csv")
    paired_base = pd.read_csv(RES / "v3_populus_paired_del_ins.csv")
    assert len(paired_base) == 2783

    cn1_pure_all = cn1_ge[
        (cn1_ge["dp_all"] >= 100)
        & (cn1_ge["var_ase_dp"] >= 10)
        & (cn1_ge["var_f_delt"] >= 0.90)
        & (cn1_ge["R_all"] > 0)
        & (cn1_ge["f_all"] >= 0.05)
        & (cn1_ge["f_all"] <= 0.95)
    ].copy()
    s1h = cn1_pure_all.groupby("gene_id", as_index=False).agg(
        chrom=("chrom", "first"),
        n_del_events=("event_id", "nunique"),
        f_all=("f_all", "first"),
        R_all=("R_all", "median"),
    )
    assert len(s1h) == 8211

    pop_s1h_screens = {}
    R_h = s1h["R_all"].to_numpy(dtype=float)
    f_h = s1h["f_all"].to_numpy(dtype=float)
    for mode in ("directional_partial", "ge_120x", "ge_125x", "ge_140x"):
        nv, al = screen_metrics(R_h, f_h, mode)
        pop_s1h_screens[mode] = summarize_binary_screen(nv, al)

    nv_h, al_h = screen_metrics(R_h, f_h, "directional_partial")
    s1h_margins = {}
    for mg in (0.025, 0.05):
        far = (np.abs(R_h - 0.5) > mg) & (np.abs(R_h - f_h) > mg)
        recl = (nv_h != al_h) & far
        s1h_margins[f"margin_{mg}"] = {
            "reclassified_n": int(recl.sum()),
            "pct_of_8211": round(100.0 * float(recl.sum()) / len(s1h), 2),
            "fixed_only_n": int((nv_h & (~al_h) & far).sum()),
            "allele_only_n": int(((~nv_h) & al_h & far).sum()),
        }

    # Paired 2,783 chromosome-by-chromosome + LOCO slope inversion + CN=3 maternal-share MAE
    paired = paired_base.merge(s1h[["gene_id", "chrom", "n_del_events"]], on="gene_id", how="left")
    cn3_valid_ase = cn3_ge[cn3_ge["var_ase_dp"] >= 20].copy()
    cn3_gene_fobs = cn3_valid_ase.groupby("gene_id")["var_f_delt"].median().rename("cn3_obs_f_delt")
    paired = paired.merge(cn3_gene_fobs, on="gene_id", how="left")
    paired["naive_pc"] = (paired["R_del"] > 0.5) & (paired["R_del"] < 1.0)
    paired["allele_pc"] = (paired["R_del"] > paired["f_all"]) & (paired["R_del"] < 1.0)
    paired["reclass"] = paired["naive_pc"] != paired["allele_pc"]
    paired["reclass_120"] = (paired["R_del"] >= 0.60) != ((paired["R_del"] / paired["f_all"]) >= 1.20)
    paired["pred_f_cn3"] = paired["f_all"] / (2.0 - paired["f_all"])

    chrom_rows = []
    for ch, grp in paired.groupby("chrom"):
        rho_del = float(stats.spearmanr(grp["f_all"], grp["R_del"]).statistic)
        rho_ins = float(stats.spearmanr(grp["f_all"], grp["R_ins"]).statistic)
        sub_a = grp.dropna(subset=["cn3_obs_f_delt"])
        mae_f_fix = float(np.mean(np.abs(sub_a["cn3_obs_f_delt"] - 1.0 / 3.0)))
        mae_f_all = float(np.mean(np.abs(sub_a["cn3_obs_f_delt"] - sub_a["pred_f_cn3"])))
        sub_r = sub_a[sub_a["reclass"]]
        mae_r_fix = float(np.mean(np.abs(sub_r["cn3_obs_f_delt"] - 1.0 / 3.0))) if len(sub_r) else float("nan")
        mae_r_all = float(np.mean(np.abs(sub_r["cn3_obs_f_delt"] - sub_r["pred_f_cn3"]))) if len(sub_r) else float("nan")
        chrom_rows.append({
            "chrom": str(ch),
            "n_paired": len(grp),
            "rho_f_Rdel": round(rho_del, 4),
            "rho_f_Rins": round(rho_ins, 4),
            "n_ase_eval": len(sub_a),
            "n_reclass_ase": len(sub_r),
            "cn3_f_mae_red_all_pct": round(100.0 * (mae_f_fix - mae_f_all) / mae_f_fix, 2),
            "cn3_f_mae_red_reclass_pct": round(100.0 * (mae_r_fix - mae_r_all) / mae_r_fix, 2) if len(sub_r) else float("nan"),
        })
    chrom_df = pd.DataFrame(chrom_rows).sort_values("chrom", key=lambda s: s.astype(int))
    chrom_df.to_csv(RES / "v40_paired_2783_by_chrom.csv", index=False)

    n_pos_del = int((chrom_df["rho_f_Rdel"] > 0).sum())
    n_neg_ins = int((chrom_df["rho_f_Rins"] < 0).sum())
    loco_del, loco_ins = [], []
    for ch in chrom_df["chrom"]:
        sub = paired[paired["chrom"].astype(str) != ch]
        loco_del.append(float(stats.spearmanr(sub["f_all"], sub["R_del"]).statistic))
        loco_ins.append(float(stats.spearmanr(sub["f_all"], sub["R_ins"]).statistic))

    p_eval = paired.dropna(subset=["cn3_obs_f_delt"]).copy()
    p_recl = p_eval[p_eval["reclass"]].copy()
    p_eval[[
        "gene_id", "chrom", "f_all", "R_del", "R_ins", "cn3_obs_f_delt", "pred_f_cn3",
        "naive_pc", "allele_pc", "reclass", "reclass_120",
    ]].sort_values(["chrom", "gene_id"]).to_csv(RES / "v41_paired_2763_cn3_eval.csv", index=False)

    def eval_mae_pair(df_sub: pd.DataFrame) -> dict:
        mf_fix = float(np.mean(np.abs(df_sub["cn3_obs_f_delt"] - 1.0 / 3.0)))
        mf_all = float(np.mean(np.abs(df_sub["cn3_obs_f_delt"] - df_sub["pred_f_cn3"])))
        mr_fix = float(np.mean(np.abs(df_sub["R_ins"] - 1.5)))
        mr_all = float(np.mean(np.abs(df_sub["R_ins"] - (2.0 - df_sub["f_all"]))))
        closer_f = int((np.abs(df_sub["cn3_obs_f_delt"] - df_sub["pred_f_cn3"]) < np.abs(df_sub["cn3_obs_f_delt"] - 1.0 / 3.0)).sum())
        return {
            "n": int(len(df_sub)),
            "maternal_frac_mae_fixed": round(mf_fix, 5),
            "maternal_frac_mae_allelic": round(mf_all, 5),
            "maternal_frac_mae_red_pct": round(100.0 * (mf_fix - mf_all) / mf_fix, 2),
            "maternal_frac_closer_n": closer_f,
            "maternal_frac_closer_pct": round(100.0 * closer_f / len(df_sub), 2),
            "total_rna_mae_fixed": round(mr_fix, 5),
            "total_rna_mae_allelic": round(mr_all, 5),
            "total_rna_mae_red_pct": round(100.0 * (mr_fix - mr_all) / mr_fix, 2),
        }

    gene_level_cn3_eval = {
        "all_paired_ase": eval_mae_pair(p_eval),
        "reclassified_ase": eval_mae_pair(p_recl),
    }

    print("=== 3. Loading full raw 88-tree Populus expression & ASE matrices ===")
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

    genos = list(c6_b500.columns[4:])
    g2i = {g: i for i, g in enumerate(genos)}
    ploidy_map = dict(zip(ploidy_df["genotype"], ploidy_df["inferred_wgs_ploidy"]))
    mother_map = dict(zip(mat_qc["genotype"], mat_qc["inferred_mother"]))
    so598_2n = sorted([g for g in genos if ploidy_map[g] == "2n" and mother_map[g] == "SO598SL"])
    assert len(so598_2n) == 88
    t_to_88 = {g: i for i, g in enumerate(so598_2n)}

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
    gene_meta = genes_main.set_index("gene_id")

    cnt_df = pd.read_csv(c5_agg / "poplar300_gene_counts.tsv.gz", sep="\t", index_col=0)
    valid_gids = [g for g in cnt_df.index if g in gene_meta.index and gene_meta.loc[g, "b500_idx"] >= 0]
    gid_to_row = {g: i for i, g in enumerate(valid_gids)}
    G = len(valid_gids)
    b500_of_g = gene_meta.loc[valid_gids, "b500_idx"].to_numpy()
    b100_of_g = gene_meta.loc[valid_gids, "b100_idx"].to_numpy()
    chr_of_g = gene_meta.loc[valid_gids, "chrom"].to_numpy()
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
            cnv_chrs[cr["genotype"]].add(str(cr["chrom"]))

    allowed_runs = {
        r for r in all_runs
        if r not in LOW_QC_RUNS and r not in SWAP_2N_RUNS and run_to_geno[r] in t_to_88
    }
    assert len(allowed_runs) == 256

    ref_cols = [run_to_cnt_col[r] for r in all_runs if r in allowed_runs]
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
    expr_88 = np.full((G, 88), np.nan, dtype=np.float64)
    delt_88 = np.zeros((G, 88), dtype=np.int32)
    nig_88 = np.zeros((G, 88), dtype=np.int32)
    dip_88 = np.zeros((G, 88), dtype=bool)
    for ti, g in enumerate(so598_2n):
        cols = [run_to_cnt_col[r] for r in all_runs if r in allowed_runs and run_to_geno[r] == g]
        expr_88[:, ti] = norm_e[:, cols].mean(axis=1)
        delt_88[:, ti] = d_run[:, cols].sum(axis=1)
        nig_88[:, ti] = n_run[:, cols].sum(axis=1)
        gi = g2i[g]
        bad = cnv_chrs[g]
        cn5 = c6_b500_mat[b500_of_g, gi]
        cn1 = c6_b100_mat[b100_of_g, gi]
        cok = np.array([ch not in bad for ch in chr_of_g])
        dip_88[:, ti] = cok & (cn5 >= 0.85) & (cn5 <= 1.15) & ((cn1 < 0) | ((cn1 >= 0.75) & (cn1 <= 1.25)))

    cn1_pure = cn1_pure_all.copy()
    cn1_pure["g_row"] = cn1_pure["gene_id"].map(gid_to_row)
    cn1_pure["t_idx"] = cn1_pure["genotype"].map(t_to_88)

    cn3_clean = cn3_ge[
        (cn3_ge["dp_all"] >= 100)
        & (cn3_ge["R_all"] > 0)
        & (cn3_ge["f_all"] >= 0.05)
        & (cn3_ge["f_all"] <= 0.95)
    ].copy()
    cn3_clean["g_row"] = cn3_clean["gene_id"].map(gid_to_row)
    cn3_clean["t_idx"] = cn3_clean["genotype"].map(t_to_88)

    cn1_trees = sorted(cn1_pure["genotype"].unique())
    cn3_trees = sorted(cn3_clean["genotype"].unique())
    overlap_trees = sorted(set(cn1_trees) & set(cn3_trees))

    # Per-tree reclassification summary across all 52 independent CN=1 trees
    tree_rows = []
    for g, grp in cn1_pure.groupby("genotype"):
        row = {"genotype": g, "n_genes": len(grp)}
        R_t = grp["R_all"].to_numpy(dtype=float)
        f_t = grp["f_all"].to_numpy(dtype=float)
        for mode in ("directional_partial", "ge_120x", "ge_125x", "ge_140x"):
            nv, al = screen_metrics(R_t, f_t, mode)
            sm = summarize_binary_screen(nv, al)
            row[f"{mode}_reclass_pct"] = sm["reclassified_pct"]
            row[f"{mode}_drop_of_fixed_pct"] = sm["dropped_of_fixed_pct"]
            row[f"{mode}_jaccard"] = sm["jaccard"]
        tree_rows.append(row)
    tree52_df = pd.DataFrame(tree_rows).sort_values("genotype")
    tree52_df.to_csv(RES / "v40_reclassification_per_tree52.csv", index=False)

    per_tree_summary = {}
    for mode in ("directional_partial", "ge_120x", "ge_125x", "ge_140x"):
        rc = tree52_df[f"{mode}_reclass_pct"].dropna()
        dr = tree52_df[f"{mode}_drop_of_fixed_pct"].dropna()
        jc = tree52_df[f"{mode}_jaccard"].dropna()
        per_tree_summary[mode] = {
            "n_trees": int(len(rc)),
            "median_reclass_pct": round(float(rc.median()), 2),
            "iqr_reclass_pct": [round(float(rc.quantile(0.25)), 2), round(float(rc.quantile(0.75)), 2)],
            "min_max_reclass_pct": [round(float(rc.min()), 2), round(float(rc.max()), 2)],
            "median_drop_of_fixed_pct": round(float(dr.median()), 2),
            "iqr_drop_of_fixed_pct": [round(float(dr.quantile(0.25)), 2), round(float(dr.quantile(0.75)), 2)],
            "median_jaccard": round(float(jc.median()), 4),
        }

    active_rows = np.unique(np.concatenate([cn1_pure["g_row"].to_numpy(), cn3_clean["g_row"].to_numpy()]))
    old_to_act = {int(old): i for i, old in enumerate(active_rows)}
    cn1_pure["g_act"] = cn1_pure["g_row"].map(old_to_act)
    cn3_clean["g_act"] = cn3_clean["g_row"].map(old_to_act)
    expr_act = expr_88[active_rows]
    delt_act = delt_88[active_rows]
    nig_act = nig_88[active_rows]
    dip_act = dip_88[active_rows]
    expr_dip_inf = np.where(dip_act, expr_act, np.inf)
    row_arange = np.arange(len(active_rows))

    def compute_ref_from_weights(w88: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        dw = dip_act * w88[None, :]
        d_sum = (delt_act * dw).sum(axis=1)
        n_sum = (nig_act * dw).sum(axis=1)
        dp = d_sum + n_sum
        f = np.where(dp >= 20, d_sum / np.maximum(dp, 1), np.nan)
        idx_rep = np.repeat(np.arange(88), w88.astype(int))
        e_sub = expr_dip_inf[:, idx_rep]
        cnt = np.isfinite(e_sub).sum(axis=1)
        s = np.sort(e_sub, axis=1)
        mid_hi = np.clip(cnt // 2, 0, s.shape[1] - 1)
        mid_lo = np.clip((cnt - 1) // 2, 0, s.shape[1] - 1)
        e_dip = np.where(cnt > 0, 0.5 * (s[row_arange, mid_lo] + s[row_arange, mid_hi]), np.nan)
        return f, e_dip, dp

    f_chk, edip_chk, _ = compute_ref_from_weights(np.ones(88, dtype=int))
    r_chk = expr_act[cn1_pure["g_act"].to_numpy(), cn1_pure["t_idx"].to_numpy()] / edip_chk[cn1_pure["g_act"].to_numpy()]
    assert float(np.nanmax(np.abs(f_chk[cn1_pure["g_act"].to_numpy()] - cn1_pure["f_all"].to_numpy()))) < 1e-5
    assert float(np.nanmax(np.abs(r_chk - cn1_pure["R_all"].to_numpy()))) < 1e-5

    cn1_g_arr = cn1_pure["g_act"].to_numpy()
    cn1_t_arr = cn1_pure["t_idx"].to_numpy()
    cn1_evar = expr_act[cn1_g_arr, cn1_t_arr]

    cn3_ase = cn3_clean[cn3_clean["var_ase_dp"] >= 20].copy()
    cn3_g_arr = cn3_ase["g_act"].to_numpy()
    cn3_t_arr = cn3_ase["t_idx"].to_numpy()
    cn3_evar = expr_act[cn3_g_arr, cn3_t_arr]
    cn3_fobs = cn3_ase["var_f_delt"].to_numpy(dtype=float)

    def evaluate_split(w_ref_A: np.ndarray, w_ref_B: np.ndarray, cn1_mask: np.ndarray, cn3_mask: np.ndarray) -> dict:
        fA, edipA, _ = compute_ref_from_weights(w_ref_A)
        _, edipB, _ = compute_ref_from_weights(w_ref_B)

        g1, t1, e1 = cn1_g_arr[cn1_mask], cn1_t_arr[cn1_mask], cn1_evar[cn1_mask]
        f1, r1 = fA[g1], e1 / edipA[g1]
        ok1 = np.isfinite(f1) & np.isfinite(r1) & (f1 >= 0.05) & (f1 <= 0.95) & (r1 > 0)
        df1 = pd.DataFrame({"g": g1[ok1], "t": t1[ok1], "f": f1[ok1], "R": r1[ok1]})
        g1_agg = df1.groupby("g").agg(f=("f", "first"), R_del=("R", "median"))
        g1_agg["reclass"] = ((g1_agg["R_del"] > 0.5) & (g1_agg["R_del"] < 1.0)) != (
            (g1_agg["R_del"] > g1_agg["f"]) & (g1_agg["R_del"] < 1.0)
        )

        g3, t3, e3, fo3 = cn3_g_arr[cn3_mask], cn3_t_arr[cn3_mask], cn3_evar[cn3_mask], cn3_fobs[cn3_mask]
        f3, r3 = fA[g3], e3 / edipB[g3]
        ok3 = np.isfinite(f3) & np.isfinite(r3) & np.isfinite(fo3) & (f3 >= 0.05) & (f3 <= 0.95) & (r3 > 0)
        df3 = pd.DataFrame({"g": g3[ok3], "t": t3[ok3], "f": f3[ok3], "R_ins": r3[ok3], "f_obs": fo3[ok3]})
        df3 = df3.merge(g1_agg[["reclass"]], left_on="g", right_index=True, how="inner")
        df3["pred_f"] = df3["f"] / (2.0 - df3["f"])
        df3["err_f_fix"] = np.abs(df3["f_obs"] - 1.0 / 3.0)
        df3["err_f_all"] = np.abs(df3["f_obs"] - df3["pred_f"])
        df3["err_r_fix"] = np.abs(df3["R_ins"] - 1.5)
        df3["err_r_all"] = np.abs(df3["R_ins"] - (2.0 - df3["f"]))

        g3_agg = df3.groupby("g").agg(f=("f", "first"), R_ins=("R_ins", "median"), f_obs=("f_obs", "median"), reclass=("reclass", "first"))
        g3_agg["pred_f"] = g3_agg["f"] / (2.0 - g3_agg["f"])

        def summarize_g3(sub):
            mf_fix = float(np.mean(np.abs(sub["f_obs"] - 1.0 / 3.0)))
            mf_all = float(np.mean(np.abs(sub["f_obs"] - sub["pred_f"])))
            mr_fix = float(np.mean(np.abs(sub["R_ins"] - 1.5)))
            mr_all = float(np.mean(np.abs(sub["R_ins"] - (2.0 - sub["f"]))))
            return {
                "n_genes": len(sub),
                "f_mae_red_pct": 100.0 * (mf_fix - mf_all) / mf_fix,
                "r_mae_red_pct": 100.0 * (mr_fix - mr_all) / mr_fix,
            }

        def summarize_t3(sub_ge):
            tg = sub_ge.groupby("t").agg(
                ef_fix=("err_f_fix", "mean"), ef_all=("err_f_all", "mean"),
                er_fix=("err_r_fix", "mean"), er_all=("err_r_all", "mean"), n=("g", "count"),
            )
            tg = tg[tg["n"] >= 5]
            f_red = 100.0 * (tg["ef_fix"] - tg["ef_all"]) / tg["ef_fix"]
            r_red = 100.0 * (tg["er_fix"] - tg["er_all"]) / tg["er_fix"]
            return {
                "n_trees": len(tg),
                "tree_med_f_mae_red_pct": float(f_red.median()),
                "tree_med_r_mae_red_pct": float(r_red.median()),
            }

        return {
            "n_cn1_genes": len(g1_agg),
            "cn1_reclass_pct": 100.0 * float(g1_agg["reclass"].mean()),
            "gene_all": summarize_g3(g3_agg),
            "gene_reclass": summarize_g3(g3_agg[g3_agg["reclass"]]),
            "tree_all": summarize_t3(df3),
            "tree_reclass": summarize_t3(df3[df3["reclass"]]),
        }

    def agg_splits(res_list: list[dict]) -> dict:
        return {
            "n_splits": len(res_list),
            "mean_cn1_genes": round(float(np.mean([x["n_cn1_genes"] for x in res_list])), 1),
            "mean_cn1_reclass_pct": round(float(np.mean([x["cn1_reclass_pct"] for x in res_list])), 2),
            "sd_cn1_reclass_pct": round(float(np.std([x["cn1_reclass_pct"] for x in res_list], ddof=1)), 2),
            "gene_all_n_mean": round(float(np.mean([x["gene_all"]["n_genes"] for x in res_list])), 1),
            "gene_all_f_mae_red_mean_pct": round(float(np.mean([x["gene_all"]["f_mae_red_pct"] for x in res_list])), 2),
            "gene_all_f_mae_red_sd_pct": round(float(np.std([x["gene_all"]["f_mae_red_pct"] for x in res_list], ddof=1)), 2),
            "gene_all_r_mae_red_mean_pct": round(float(np.mean([x["gene_all"]["r_mae_red_pct"] for x in res_list])), 2),
            "gene_reclass_n_mean": round(float(np.mean([x["gene_reclass"]["n_genes"] for x in res_list])), 1),
            "gene_reclass_f_mae_red_mean_pct": round(float(np.mean([x["gene_reclass"]["f_mae_red_pct"] for x in res_list])), 2),
            "gene_reclass_f_mae_red_sd_pct": round(float(np.std([x["gene_reclass"]["f_mae_red_pct"] for x in res_list], ddof=1)), 2),
            "gene_reclass_r_mae_red_mean_pct": round(float(np.mean([x["gene_reclass"]["r_mae_red_pct"] for x in res_list])), 2),
            "tree_all_n_mean": round(float(np.mean([x["tree_all"]["n_trees"] for x in res_list])), 1),
            "tree_all_med_f_mae_red_mean_pct": round(float(np.mean([x["tree_all"]["tree_med_f_mae_red_pct"] for x in res_list])), 2),
            "tree_reclass_med_f_mae_red_mean_pct": round(float(np.mean([x["tree_reclass"]["tree_med_f_mae_red_pct"] for x in res_list])), 2),
        }

    print("=== 4. Running 25 disjoint 44-vs.-44 diploid-ref & disjoint variant-tree splits ===")
    rng = np.random.default_rng(2026)
    all_cn1_mask = np.ones(len(cn1_pure), dtype=bool)
    all_cn3_mask = np.ones(len(cn3_ase), dtype=bool)
    split25_res = []
    for _ in range(25):
        perm = rng.permutation(88)
        wA = np.zeros(88, dtype=int); wA[perm[:44]] = 1
        wB = np.zeros(88, dtype=int); wB[perm[44:]] = 1
        split25_res.append(evaluate_split(wA, wB, all_cn1_mask, all_cn3_mask))
    disjoint_ref_summary = agg_splits(split25_res)

    overlap_set = set(overlap_trees)
    cn1_only_mask = ~cn1_pure["genotype"].isin(overlap_set).to_numpy()
    cn3_only_mask = ~cn3_ase["genotype"].isin(overlap_set).to_numpy()
    ov_idx = np.array([t_to_88[g] for g in overlap_trees], dtype=np.int32)
    rng2 = np.random.default_rng(2027)
    strict_excl_res, strict_assign_res = [], []
    for _ in range(25):
        perm = rng2.permutation(88)
        wA = np.zeros(88, dtype=int); wA[perm[:44]] = 1
        wB = np.zeros(88, dtype=int); wB[perm[44:]] = 1
        strict_excl_res.append(evaluate_split(wA, wB, cn1_only_mask, cn3_only_mask))
        op = rng2.permutation(ov_idx)
        ov_for_cn1 = set(op[: len(op) // 2].tolist())
        ov_for_cn3 = set(op[len(op) // 2 :].tolist())
        m1 = ~np.isin(cn1_t_arr, list(ov_for_cn3))
        m3 = ~np.isin(cn3_t_arr, list(ov_for_cn1))
        strict_assign_res.append(evaluate_split(wA, wB, m1, m3))

    disjoint_trees_excl_summary = {
        "n_overlap_trees_excluded": len(overlap_trees),
        "n_cn1_only_trees": int(cn1_pure.loc[cn1_only_mask, "genotype"].nunique()),
        "n_cn3_only_trees": int(cn3_ase.loc[cn3_only_mask, "genotype"].nunique()),
        **agg_splits(strict_excl_res),
    }
    disjoint_trees_assigned_summary = {
        "n_overlap_trees_split_disjoint": len(overlap_trees),
        **agg_splits(strict_assign_res),
    }

    # Export all 75 individual split rows for independent recomputation
    split_rows_export = []
    for design_name, rlist in [
        ("panel_split_44v44", split25_res),
        ("carrier_excl_21", strict_excl_res),
        ("carrier_split_10_11", strict_assign_res),
    ]:
        for si, x in enumerate(rlist, 1):
            split_rows_export.append({
                "design": design_name,
                "split_id": si,
                "n_cn1_genes": x["n_cn1_genes"],
                "cn1_reclass_pct": round(x["cn1_reclass_pct"], 4),
                "gene_all_n": x["gene_all"]["n_genes"],
                "gene_all_f_mae_red_pct": round(x["gene_all"]["f_mae_red_pct"], 4),
                "gene_all_r_mae_red_pct": round(x["gene_all"]["r_mae_red_pct"], 4),
                "gene_reclass_n": x["gene_reclass"]["n_genes"],
                "gene_reclass_f_mae_red_pct": round(x["gene_reclass"]["f_mae_red_pct"], 4),
                "gene_reclass_r_mae_red_pct": round(x["gene_reclass"]["r_mae_red_pct"], 4),
                "tree_all_n": x["tree_all"]["n_trees"],
                "tree_all_med_f_mae_red_pct": round(x["tree_all"]["tree_med_f_mae_red_pct"], 4),
                "tree_reclass_med_f_mae_red_pct": round(x["tree_reclass"]["tree_med_f_mae_red_pct"], 4),
            })
    pd.DataFrame(split_rows_export).to_csv(RES / "v41_disjoint_splits_25.csv", index=False)

    print("=== 5. Running 500-replicate whole-tree cluster bootstrap (end-to-end recomputation) ===")
    rng_b = np.random.default_rng(2026)
    cn1_by_t = [np.where(cn1_t_arr == ti)[0] for ti in range(88)]
    cn3_by_t = [np.where(cn3_t_arr == ti)[0] for ti in range(88)]
    boot_recs = []
    for _ in range(500):
        draw = rng_b.integers(0, 88, size=88)
        w = np.bincount(draw, minlength=88)
        fB, edipB, _ = compute_ref_from_weights(w)

        c1_idx = np.concatenate([cn1_by_t[ti] for ti in draw if len(cn1_by_t[ti]) > 0])
        g1, e1 = cn1_g_arr[c1_idx], cn1_evar[c1_idx]
        f1, r1 = fB[g1], e1 / edipB[g1]
        ok1 = np.isfinite(f1) & np.isfinite(r1) & (f1 >= 0.05) & (f1 <= 0.95) & (r1 > 0)
        g1_agg = pd.DataFrame({"g": g1[ok1], "f": f1[ok1], "R": r1[ok1]}).groupby("g").agg(f=("f", "first"), R_del=("R", "median"))
        nv_d = (g1_agg["R_del"] > 0.5) & (g1_agg["R_del"] < 1.0)
        al_d = (g1_agg["R_del"] > g1_agg["f"]) & (g1_agg["R_del"] < 1.0)
        recl_d = nv_d != al_d
        nv_120 = g1_agg["R_del"] >= 0.60
        al_120 = (g1_agg["R_del"] / g1_agg["f"]) >= 1.20
        recl_120 = nv_120 != al_120

        c3_idx = np.concatenate([cn3_by_t[ti] for ti in draw if len(cn3_by_t[ti]) > 0])
        g3, e3, fo3 = cn3_g_arr[c3_idx], cn3_evar[c3_idx], cn3_fobs[c3_idx]
        f3, r3 = fB[g3], e3 / edipB[g3]
        ok3 = np.isfinite(f3) & np.isfinite(r3) & np.isfinite(fo3) & (f3 >= 0.05) & (f3 <= 0.95) & (r3 > 0)
        g3_agg = pd.DataFrame({"g": g3[ok3], "f": f3[ok3], "R_ins": r3[ok3], "f_obs": fo3[ok3]}).groupby("g").agg(
            f=("f", "first"), R_ins=("R_ins", "median"), f_obs=("f_obs", "median")
        )
        g3_agg["recl"] = recl_d.reindex(g3_agg.index)
        g3_m = g3_agg.dropna(subset=["recl"]).copy()
        g3_m["pred_f"] = g3_m["f"] / (2.0 - g3_m["f"])

        def mae_red(sub):
            if len(sub) < 10:
                return float("nan"), float("nan")
            mf_fix = np.mean(np.abs(sub["f_obs"] - 1.0 / 3.0))
            mf_all = np.mean(np.abs(sub["f_obs"] - sub["pred_f"]))
            mr_fix = np.mean(np.abs(sub["R_ins"] - 1.5))
            mr_all = np.mean(np.abs(sub["R_ins"] - (2.0 - sub["f"])))
            return float(100.0 * (mf_fix - mf_all) / mf_fix), float(100.0 * (mr_fix - mr_all) / mr_fix)

        fa_red, ra_red = mae_red(g3_m)
        fr_red, rr_red = mae_red(g3_m[g3_m["recl"].astype(bool)])
        boot_recs.append({
            "recl_dir_pct": 100.0 * float(recl_d.mean()),
            "drop_dir_of_fixed_pct": 100.0 * float((nv_d & (~al_d)).sum() / max(1, int(nv_d.sum()))),
            "recl_120_pct": 100.0 * float(recl_120.mean()),
            "drop_120_of_fixed_pct": 100.0 * float((nv_120 & (~al_120)).sum() / max(1, int(nv_120.sum()))),
            "cn3_all_f_red_pct": fa_red,
            "cn3_all_r_red_pct": ra_red,
            "cn3_recl_f_red_pct": fr_red,
            "cn3_recl_r_red_pct": rr_red,
        })

    bdf = pd.DataFrame(boot_recs)
    bdf.insert(0, "resample_id", np.arange(1, len(bdf) + 1))
    bdf.to_csv(RES / "v41_whole_tree_bootstrap_500.csv", index=False)
    boot_ci = {}
    for col in [c for c in bdf.columns if c != "resample_id"]:
        v = bdf[col].dropna().to_numpy()
        boot_ci[col] = {
            "n_valid": int(len(v)),
            "median": round(float(np.median(v)), 2),
            "ci95": [round(float(np.percentile(v, 2.5)), 2), round(float(np.percentile(v, 97.5)), 2)],
        }

    # Tree-equal-weighted CN=3 MAE
    cn3_ase_full = cn3_ase.merge(
        s1h[["gene_id", "R_all", "f_all"]].rename(columns={"R_all": "cn1_R_all", "f_all": "cn1_f_all"}),
        on="gene_id", how="inner"
    )
    cn3_ase_full["reclass"] = ((cn3_ase_full["cn1_R_all"] > 0.5) & (cn3_ase_full["cn1_R_all"] < 1.0)) != (
        (cn3_ase_full["cn1_R_all"] > cn3_ase_full["cn1_f_all"]) & (cn3_ase_full["cn1_R_all"] < 1.0)
    )
    cn3_ase_full["pred_f_all"] = cn3_ase_full["f_all"] / (2.0 - cn3_ase_full["f_all"])
    cn3_ase_full["err_f_fix"] = np.abs(cn3_ase_full["var_f_delt"] - 1.0 / 3.0)
    cn3_ase_full["err_f_all"] = np.abs(cn3_ase_full["var_f_delt"] - cn3_ase_full["pred_f_all"])
    cn3_ase_full["err_r_fix"] = np.abs(cn3_ase_full["R_all"] - 1.5)
    cn3_ase_full["err_r_all"] = np.abs(cn3_ase_full["R_all"] - (2.0 - cn3_ase_full["f_all"]))

    def tree_weighted_cn3(sub):
        tg = sub.groupby("genotype").agg(
            n=("gene_id", "count"), ef_fix=("err_f_fix", "mean"), ef_all=("err_f_all", "mean"),
            er_fix=("err_r_fix", "mean"), er_all=("err_r_all", "mean"),
        )
        tg = tg[tg["n"] >= 5]
        f_red = 100.0 * (tg["ef_fix"] - tg["ef_all"]) / tg["ef_fix"]
        r_red = 100.0 * (tg["er_fix"] - tg["er_all"]) / tg["er_fix"]
        return {
            "n_trees_ge5": int(len(tg)),
            "f_red_pos_trees": int((f_red > 0).sum()),
            "f_red_tree_median_pct": round(float(f_red.median()), 2),
            "f_red_tree_iqr_pct": [round(float(f_red.quantile(0.25)), 2), round(float(f_red.quantile(0.75)), 2)],
            "r_red_tree_median_pct": round(float(r_red.median()), 2),
            "r_red_tree_iqr_pct": [round(float(r_red.quantile(0.25)), 2), round(float(r_red.quantile(0.75)), 2)],
        }

    tree_cn3_eval = {
        "all_paired_cn3_ge": tree_weighted_cn3(cn3_ase_full),
        "reclass_paired_cn3_ge": tree_weighted_cn3(cn3_ase_full[cn3_ase_full["reclass"]]),
    }

    # Segment-size min_genes sensitivity
    ev1 = pd.read_csv(RES / "v3_populus_cn1_events_summary.csv")
    ev3 = pd.read_csv(RES / "v3_populus_cn3_events_summary.csv")
    seg_sens = {"CN1": [], "CN3": []}
    for label, df_ev in [("CN1", ev1), ("CN3", ev3)]:
        n_col = "n_genes" if "n_genes" in df_ev.columns else [c for c in df_ev.columns if "n_" in c and "gene" in c][0]
        c_col = "med_C" if "med_C" in df_ev.columns else [c for c in df_ev.columns if "med_C" in c][0]
        for mg in (0, 15, 50, 100):
            sub = df_ev[df_ev[n_col] >= mg].dropna(subset=["size_mb", c_col])
            rho, p = stats.spearmanr(sub["size_mb"], sub[c_col])
            seg_sens[label].append({
                "min_genes": mg, "n_events": int(len(sub)), "n_trees": int(sub["genotype"].nunique()),
                "rho": round(float(rho), 4), "p": float(p),
            })

    summary_rows = []
    for sp, d_scr in [("Vitis (n=54)", vitis_screens), ("Populus S1H (n=8,211)", pop_s1h_screens)]:
        for mode, vals in d_scr.items():
            summary_rows.append({"species_scope": sp, "cutoff": mode, **vals})
    pd.DataFrame(summary_rows).to_csv(RES / "v40_reclassification_summary.csv", index=False)

    out = {
        "vitis_54_screens": vitis_screens,
        "vitis_54_margins": vitis_margins,
        "populus_s1h_8211_screens": pop_s1h_screens,
        "populus_s1h_8211_margins": s1h_margins,
        "populus_per_tree52_screens": per_tree_summary,
        "paired_2783_chrom_consistency": {
            "n_chroms": int(len(chrom_df)),
            "n_pos_del": n_pos_del,
            "n_neg_ins": n_neg_ins,
            "loco_rho_del_range": [round(min(loco_del), 4), round(max(loco_del), 4)],
            "loco_rho_ins_range": [round(min(loco_ins), 4), round(max(loco_ins), 4)],
        },
        "gene_level_paired_cn3_eval": gene_level_cn3_eval,
        "tree_equal_weighted_cn3_eval": tree_cn3_eval,
        "disjoint_44v44_diploid_ref_splits_25": disjoint_ref_summary,
        "disjoint_variant_trees_excl_overlap_25": disjoint_trees_excl_summary,
        "disjoint_variant_trees_split_overlap_25": disjoint_trees_assigned_summary,
        "whole_tree_cluster_bootstrap_500": boot_ci,
        "segment_size_min_genes_sensitivity": seg_sens,
    }
    out_json = RES / "v40_reclassification_validation_stats.json"
    out_json.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"[SAVED] {out_json}")


if __name__ == "__main__":
    main()
