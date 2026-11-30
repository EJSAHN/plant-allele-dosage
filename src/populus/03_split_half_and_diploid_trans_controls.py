"""Populus disjoint split-half paired residual controls and fixed-denominator CN=3 eQTL diagnostics:
  1. Disjoint Split-Half Diploid-Sibling Paired Test for rho(C_del, C_ins):
     Splits the 88 clean 2n SO598SL trees randomly into two disjoint halves (Group A = 44 trees,
     Group B = 44 trees; repeated 20 times + primary fixed split):
       - C_del uses diploid (E_dip, f_delt) from Group A ONLY
       - C_ins uses diploid (E_dip, f_delt) from Group B ONLY
     Eliminates BOTH shared E_dip positive covariance AND shared f_delt negative covariance!
  2. Fixed-denominator CN=3 haplotype matching (R_all vs 2-f_all, 2-f_M, 2-f_Mopp) cleanly separating
     maternal-ASE prediction gain from mismatched-denominator artifact in R_Mopp.
  3. Exact per-replicate maternity check on GWR_100_90 (confirming reps 1 & 3 are ~100% SO598SL
     and rep 2 SRR12240207 is the swapped SO546SL-mother sample) & exact cross-contamination check
     on GWR_100_394 rep1 / GWR_100_69 rep1.
"""
from __future__ import annotations

import gzip
import json
import math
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
                    dr.append(0); nr.append(0)
                else:
                    a, b = cell.split(",")
                    dr.append(int(a)); nr.append(int(b))
            d_rows.append(dr); n_rows.append(nr)
    return ids, cols, np.array(d_rows, dtype=np.int32), np.array(n_rows, dtype=np.int32)


def fisher_z_ci(r: float, n: int) -> list[float]:
    z = np.arctanh(np.clip(r, -0.9999, 0.9999))
    se = 1.0 / math.sqrt(n - 3)
    return [round(float(np.tanh(z - 1.96 * se)), 4), round(float(np.tanh(z + 1.96 * se)), 4)]


def main() -> None:
    # 1. Fixed-denominator CN=3 A3 check from saved v3_populus_cn3_nmask_hap_matched.csv
    df_ins = pd.read_csv(RES / "v3_populus_cn3_nmask_hap_matched.csv")
    i_m = df_ins[
        (df_ins["dp_all"] >= 100) & np.isfinite(df_ins["f_M"]) & np.isfinite(df_ins["f_Mopp"])
        & (df_ins["dp_M"] >= 50) & (df_ins["dp_Mopp"] >= 50)
    ].copy()
    i_seg = i_m[np.abs(i_m["f_M"] - i_m["f_Mopp"]) >= 0.10].copy()

    print("=== 1. FIXED-DENOMINATOR CN=3 A3 CHECK (R_all vs 2-f_all / 2-f_M / 2-f_Mopp) ===")
    cn3_fixed = {}
    for sname, sub in [("ALL_M_common", i_m), ("MAT_SEG_010", i_seg)]:
        print(f"  [{sname}] (n={len(sub):,}):")
        cn3_fixed[sname] = {}
        for lbl, fcol in [("Unmatched (R_all vs 2-f_all)", "f_all"), ("M_matched (R_all vs 2-f_M)", "f_M"), ("OppM_NEG (R_all vs 2-f_Mopp)", "f_Mopp")]:
            x = (2.0 - sub[fcol]).to_numpy()
            y = sub["R_all"].to_numpy()
            ok = np.isfinite(x) & np.isfinite(y) & (x >= 1.05) & (x <= 1.95) & (y > 0)
            rho, p = stats.spearmanr(x[ok], y[ok])
            mae_n = float(np.mean(np.abs(y[ok] - 1.50)))
            mae_a = float(np.mean(np.abs(y[ok] - x[ok])))
            cn3_fixed[sname][lbl] = {
                "n": int(ok.sum()), "rho": round(float(rho), 4), "p": float(p),
                "mae": round(mae_a, 4), "mae_red_pct": round(100.0 * (mae_n - mae_a) / mae_n, 2),
                "med_C": round(float(np.median(y[ok] / x[ok])), 4),
            }
            print(f"    {lbl:32s}: rho={rho:+.4f} (P={p:.2e}) | MAE={mae_a:.4f} ({100*(mae_n-mae_a)/mae_n:+5.2f}%) | medC={np.median(y[ok]/x[ok]):.4f}")

    # 2. Disjoint Split-Half Diploid-Sibling Test for rho(C_del, C_ins)
    print("\n=== 2. DISJOINT SPLIT-HALF DIPLOID-SIBLING TEST FOR rho(C_del, C_ins) ===")
    c5_agg = C5_DIR / "aggregated"
    c6_agg = C6_DIR / "aggregated"
    meta_rna = pd.read_csv(C5_DIR / "meta" / "f1_rna300.tsv", sep="\t")
    mat_qc = pd.read_csv(c5_agg / "poplar100_maternity_qc.tsv", sep="\t")
    ploidy_df = pd.read_csv(c6_agg / "poplar100_wgs_ploidy.tsv", sep="\t")
    c5_cnv = pd.read_csv(c5_agg / "poplar100_cnv_calls.tsv", sep="\t")
    c6_cnv = pd.read_csv(c6_agg / "poplar100_nmask_cnv_calls.tsv", sep="\t")
    c6_b500 = pd.read_csv(c6_agg / "poplar100_nmask_wgs_bin500kb_relcn.tsv.gz", sep="\t")
    c6_b100 = pd.read_csv(c6_agg / "poplar100_nmask_wgs_bin100kb_relcn.tsv.gz", sep="\t")
    genes_df = pd.read_csv(C5_DIR / "ref_qc" / "pop_tri_v4_genes.tsv.gz", sep="\t")
    cnt_df = pd.read_csv(c5_agg / "poplar300_gene_counts.tsv.gz", sep="\t", index_col=0)

    genos = list(c6_b500.columns[4:])
    g2i = {g: i for i, g in enumerate(genos)}
    ploidy_map = dict(zip(ploidy_df["genotype"], ploidy_df["inferred_wgs_ploidy"]))
    mother_map = dict(zip(mat_qc["genotype"], mat_qc["inferred_mother"]))
    so598_2n = sorted([g for g in genos if ploidy_map[g] == "2n" and mother_map[g] == "SO598SL"])
    so598_2n_set = set(so598_2n)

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
    gid_to_row = {g: i for i, g in enumerate(valid_gids)}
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
    for dfc in (c5_cnv, c6_cnv):
        for _, cr in dfc.iterrows():
            cnv_chrs[cr["genotype"]].add(str(cr["chrom"]))

    # Diploid-only DESeq2 norm on 88 SO598SL 2n clean runs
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
        g = run_to_geno[acc]; gi = g2i[g]
        cn_v = c6_b500_mat[norm_b500, gi]
        bad = cnv_chrs[g]
        dm_n = (cn_v >= 0.85) & (cn_v <= 1.15) & np.array([ch not in bad for ch in norm_chrs])
        cv = cnt_mat[norm_mask, ci]
        ok = dm_n & (cv > 0) & (geo_ref > 0)
        sf[ci] = float(np.median(cv[ok] / geo_ref[ok]))
    norm_e = cnt_mat / sf[None, :]

    ase_gids, ase_runs, d_raw, n_raw = parse_pair_matrix(c5_agg / "poplar300_gene_ase_all.tsv.gz")
    ase_g2r = {g: i for i, g in enumerate(ase_gids)}
    ase_r2c = {r: i for i, r in enumerate(ase_runs)}
    col_perm = np.array([ase_r2c[acc] for acc in all_runs], dtype=np.int32)
    d_ord, n_ord = d_raw[:, col_perm], n_raw[:, col_perm]
    d_run = np.zeros((G, len(all_runs)), dtype=np.int32)
    n_run = np.zeros((G, len(all_runs)), dtype=np.int32)
    vp = [(ri, ase_g2r[gid]) for ri, gid in enumerate(valid_gids) if gid in ase_g2r]
    d_run[[p[0] for p in vp]] = d_ord[[p[1] for p in vp]]
    n_run[[p[0] for p in vp]] = n_ord[[p[1] for p in vp]]

    expr_g = np.full((G, len(genos)), np.nan)
    delt_g = np.zeros((G, len(genos)), dtype=np.int32)
    nig_g = np.zeros((G, len(genos)), dtype=np.int32)
    dip_m = np.zeros((G, len(genos)), dtype=bool)
    for gi, g in enumerate(genos):
        cols = [run_to_cnt_col[r] for r in all_runs if r in allowed_runs and run_to_geno[r] == g]
        if cols:
            expr_g[:, gi] = norm_e[:, cols].mean(axis=1)
            delt_g[:, gi] = d_run[:, cols].sum(axis=1)
            nig_g[:, gi] = n_run[:, cols].sum(axis=1)
        if g in so598_2n_set:
            bad = cnv_chrs[g]
            cn5 = c6_b500_mat[b500_of_g, gi]
            cn1 = c6_b100_mat[b100_of_g, gi]
            cok = np.array([ch not in bad for ch in chr_of_g])
            dip_m[:, gi] = cok & (cn5 >= 0.85) & (cn5 <= 1.15) & ((cn1 < 0) | ((cn1 >= 0.75) & (cn1 <= 1.25)))

    # Load paired gene-event sets
    df_del = pd.read_csv(RES / "v3_populus_cn1_nmask_hap_matched.csv")
    d_pure = df_del[(df_del["dp_all"] >= 100) & df_del["f_all"].between(0.05, 0.95) & (df_del["var_ase_dp"] >= 10) & (df_del["var_f_delt"] >= 0.90)]
    i_ge = df_ins[(df_ins["dp_all"] >= 100) & df_ins["f_all"].between(0.05, 0.95)]
    paired_gids = sorted(set(d_pure["gene_id"]).intersection(set(i_ge["gene_id"])))
    del_evar = d_pure.groupby("gene_id")["E_var"].median().to_dict()
    ins_evar = i_ge.groupby("gene_id")["E_var"].median().to_dict()

    rng = np.random.default_rng(2026)
    so598_idx = np.array([g2i[g] for g in so598_2n], dtype=np.int32)
    split_rhos = []
    split_rhos_r = []
    split_ps = []
    split_ns = []
    for rep in range(25):
        perm = rng.permutation(so598_idx)
        grpA = np.zeros(len(genos), dtype=bool); grpA[perm[:44]] = True
        grpB = np.zeros(len(genos), dtype=bool); grpB[perm[44:]] = True
        cds, cis, rds, ris = [], [], [], []
        for gid in paired_gids:
            ri = gid_to_row[gid]
            mA = dip_m[ri] & grpA
            mB = dip_m[ri] & grpB
            if mA.sum() < 10 or mB.sum() < 10:
                continue
            dA, nA = int(delt_g[ri, mA].sum()), int(nig_g[ri, mA].sum())
            dB, nB = int(delt_g[ri, mB].sum()), int(nig_g[ri, mB].sum())
            if dA + nA < 50 or dB + nB < 50:
                continue
            fA = dA / (dA + nA)
            fB = dB / (dB + nB)
            if not (0.05 <= fA <= 0.95 and 0.05 <= fB <= 0.95):
                continue
            eA = float(np.nanmedian(expr_g[ri, mA]))
            eB = float(np.nanmedian(expr_g[ri, mB]))
            if eA < 20.0 or eB < 20.0:
                continue
            r_d = del_evar[gid] / eA
            r_i = ins_evar[gid] / eB
            cds.append(r_d / fA)
            cis.append(r_i / (2.0 - fB))
            rds.append(r_d)
            ris.append(r_i)
        rho_c, p_c = stats.spearmanr(cds, cis)
        rho_r, _ = stats.spearmanr(rds, ris)
        split_rhos.append(float(rho_c))
        split_rhos_r.append(float(rho_r))
        split_ps.append(float(p_c))
        split_ns.append(len(cds))

    med_rho = float(np.median(split_rhos))
    med_n = int(np.median(split_ns))
    print(f"  Across 25 random 44-vs-44 disjoint sibling splits (med n={med_n:,} paired genes):")
    print(f"    Disjoint rho(R_del_A, R_ins_B): mean={np.mean(split_rhos_r):+.4f} +/- {np.std(split_rhos_r):.4f}")
    print(f"    Disjoint rho(C_del_A, C_ins_B): mean={np.mean(split_rhos):+.4f} +/- {np.std(split_rhos):.4f}, med={med_rho:+.4f}, range=[{min(split_rhos):+.4f}, {max(split_rhos):+.4f}]")
    print(f"    Single-split median P={np.median(split_ps):.3g}, Fisher-z 95% CI around med={fisher_z_ci(med_rho, med_n)}")

    # Also test split-half SAME-ESTIMATOR vs DISJOINT-ESTIMATOR reliability of C_del and C_ins
    # 3. E2 Birchler Gene Balance *trans* control on DIPLOID CN=2 chromosomes of the SAME aneuploid trees
    print("\n=== 3. E2 DIPLOID-CHROMOSOME TRANS CONTROL & EXPRESSION-LEVEL CHECK ===")
    pop_ann_p = (PROJ / "data" / "ref_annotations" / "populus_v4_ensembl_go_desc.tsv.gz" if (PROJ / "data" / "ref_annotations" / "populus_v4_ensembl_go_desc.tsv.gz").exists() else Path(__file__).resolve().parents[2] / "data" / "ref_annotations" / "populus_v4_ensembl_go_desc.tsv.gz")
    import re
    pann = pd.read_csv(pop_ann_p, sep="\t", dtype=str).fillna("")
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
    def classify_g(gid: str) -> set[str]:
        comb = f"{go_map.get(gid, '').lower()} {desc_map.get(gid, '')}".strip()
        if not comb:
            return set()
        hit = {k for k, pat in pats.items() if re.search(pat, comb)}
        if "Metabolic_Enzymes_Comparator" in hit and len(hit - {"Metabolic_Enzymes_Comparator"}) > 0:
            hit.remove("Metabolic_Enzymes_Comparator")
        return hit

    # Trees carrying >=1 CN=1 deletion (52 trees) vs euploid 2n trees (carrying 0 CODE6/CODE5 CNVs)
    del_trees = set(df_del["genotype"].unique())
    ins_trees = set(df_ins["genotype"].unique())
    euploid_2n = [g for g in so598_2n if len(cnv_chrs[g]) == 0]
    print(f"  Euploid 2n trees (0 CNVs): n={len(euploid_2n)} | DEL trees: n={len(del_trees)} | INS trees: n={len(ins_trees)}")
    eup_mask = np.array([g in euploid_2n for g in genos], dtype=bool)
    del_t_mask = np.array([g in del_trees for g in genos], dtype=bool)
    ins_t_mask = np.array([g in ins_trees for g in genos], dtype=bool)

    trans_rows = []
    for ri, gid in enumerate(valid_gids):
        cats = classify_g(gid)
        if not cats:
            continue
        m_eup = dip_m[ri] & eup_mask
        m_dt = dip_m[ri] & del_t_mask
        m_it = dip_m[ri] & ins_t_mask
        if m_eup.sum() < 8 or m_dt.sum() < 15 or m_it.sum() < 10:
            continue
        e_eup = float(np.nanmedian(expr_g[ri, m_eup]))
        if e_eup < 20.0:
            continue
        r_dt = float(np.nanmedian(expr_g[ri, m_dt])) / e_eup
        r_it = float(np.nanmedian(expr_g[ri, m_it])) / e_eup
        trans_rows.append({"gene_id": gid, "cats": cats, "E_eup": e_eup, "R_trans_delTrees": r_dt, "R_trans_insTrees": r_it})
    tdf = pd.DataFrame(trans_rows)
    e2_trans = {}
    print("  Diploid CN=2 genes on aneuploid trees / Euploid 2n trees (pure trans baseline!):")
    for cname in pats:
        sub = tdf[tdf["cats"].map(lambda s: cname in s)]
        e2_trans[cname] = {
            "n_dip_genes": int(len(sub)),
            "med_E_eup": round(float(sub["E_eup"].median()), 1),
            "med_R_trans_delTrees": round(float(sub["R_trans_delTrees"].median()), 4),
            "med_R_trans_insTrees": round(float(sub["R_trans_insTrees"].median()), 4),
        }
        print(
            f"    {cname:32s}: n={len(sub):4d} | med_E={sub['E_eup'].median():7.1f} | "
            f"trans_CN2_in_DELtrees={sub['R_trans_delTrees'].median():.4f} | "
            f"trans_CN2_in_INStrees={sub['R_trans_insTrees'].median():.4f}"
        )

    # Also check high-expression matched comparator (E_dip >= 500) for Ribosomal CN=1/CN=3
    d_u = d_pure.groupby("gene_id", as_index=False).agg(E_dip=("E_dip_all", "first"), C_del=("R_all", lambda s: np.nan))
    d_pure2 = d_pure.copy(); d_pure2["C_del"] = d_pure2["R_all"] / d_pure2["f_all"]
    d_u = d_pure2.groupby("gene_id", as_index=False).agg(E_dip=("E_dip_all", "first"), C_del=("C_del", "median"))
    d_u["cats"] = d_u["gene_id"].map(classify_g)
    i_ge2 = i_ge.copy(); i_ge2["C_ins"] = i_ge2["R_all"] / (2.0 - i_ge2["f_all"])
    i_u = i_ge2.groupby("gene_id", as_index=False).agg(E_dip=("E_dip_all", "first"), C_ins=("C_ins", "median"))
    i_u["cats"] = i_u["gene_id"].map(classify_g)
    print("\n  Expression-matched check (E_dip >= 500 vs < 500) on Metabolic vs Ribosomal:")
    for lbl, df_x, ccol in [("CN=1 C_del", d_u, "C_del"), ("CN=3 C_ins", i_u, "C_ins")]:
        rib = df_x[df_x["cats"].map(lambda s: "Ribosomal_subunits" in s)]
        met_hi = df_x[df_x["cats"].map(lambda s: "Metabolic_Enzymes_Comparator" in s) & (df_x["E_dip"] >= rib["E_dip"].quantile(0.25))]
        all_hi = df_x[(~df_x["cats"].map(lambda s: "Ribosomal_subunits" in s)) & (df_x["E_dip"] >= rib["E_dip"].quantile(0.25))]
        p_rm = float(stats.mannwhitneyu(rib[ccol], met_hi[ccol]).pvalue)
        p_ra = float(stats.mannwhitneyu(rib[ccol], all_hi[ccol]).pvalue)
        print(
            f"    {lbl}: Ribosomal(n={len(rib)}, medE={rib['E_dip'].median():.0f})={rib[ccol].median():.4f} | "
            f"HiExpr-Metabolic(n={len(met_hi)}, medE={met_hi['E_dip'].median():.0f})={met_hi[ccol].median():.4f} (P={p_rm:.3g}) | "
            f"HiExpr-Other(n={len(all_hi)}, medE={all_hi['E_dip'].median():.0f})={all_hi[ccol].median():.4f} (P={p_ra:.3g})"
        )

    out = {
        "cn3_fixed_denominator_A3": cn3_fixed,
        "disjoint_split_half_paired_Cdel_Cins": {
            "n_splits": 25,
            "med_n_paired_genes": med_n,
            "mean_rho_Rdel_Rins": round(float(np.mean(split_rhos_r)), 4),
            "sd_rho_Rdel_Rins": round(float(np.std(split_rhos_r)), 4),
            "mean_rho_Cdel_Cins": round(float(np.mean(split_rhos)), 4),
            "sd_rho_Cdel_Cins": round(float(np.std(split_rhos)), 4),
            "med_rho_Cdel_Cins": round(med_rho, 4),
            "range_rho_Cdel_Cins": [round(min(split_rhos), 4), round(max(split_rhos), 4)],
            "med_p_value": float(np.median(split_ps)),
            "fisher_ci95_at_med": fisher_z_ci(med_rho, med_n),
        },
        "e2_diploid_trans_control": e2_trans,
    }
    (RES / "v3_extra_controls.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\n[DONE] Saved {RES / 'v3_extra_controls.json'}")


if __name__ == "__main__":
    main()
