"""WGS-anchored remaining-allele ASE model of post-deletion transcript dosage in Tempranillo grapevine.

Key tests (strictly zero RNA-to-WGS leakage):
  1. Map all 201,282 WGS-anchored SNPs to exact Ensembl 12X.52 unambiguous exonic intervals.
  2. Phase hemizygous SNPs STRICTLY by WGS genotypes + WGS allele depths:
       - TT heterozygous (0/1, DP>=12, 0.25<=VAF<=0.75)
       - TB homozygous (0/0 -> REM_IS_REF; 1/1 -> REM_IS_ALT; TB_rem>=8, TB_lost/tot<=0.02)
  3. Audit TB RNA purity (expected ~99%+) and diploid-control HISAT2 reference-mapping bias.
  4. Test the Additive Remaining-Allele Hypothesis: does pre-deletion TT remaining-allele fraction
     f_rem^(TT) predict observed TB/TT total RNA expression ratio?
       - Full pooled test
       - IRONCLAD Cross-Tissue split: Flesh f_rem^(TT) -> Skin TB/TT, and Skin f_rem^(TT) -> Flesh TB/TT
         (ZERO shared RNA-seq libraries between predictor and outcome!)
       - IRONCLAD Cross-Replicate split: TT reps {i,j} f_rem^(TT) -> TB/TT_rep_k (averaged over 3 rotations)
  5. Quantify residual true cis-compensation C_g = (Expr_TB / Expr_TT) / f_rem^(TT), stratified
     separately by REM_IS_REF vs REM_IS_ALT to rule out reference-mapping bias!
"""
from __future__ import annotations

import bisect
import gzip
import json
import re
from collections import defaultdict
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

PROJ = Path(os.environ.get("PLANT_ALLELE_DOSAGE_DIR", str(Path(__file__).resolve().parents[2])))
DATA = PROJ / "data" / "ceres_v1.0.2"
RES = PROJ / "results"


def load_exonic_intervals(gtf_gz: Path, target_chroms: set[str]) -> dict[str, list[tuple[int, int, str]]]:
    """Load merged exonic intervals per chromosome with gene_id from Ensembl 12X.52 GTF."""
    gene_exons: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
    gid_pat = re.compile(r'gene_id "([^"]+)"')
    with gzip.open(gtf_gz, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.split("\t")
            if len(p) < 9 or p[2] != "exon" or p[0] not in target_chroms:
                continue
            m = gid_pat.search(p[8])
            if not m:
                continue
            gene_exons[(p[0], m.group(1))].append((int(p[3]), int(p[4])))

    by_chr: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    for (ch, gid), ivs in gene_exons.items():
        ivs.sort()
        merged = []
        for s, e in ivs:
            if merged and s <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        for s, e in merged:
            by_chr[ch].append((s, e, gid))
    for ch in by_chr:
        by_chr[ch].sort()
    return by_chr


def build_exon_lookup(by_chr: dict[str, list[tuple[int, int, str]]]):
    """Prepare fast interval lookup via start-sorted arrays + max_len per chrom."""
    lookup = {}
    for ch, ivs in by_chr.items():
        starts = [x[0] for x in ivs]
        max_len = max((x[1] - x[0] for x in ivs), default=0)
        lookup[ch] = (ivs, starts, max_len)
    return lookup


def map_pos_to_unique_exon_gene(lookup, ch: str, pos: int) -> str | None:
    if ch not in lookup:
        return None
    ivs, starts, max_len = lookup[ch]
    # Find rightmost interval with start <= pos
    hi = bisect.bisect_right(starts, pos)
    lo = bisect.bisect_left(starts, pos - max_len)
    genes = set()
    for i in range(max(0, lo), hi):
        s, e, gid = ivs[i]
        if s <= pos <= e:
            genes.add(gid)
            if len(genes) > 1:
                return None  # ambiguous overlapping exons
    return next(iter(genes)) if len(genes) == 1 else None


def bootstrap_median_ci(vals: np.ndarray, n_boot: int = 2000, seed: int = 20261126) -> tuple[float, float, float]:
    vals = vals[np.isfinite(vals)]
    if len(vals) == 0:
        return np.nan, np.nan, np.nan
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(vals), size=(n_boot, len(vals)))
    meds = np.median(vals[idx], axis=1)
    return float(np.median(vals)), float(np.percentile(meds, 2.5)), float(np.percentile(meds, 97.5))


def parse_ad3(cell: str) -> tuple[int, int, int]:
    if cell == "0,0,0":
        return 0, 0, 0
    a, b, c = cell.split(",")
    return int(a), int(b), int(c)


def main() -> None:
    meta = pd.read_csv(DATA / "meta" / "grape72_samples.tsv", sep="\t")
    dosage = pd.read_csv(RES / "tempranillo_gene_dosage_table.csv")
    norm = pd.read_csv(RES / "counts_diploid_norm_72samples.tsv.gz", sep="\t", index_col=0)

    t_meta = meta[meta["cultivar"] == "Tempranillo"].copy()
    t_meta["geno"] = t_meta["ena_sample_title"].str[:2]
    t_meta["rep"] = t_meta["rep_ena_title"].astype(int)

    tt_all = t_meta[t_meta["geno"] == "TT"]["run_accession"].tolist()
    tb_all = t_meta[t_meta["geno"] == "TB"]["run_accession"].tolist()
    tt_flesh = t_meta[(t_meta["geno"] == "TT") & (t_meta["tissue"] == "Flesh")]["run_accession"].tolist()
    tt_skin = t_meta[(t_meta["geno"] == "TT") & (t_meta["tissue"] == "Skin")]["run_accession"].tolist()
    tb_flesh = t_meta[(t_meta["geno"] == "TB") & (t_meta["tissue"] == "Flesh")]["run_accession"].tolist()
    tb_skin = t_meta[(t_meta["geno"] == "TB") & (t_meta["tissue"] == "Skin")]["run_accession"].tolist()
    tt_by_rep = {r: t_meta[(t_meta["geno"] == "TT") & (t_meta["rep"] == r)]["run_accession"].tolist() for r in (1, 2, 3)}

    print("Loading Ensembl 12X.52 exonic intervals (chr1, chr2, chr5)...")
    by_chr = load_exonic_intervals(DATA / "pkg_ref" / "Vitis_vinifera.12X.52.gtf.gz", {"1", "2", "5"})
    exon_lookup = build_exon_lookup(by_chr)

    cn_map = dosage.set_index("gene_id")["cn_class"].to_dict()
    seg_map = dosage.set_index("gene_id")["hemi_segment"].to_dict()

    # Scan wgs_anchored_tempranillo_ase_ad.tsv.gz
    ase_path = DATA / "ase_joint" / "wgs_anchored_tempranillo_ase_ad.tsv.gz"
    hemi_snp_rows = []
    ctrl_snp_rows = []

    with gzip.open(ase_path, "rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        col_ix = {c: i for i, c in enumerate(hdr)}
        ix_wgs_tt = col_ix["WGS_TT_SRR2895164"]
        ix_wgs_tb = col_ix["WGS_TB_SRR2895165"]
        ix_tt_all = [col_ix[a] for a in tt_all]
        ix_tb_all = [col_ix[a] for a in tb_all]
        ix_tt_flesh = [col_ix[a] for a in tt_flesh]
        ix_tt_skin = [col_ix[a] for a in tt_skin]
        ix_tt_rep = {r: [col_ix[a] for a in accs] for r, accs in tt_by_rep.items()}

        n_total = 0
        n_exonic = 0
        for line in fh:
            n_total += 1
            p = line.rstrip("\n").split("\t")
            tt_gt = p[5]
            tb_gt = p[6]
            # We only care about sites where TT WGS is heterozygous (0/1)
            if tt_gt not in ("0/1", "1/0"):
                continue
            ch = p[0]
            pos = int(p[1])
            gid = map_pos_to_unique_exon_gene(exon_lookup, ch, pos)
            if gid is None:
                continue
            n_exonic += 1
            cn = cn_map.get(gid, "other")
            if cn not in ("WGS_confirmed_hemi", "WGS_confirmed_diploid_ctrl"):
                continue

            qual = float(p[4])
            if qual < 30.0:
                continue

            wtt_r, wtt_a, wtt_o = parse_ad3(p[ix_wgs_tt])
            wtb_r, wtb_a, wtb_o = parse_ad3(p[ix_wgs_tb])
            wtt_dp = wtt_r + wtt_a
            wtb_dp = wtb_r + wtb_a
            # Strict TT WGS heterozygosity filter
            if wtt_dp < 12 or wtt_o / max(1, wtt_dp + wtt_o) > 0.02:
                continue
            tt_wgs_vaf = wtt_a / wtt_dp
            if not (0.25 <= tt_wgs_vaf <= 0.75):
                continue

            # Sum RNA ADs in TT (all, flesh, skin, reps 1/2/3) and TB (all)
            def sum_group(indices):
                sr = sa = so = 0
                for idx in indices:
                    r, a, o = parse_ad3(p[idx])
                    sr += r; sa += a; so += o
                return sr, sa, so

            tt_r, tt_a, tt_o = sum_group(ix_tt_all)
            if (tt_r + tt_a) < 5:
                continue
            tb_r, tb_a, tb_o = sum_group(ix_tb_all)

            if cn == "WGS_confirmed_diploid_ctrl":
                # Diploid control: both TT and TB heterozygous in WGS
                if tb_gt in ("0/1", "1/0") and wtb_dp >= 12 and 0.25 <= (wtb_a / wtb_dp) <= 0.75:
                    ctrl_snp_rows.append({
                        "chrom": ch, "pos": pos, "gene_id": gid, "qual": qual,
                        "wgs_tt_ref": wtt_r, "wgs_tt_alt": wtt_a, "wgs_tb_ref": wtb_r, "wgs_tb_alt": wtb_a,
                        "tt_rna_ref": tt_r, "tt_rna_alt": tt_a, "tt_rna_other": tt_o,
                        "tb_rna_ref": tb_r, "tb_rna_alt": tb_a, "tb_rna_other": tb_o,
                    })
                continue

            # Hemizygous target: strict WGS TB homozygosity confirming retained allele direction
            if wtb_dp < 8 or wtb_o / max(1, wtb_dp + wtb_o) > 0.02:
                continue
            if tb_gt == "0/0" and wtb_r >= 8 and (wtb_a / wtb_dp) <= 0.02:
                rem_dir = "REM_IS_REF"
                tt_rem, tt_lost = tt_r, tt_a
                tb_rem, tb_lost = tb_r, tb_a
            elif tb_gt == "1/1" and wtb_a >= 8 and (wtb_r / wtb_dp) <= 0.02:
                rem_dir = "REM_IS_ALT"
                tt_rem, tt_lost = tt_a, tt_r
                tb_rem, tb_lost = tb_a, tb_r
            else:
                continue

            fl_r, fl_a, _ = sum_group(ix_tt_flesh)
            sk_r, sk_a, _ = sum_group(ix_tt_skin)
            rep_ads = {r: sum_group(ix_tt_rep[r]) for r in (1, 2, 3)}
            if rem_dir == "REM_IS_REF":
                fl_rem, fl_lost = fl_r, fl_a
                sk_rem, sk_lost = sk_r, sk_a
                rep_rem = {r: rep_ads[r][0] for r in (1, 2, 3)}
                rep_lost = {r: rep_ads[r][1] for r in (1, 2, 3)}
            else:
                fl_rem, fl_lost = fl_a, fl_r
                sk_rem, sk_lost = sk_a, sk_r
                rep_rem = {r: rep_ads[r][1] for r in (1, 2, 3)}
                rep_lost = {r: rep_ads[r][0] for r in (1, 2, 3)}

            hemi_snp_rows.append({
                "chrom": ch, "pos": pos, "ref": p[2], "alt": p[3], "qual": qual,
                "gene_id": gid, "hemi_segment": seg_map.get(gid, "none"), "rem_dir": rem_dir,
                "wgs_tt_ref": wtt_r, "wgs_tt_alt": wtt_a, "wgs_tb_ref": wtb_r, "wgs_tb_alt": wtb_a,
                "tt_rna_rem": tt_rem, "tt_rna_lost": tt_lost, "tt_rna_other": tt_o,
                "tb_rna_rem": tb_rem, "tb_rna_lost": tb_lost, "tb_rna_other": tb_o,
                "tt_flesh_rem": fl_rem, "tt_flesh_lost": fl_lost,
                "tt_skin_rem": sk_rem, "tt_skin_lost": sk_lost,
                "tt_rep1_rem": rep_rem[1], "tt_rep1_lost": rep_lost[1],
                "tt_rep2_rem": rep_rem[2], "tt_rep2_lost": rep_lost[2],
                "tt_rep3_rem": rep_rem[3], "tt_rep3_lost": rep_lost[3],
            })

    hemi_snps = pd.DataFrame(hemi_snp_rows)
    ctrl_snps = pd.DataFrame(ctrl_snp_rows)
    print(f"Scanned {n_total:,} WGS-anchored SNPs -> {n_exonic:,} TT-het unambiguous exonic SNPs")
    print(f"Strict WGS-phased hemizygous exonic SNPs (TT RNA>=5): {len(hemi_snps):,} across {hemi_snps['gene_id'].nunique()} genes")
    print(f"  REM_IS_REF: {(hemi_snps['rem_dir']=='REM_IS_REF').sum():,} | REM_IS_ALT: {(hemi_snps['rem_dir']=='REM_IS_ALT').sum():,}")
    print(f"Strict diploid-control het exonic SNPs (TT RNA>=5):   {len(ctrl_snps):,} across {ctrl_snps['gene_id'].nunique()} genes")

    # 1. Audit Reference Mapping Bias on Diploid Controls & TB RNA Purity on Hemizygous SNPs
    ctrl_hi = ctrl_snps[(ctrl_snps["tt_rna_ref"] + ctrl_snps["tt_rna_alt"]) >= 20].copy()
    ctrl_hi["tt_ref_frac"] = ctrl_hi["tt_rna_ref"] / (ctrl_hi["tt_rna_ref"] + ctrl_hi["tt_rna_alt"])
    ctrl_hi["tb_ref_frac"] = ctrl_hi["tb_rna_ref"] / np.maximum(1, ctrl_hi["tb_rna_ref"] + ctrl_hi["tb_rna_alt"])
    ref_bias_tt = float(ctrl_hi["tt_ref_frac"].median())
    ref_bias_tb = float(ctrl_hi["tb_ref_frac"].median())
    wgs_ctrl_ref_frac = float((ctrl_hi["wgs_tt_ref"] / (ctrl_hi["wgs_tt_ref"] + ctrl_hi["wgs_tt_alt"])).median())

    hemi_tb_hi = hemi_snps[(hemi_snps["tb_rna_rem"] + hemi_snps["tb_rna_lost"]) >= 20].copy()
    tb_purity = hemi_tb_hi["tb_rna_rem"] / (hemi_tb_hi["tb_rna_rem"] + hemi_tb_hi["tb_rna_lost"])
    print("\n=== 1. QUALITY AUDITS: REFERENCE BIAS & TB PHYSICAL DELETION PURITY ===")
    print(f"  Diploid control (n={len(ctrl_hi)} SNPs, RNA>=20): WGS REF frac={wgs_ctrl_ref_frac:.4f} | TT RNA REF frac={ref_bias_tt:.4f} | TB RNA REF frac={ref_bias_tb:.4f}")
    print(f"  Hemizygous TB RNA purity (n={len(hemi_tb_hi)} SNPs, TB RNA>=20): median={tb_purity.median():.5f}, mean={tb_purity.mean():.5f}, % SNPs >=99% pure={(tb_purity>=0.99).mean()*100:.1f}%")

    # 2. Aggregate phased SNPs to Gene Level (summing reads across phased SNPs per gene, AND tracking REF/ALT balance)
    agg = hemi_snps.groupby(["gene_id", "hemi_segment"], as_index=False).agg(
        n_snps=("pos", "count"),
        n_ref_snps=("rem_dir", lambda s: int((s == "REM_IS_REF").sum())),
        n_alt_snps=("rem_dir", lambda s: int((s == "REM_IS_ALT").sum())),
        tt_rna_rem=("tt_rna_rem", "sum"),
        tt_rna_lost=("tt_rna_lost", "sum"),
        tb_rna_rem=("tb_rna_rem", "sum"),
        tb_rna_lost=("tb_rna_lost", "sum"),
        tt_flesh_rem=("tt_flesh_rem", "sum"),
        tt_flesh_lost=("tt_flesh_lost", "sum"),
        tt_skin_rem=("tt_skin_rem", "sum"),
        tt_skin_lost=("tt_skin_lost", "sum"),
        tt_rep1_rem=("tt_rep1_rem", "sum"),
        tt_rep1_lost=("tt_rep1_lost", "sum"),
        tt_rep2_rem=("tt_rep2_rem", "sum"),
        tt_rep2_lost=("tt_rep2_lost", "sum"),
        tt_rep3_rem=("tt_rep3_rem", "sum"),
        tt_rep3_lost=("tt_rep3_lost", "sum"),
    )
    # Also compute REF-only and ALT-only gene aggregates to check reference bias symmetry
    ref_agg = hemi_snps[hemi_snps["rem_dir"] == "REM_IS_REF"].groupby("gene_id")[["tt_rna_rem", "tt_rna_lost"]].sum().rename(columns={"tt_rna_rem": "ref_only_rem", "tt_rna_lost": "ref_only_lost"})
    alt_agg = hemi_snps[hemi_snps["rem_dir"] == "REM_IS_ALT"].groupby("gene_id")[["tt_rna_rem", "tt_rna_lost"]].sum().rename(columns={"tt_rna_rem": "alt_only_rem", "tt_rna_lost": "alt_only_lost"})
    agg = agg.merge(ref_agg, on="gene_id", how="left").merge(alt_agg, on="gene_id", how="left")

    # Merge total expression ratios (overall, Flesh, Skin, and per-replicate TT)
    gene_model = agg.merge(
        dosage[["gene_id", "chr", "start", "end", "is_myba_region", "TT_wgs_depth", "TB_wgs_depth",
                "TB_TT_wgs_norm_ratio", "TT_mean_all", "TB_mean_all", "pooled_ratio_TB_TT", "pooled_log2fc_TB_TT"]],
        on="gene_id",
        how="left",
    )
    # Tissue-specific total expression
    gene_model["TT_flesh_expr"] = norm[tt_flesh].mean(axis=1).reindex(gene_model["gene_id"]).to_numpy()
    gene_model["TB_flesh_expr"] = norm[tb_flesh].mean(axis=1).reindex(gene_model["gene_id"]).to_numpy()
    gene_model["TT_skin_expr"] = norm[tt_skin].mean(axis=1).reindex(gene_model["gene_id"]).to_numpy()
    gene_model["TB_skin_expr"] = norm[tb_skin].mean(axis=1).reindex(gene_model["gene_id"]).to_numpy()
    gene_model["ratio_flesh"] = np.where(gene_model["TT_flesh_expr"] >= 10.0, gene_model["TB_flesh_expr"] / gene_model["TT_flesh_expr"], np.nan)
    gene_model["ratio_skin"] = np.where(gene_model["TT_skin_expr"] >= 10.0, gene_model["TB_skin_expr"] / gene_model["TT_skin_expr"], np.nan)

    # Replicate-specific TT total expression for cross-replicate anti-coupling check
    for r in (1, 2, 3):
        gene_model[f"TT_rep{r}_expr"] = norm[tt_by_rep[r]].mean(axis=1).reindex(gene_model["gene_id"]).to_numpy()
        gene_model[f"ratio_TB_vs_TTrep{r}"] = np.where(gene_model[f"TT_rep{r}_expr"] >= 10.0, gene_model["TB_mean_all"] / gene_model[f"TT_rep{r}_expr"], np.nan)

    # Pre-deletion remaining-allele fraction f_rem^(TT)
    gene_model["tt_ase_dp"] = gene_model["tt_rna_rem"] + gene_model["tt_rna_lost"]
    gene_model["f_rem_TT"] = gene_model["tt_rna_rem"] / np.maximum(1, gene_model["tt_ase_dp"])
    gene_model["f_rem_TT_flesh"] = np.where((gene_model["tt_flesh_rem"] + gene_model["tt_flesh_lost"]) >= 20,
                                            gene_model["tt_flesh_rem"] / np.maximum(1, gene_model["tt_flesh_rem"] + gene_model["tt_flesh_lost"]), np.nan)
    gene_model["f_rem_TT_skin"] = np.where((gene_model["tt_skin_rem"] + gene_model["tt_skin_lost"]) >= 20,
                                           gene_model["tt_skin_rem"] / np.maximum(1, gene_model["tt_skin_rem"] + gene_model["tt_skin_lost"]), np.nan)

    # True Cis-Compensation Factor C_g = observed (TB/TT) / expected f_rem^(TT)
    gene_model["cis_comp_C"] = np.where((gene_model["f_rem_TT"] > 0.02) & gene_model["pooled_ratio_TB_TT"].notna(),
                                        gene_model["pooled_ratio_TB_TT"] / gene_model["f_rem_TT"], np.nan)
    gene_model["log2_cis_comp"] = np.where(gene_model["cis_comp_C"] > 0, np.log2(gene_model["cis_comp_C"]), np.nan)

    # Filter primary analyzable genes: TT_mean_all >= 10 AND tt_ase_dp >= 20
    g20 = gene_model[(gene_model["TT_mean_all"] >= 10.0) & (gene_model["tt_ase_dp"] >= 20)].copy()
    print(f"\n=== 2. PRIMARY REMAINING-ALLELE MECHANISM TEST (n={len(g20)} WGS-confirmed hemizygous genes, TT_expr>=10 & ASE_DP>=20) ===")
    print("  Segment counts:", g20["hemi_segment"].value_counts().to_dict())

    # Evaluate correlation & predictive accuracy (f_rem_TT vs constant 0.50)
    valid = g20.dropna(subset=["pooled_ratio_TB_TT", "f_rem_TT"]).copy()
    valid_pos = valid[(valid["f_rem_TT"] > 0.02) & (valid["pooled_ratio_TB_TT"] > 0.02)].copy()
    rho_lin, p_rho_lin = stats.spearmanr(valid["f_rem_TT"], valid["pooled_ratio_TB_TT"])
    r_lin, p_r_lin = stats.pearsonr(valid["f_rem_TT"], valid["pooled_ratio_TB_TT"])
    r_log, p_r_log = stats.pearsonr(np.log2(valid_pos["f_rem_TT"]), np.log2(valid_pos["pooled_ratio_TB_TT"]))
    slope, intercept, _, _, _ = stats.linregress(np.log2(valid_pos["f_rem_TT"]), np.log2(valid_pos["pooled_ratio_TB_TT"]))
    rmse_const05 = float(np.sqrt(np.mean((valid["pooled_ratio_TB_TT"] - 0.50) ** 2)))
    rmse_frem = float(np.sqrt(np.mean((valid["pooled_ratio_TB_TT"] - valid["f_rem_TT"]) ** 2)))
    mae_const05 = float(np.mean(np.abs(valid["pooled_ratio_TB_TT"] - 0.50)))
    mae_frem = float(np.mean(np.abs(valid["pooled_ratio_TB_TT"] - valid["f_rem_TT"])))
    c_med, c_lo, c_hi = bootstrap_median_ci(valid_pos["cis_comp_C"].to_numpy())
    p_c_vs_1 = stats.wilcoxon(valid_pos["cis_comp_C"] - 1.0).pvalue

    print(f"  Linear corr(f_rem_TT, TB/TT):     Spearman rho = {rho_lin:.4f} (P={p_rho_lin:.3e}) | Pearson r = {r_lin:.4f} (P={p_r_lin:.3e}, R^2={r_lin**2:.3f})")
    print(f"  Log2   corr(log2 f_rem, log2 R):  Pearson r = {r_log:.4f} (P={p_r_log:.3e}, R^2={r_log**2:.3f}) | OLS slope = {slope:.3f}, intercept = {intercept:+.4f}")
    print(f"  Prediction error vs const 0.50:   RMSE {rmse_const05:.4f} -> {rmse_frem:.4f} ({100*(rmse_frem-rmse_const05)/rmse_const05:+.1f}%) | MAE {mae_const05:.4f} -> {mae_frem:.4f} ({100*(mae_frem-mae_const05)/mae_const05:+.1f}%)")
    print(f"  True Cis-Comp C_g = (TB/TT)/f_rem: median = {c_med:.4f} (95% CI {c_lo:.4f}-{c_hi:.4f}), Wilcoxon vs 1.0 P = {p_c_vs_1:.3e}")

    # Sensitivity across ASE depth cutoffs (>=10, >=20, >=50, >=100)
    print("\n  Depth-cutoff sensitivity:")
    for dp_cut in (10, 20, 50, 100):
        sub = gene_model[(gene_model["TT_mean_all"] >= 10.0) & (gene_model["tt_ase_dp"] >= dp_cut)].dropna(subset=["pooled_ratio_TB_TT", "f_rem_TT"])
        sub_p = sub[(sub["f_rem_TT"] > 0.02) & (sub["pooled_ratio_TB_TT"] > 0.02)]
        rho_s, p_s = stats.spearmanr(sub["f_rem_TT"], sub["pooled_ratio_TB_TT"])
        r_s, _ = stats.pearsonr(sub["f_rem_TT"], sub["pooled_ratio_TB_TT"])
        cm, clo, chi = bootstrap_median_ci(sub_p["cis_comp_C"].to_numpy())
        print(f"    ASE_DP >= {dp_cut:3d}: n={len(sub):2d} | rho={rho_s:.4f} (P={p_s:.2e}), r={r_s:.4f} | C_g med={cm:.4f} [{clo:.4f}, {chi:.4f}]")

    # 3. Zero-overlap ANTI-COUPLING TESTS: Cross-Tissue & Cross-Replicate
    print("\n=== 3. IRONCLAD ZERO-OVERLAP CROSS-TISSUE & CROSS-REPLICATE PREDICTION TESTS ===")
    fl2sk = gene_model.dropna(subset=["f_rem_TT_flesh", "ratio_skin"])
    sk2fl = gene_model.dropna(subset=["f_rem_TT_skin", "ratio_flesh"])
    for lbl, df_ct, xcol, ycol in [
        ("Flesh f_rem^(TT) -> Skin TB/TT", fl2sk, "f_rem_TT_flesh", "ratio_skin"),
        ("Skin  f_rem^(TT) -> Flesh TB/TT", sk2fl, "f_rem_TT_skin", "ratio_flesh"),
    ]:
        rho_ct, p_ct = stats.spearmanr(df_ct[xcol], df_ct[ycol])
        r_ct, pr_ct = stats.pearsonr(df_ct[xcol], df_ct[ycol])
        rmse05 = float(np.sqrt(np.mean((df_ct[ycol] - 0.50) ** 2)))
        rmse_f = float(np.sqrt(np.mean((df_ct[ycol] - df_ct[xcol]) ** 2)))
        c_ct = (df_ct[ycol] / df_ct[xcol]).replace([np.inf, -np.inf], np.nan).dropna().to_numpy()
        cm, clo, chi = bootstrap_median_ci(c_ct)
        print(f"  {lbl:32s} (n={len(df_ct):2d}): rho={rho_ct:.4f} (P={p_ct:.2e}), r={r_ct:.4f} (P={pr_ct:.2e}) | RMSE 0.50:{rmse05:.4f} -> f_rem:{rmse_f:.4f} | C_g={cm:.4f} [{clo:.4f},{chi:.4f}]")

    # Cross-replicate rotation (predict TB / TT_rep_k from f_rem in TT reps = k)
    rep_rhos = []
    rep_c_meds = []
    for k in (1, 2, 3):
        others = [r for r in (1, 2, 3) if r != k]
        rem_o = gene_model[f"tt_rep{others[0]}_rem"] + gene_model[f"tt_rep{others[1]}_rem"]
        lost_o = gene_model[f"tt_rep{others[0]}_lost"] + gene_model[f"tt_rep{others[1]}_lost"]
        dp_o = rem_o + lost_o
        f_o = np.where(dp_o >= 20, rem_o / np.maximum(1, dp_o), np.nan)
        y_k = gene_model[f"ratio_TB_vs_TTrep{k}"].to_numpy()
        m_ok = np.isfinite(f_o) & np.isfinite(y_k) & (f_o > 0.02)
        rho_k, p_k = stats.spearmanr(f_o[m_ok], y_k[m_ok])
        c_k = float(np.median(y_k[m_ok] / f_o[m_ok]))
        rep_rhos.append(rho_k); rep_c_meds.append(c_k)
        print(f"  Cross-Rep holdout rep{k} (n={int(m_ok.sum()):2d}): rho={rho_k:.4f} (P={p_k:.2e}) | C_g med={c_k:.4f}")

    # 4. Reference-Mapping Bias Symmetry Check (REM_IS_REF vs REM_IS_ALT separately)
    print("\n=== 4. REFERENCE-BIAS SYMMETRY CHECK (REM_IS_REF vs REM_IS_ALT GENES) ===")
    for tag, rem_col, lost_col in [("REM_IS_REF SNPs only", "ref_only_rem", "ref_only_lost"),
                                   ("REM_IS_ALT SNPs only", "alt_only_rem", "alt_only_lost")]:
        sub = gene_model[(gene_model["TT_mean_all"] >= 10.0) & ((gene_model[rem_col].fillna(0) + gene_model[lost_col].fillna(0)) >= 20)].copy()
        sub["f_dir"] = sub[rem_col] / (sub[rem_col] + sub[lost_col])
        sub["c_dir"] = np.where(sub["f_dir"] > 0.02, sub["pooled_ratio_TB_TT"] / sub["f_dir"], np.nan)
        rho_d, p_d = stats.spearmanr(sub["f_dir"], sub["pooled_ratio_TB_TT"])
        cm, clo, chi = bootstrap_median_ci(sub["c_dir"].dropna().to_numpy())
        fm = float(sub["f_dir"].median())
        rm = float(sub["pooled_ratio_TB_TT"].median())
        print(f"  {tag:22s} (n={len(sub):2d}): med f_rem={fm:.4f}, med TB/TT={rm:.4f} | rho={rho_d:.4f} (P={p_d:.2e}) | C_g med={cm:.4f} [{clo:.4f},{chi:.4f}]")

    # 5. Inspect genes with apparent "dosage compensation" (TB/TT >= 0.65) — how many are explained by f_rem_TT vs true cis-upregulation?
    print("\n=== 5. DISSECTING APPARENTLY 'COMPENSATED' GENES (TB/TT >= 0.65) ===")
    app_comp = valid[valid["pooled_ratio_TB_TT"] >= 0.65].sort_values("pooled_ratio_TB_TT", ascending=False)
    print(app_comp[["gene_id", "hemi_segment", "n_snps", "tt_ase_dp", "TT_mean_all", "TB_TT_wgs_norm_ratio", "f_rem_TT", "pooled_ratio_TB_TT", "cis_comp_C", "f_rem_TT_flesh", "ratio_flesh", "f_rem_TT_skin", "ratio_skin"]].round(3).to_string(index=False))

    print("\n=== 6. DISSECTING 'SUPER-SENSITIVE' GENES (TB/TT <= 0.38) ===")
    app_low = valid[valid["pooled_ratio_TB_TT"] <= 0.38].sort_values("pooled_ratio_TB_TT")
    print(app_low[["gene_id", "hemi_segment", "n_snps", "tt_ase_dp", "TT_mean_all", "TB_TT_wgs_norm_ratio", "f_rem_TT", "pooled_ratio_TB_TT", "cis_comp_C"]].round(3).to_string(index=False))

    hemi_snps.to_csv(RES / "tempranillo_ase_phased_snps.csv", index=False)
    gene_model.to_csv(RES / "tempranillo_ase_gene_model.csv", index=False)
    summary = {
        "n_phased_hemi_snps": int(len(hemi_snps)),
        "n_phased_hemi_genes_any": int(hemi_snps["gene_id"].nunique()),
        "n_analyzable_genes_dp20": int(len(valid)),
        "diploid_ctrl_tt_ref_bias": ref_bias_tt,
        "diploid_ctrl_tb_ref_bias": ref_bias_tb,
        "tb_rna_purity_median": float(tb_purity.median()),
        "spearman_rho_frem_vs_ratio": float(rho_lin),
        "spearman_p": float(p_rho_lin),
        "pearson_r_linear": float(r_lin),
        "pearson_r_log2": float(r_log),
        "ols_slope_log2": float(slope),
        "rmse_const05": rmse_const05,
        "rmse_frem": rmse_frem,
        "cis_comp_C_median": c_med,
        "cis_comp_C_ci95": [c_lo, c_hi],
        "cis_comp_wilcoxon_p": float(p_c_vs_1),
        "cross_rep_mean_rho": float(np.mean(rep_rhos)),
        "cross_rep_mean_C": float(np.mean(rep_c_meds)),
    }
    (RES / "tempranillo_ase_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nSaved ASE tables & {RES / 'tempranillo_ase_summary.json'}")


if __name__ == "__main__":
    main()
