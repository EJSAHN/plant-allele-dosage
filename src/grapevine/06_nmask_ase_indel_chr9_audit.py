"""Vitis N-masked alignment verification (N-mask vs. standard reference, +/-100 bp INDEL filtering, Chr9 WGS audit).

Rigorous verification checks for The Plant Cell:
  1. Re-normalize CODE4 N-masked 36 Tempranillo counts and confirm dosage invariance vs CODE3.
  2. Audit diploid-control reference-mapping bias across 3 tiers:
       (a) CODE3 Standard Reference
       (b) CODE4 N-Masked Reference (all 1.22M WGS SNPs on chr1/2/5/9 masked)
       (c) CODE4 N-Masked + INDEL-free (excluding SNPs within +-100 bp of 20,003 WGS INDELs)
  3. Re-run the full WGS-anchored Remaining-Allele ASE model on CODE4 N-masked BAMs:
       - Pooled, Cross-Tissue (0 shared libraries), Cross-Replicate 3-fold holdout
       - Split-half reliability & disattenuated true biological R^2
       - REM_IS_REF vs REM_IS_ALT symmetry check (proving reference-bias elimination!)
       - INDEL-free (+-100 bp & +-50 bp) sensitivity & per-SNP-mean vs read-summed sensitivity
       - Phased vs unphased hemizygous gene selection-bias check
       - Selective-compensation test: Minor allele retained (f_rem < 0.40) vs Balanced (0.40-0.60) vs Major retained (>0.60)
       - Within-gene tissue shift test: Delta f_rem^(TT) (Skin - Flesh) vs Delta (TB/TT) (Skin - Flesh)
  4. Forensic audit of chr9 WGS copy number (1,244 genes) + coordinates & RNA ratios of any genes < 0.70.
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
C3_DIR = PROJ / "data" / "ceres_v1.0.2"
C4_DIR = PROJ / "data" / "ceres_code4_nmask_v1.0.0"
RES = PROJ / "results"


def load_exonic_intervals(gtf_gz: Path, target_chroms: set[str]) -> dict[str, list[tuple[int, int, str]]]:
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
            if m:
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


def build_exon_lookup(by_chr):
    out = {}
    for ch, ivs in by_chr.items():
        starts = [x[0] for x in ivs]
        max_len = max((x[1] - x[0] for x in ivs), default=0)
        out[ch] = (ivs, starts, max_len)
    return out


def map_unique_exon_gene(lookup, ch: str, pos: int) -> str | None:
    if ch not in lookup:
        return None
    ivs, starts, max_len = lookup[ch]
    hi = bisect.bisect_right(starts, pos)
    lo = bisect.bisect_left(starts, pos - max_len)
    genes = set()
    for i in range(max(0, lo), hi):
        s, e, gid = ivs[i]
        if s <= pos <= e:
            genes.add(gid)
            if len(genes) > 1:
                return None
    return next(iter(genes)) if len(genes) == 1 else None


def load_indel_intervals(indel_gz: Path) -> dict[str, list[tuple[int, int]]]:
    """Return sorted list of (start, end) 1-based spans for all 20,003 WGS INDELs per chromosome."""
    by_chr: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with gzip.open(indel_gz, "rt", encoding="utf-8") as fh:
        _ = fh.readline()
        for line in fh:
            if not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            ch, pos, ref = p[0], int(p[1]), p[2]
            by_chr[ch].append((pos, pos + len(ref) - 1))
    # Sort and extract sorted starts for fast distance lookup
    out = {}
    for ch, ivs in by_chr.items():
        ivs.sort()
        out[ch] = ([x[0] for x in ivs], [x[1] for x in ivs])
    return out


def min_indel_dist(indel_idx, ch: str, pos: int) -> int:
    if ch not in indel_idx:
        return 10**9
    starts, ends = indel_idx[ch]
    i = bisect.bisect_left(starts, pos)
    best = 10**9
    for j in range(max(0, i - 3), min(len(starts), i + 3)):
        s, e = starts[j], ends[j]
        if s <= pos <= e:
            return 0
        d = min(abs(pos - s), abs(pos - e))
        if d < best:
            best = d
    return best


def bootstrap_median_ci(vals: np.ndarray, n_boot: int = 4000, seed: int = 20261126) -> tuple[float, float, float]:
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


def build_code4_norm_counts(manifest: pd.DataFrame, t_meta: pd.DataFrame) -> pd.DataFrame:
    """Assemble and diploid-normalize the 36 CODE4 N-masked featureCounts files identically to CODE3."""
    accs = t_meta["run_accession"].tolist()
    cols = {}
    gene_ids = None
    for acc in accs:
        p = C4_DIR / "counts" / f"{acc}_counts.txt"
        df = pd.read_csv(p, sep="\t", comment="#", usecols=[0, 6])
        df.columns = ["gene_id", acc]
        if gene_ids is None:
            gene_ids = df["gene_id"].tolist()
        else:
            assert df["gene_id"].tolist() == gene_ids
        cols[acc] = df[acc].to_numpy(dtype=np.float64)
    raw = pd.DataFrame(cols, index=gene_ids)

    # Exact same DESeq2 median-of-ratios size factor on diploid non-chr2/5 protein-coding genes
    dip_genes = manifest[(manifest["biotype"] == "protein_coding") & (~manifest["chr"].isin(["2", "5"]))]["gene_id"]
    sub = raw.loc[raw.index.intersection(dip_genes)].to_numpy()
    pos_mask = np.all(sub > 0, axis=1)
    log_sub = np.log(sub[pos_mask])
    geo_log = log_sub.mean(axis=1, keepdims=True)
    sf = np.exp(np.median(log_sub - geo_log, axis=0))
    norm = raw.div(sf, axis=1)
    norm.index.name = "gene_id"
    norm.to_csv(RES / "counts_diploid_norm_tempranillo36_code4_nmask.tsv.gz", sep="\t")
    return norm


def main() -> None:
    manifest = pd.read_csv((C3_DIR / "pkg_ref" / "vitis_12x_dna_gene_manifest.tsv.gz" if (C3_DIR / "pkg_ref" / "vitis_12x_dna_gene_manifest.tsv.gz").exists() else Path(__file__).resolve().parents[2] / "pipelines" / "scinet_ceres" / "stage1_vitis_standard" / "meta" / "vitis_12x_dna_gene_manifest.tsv.gz"), sep="\t")
    t_meta = pd.read_csv(C4_DIR / "meta" / "tempranillo36_samples.tsv", sep="\t")
    t_meta["geno"] = t_meta["ena_sample_title"].str[:2]
    t_meta["rep"] = t_meta["rep_ena_title"].astype(int)
    t_meta["context"] = t_meta["tissue"] + "_" + t_meta["stage_paper"]

    dosage_c3 = pd.read_csv(RES / "tempranillo_gene_dosage_table.csv")
    norm_c3 = pd.read_csv(RES / "counts_diploid_norm_72samples.tsv.gz", sep="\t", index_col=0)
    norm_c4 = build_code4_norm_counts(manifest, t_meta)

    tt_all = t_meta[t_meta["geno"] == "TT"]["run_accession"].tolist()
    tb_all = t_meta[t_meta["geno"] == "TB"]["run_accession"].tolist()
    tt_flesh = t_meta[(t_meta["geno"] == "TT") & (t_meta["tissue"] == "Flesh")]["run_accession"].tolist()
    tt_skin = t_meta[(t_meta["geno"] == "TT") & (t_meta["tissue"] == "Skin")]["run_accession"].tolist()
    tb_flesh = t_meta[(t_meta["geno"] == "TB") & (t_meta["tissue"] == "Flesh")]["run_accession"].tolist()
    tb_skin = t_meta[(t_meta["geno"] == "TB") & (t_meta["tissue"] == "Skin")]["run_accession"].tolist()
    tt_by_rep = {r: t_meta[(t_meta["geno"] == "TT") & (t_meta["rep"] == r)]["run_accession"].tolist() for r in (1, 2, 3)}
    tb_by_rep = {r: t_meta[(t_meta["geno"] == "TB") & (t_meta["rep"] == r)]["run_accession"].tolist() for r in (1, 2, 3)}

    # 1. Compare CODE4 N-masked expression dosage vs CODE3 Standard expression dosage
    d = dosage_c3[["gene_id", "chr", "start", "end", "biotype", "cn_class", "hemi_segment", "is_myba_region",
                   "TT_wgs_depth", "TB_wgs_depth", "TB_TT_wgs_norm_ratio",
                   "TT_mean_all", "TB_mean_all", "pooled_ratio_TB_TT"]].copy()
    d = d.rename(columns={"TT_mean_all": "TT_mean_c3", "TB_mean_all": "TB_mean_c3", "pooled_ratio_TB_TT": "ratio_c3"})
    d["TT_mean_c4"] = norm_c4[tt_all].mean(axis=1).reindex(d["gene_id"]).to_numpy()
    d["TB_mean_c4"] = norm_c4[tb_all].mean(axis=1).reindex(d["gene_id"]).to_numpy()
    d["ratio_c4"] = np.where(d["TT_mean_c4"] >= 10.0, d["TB_mean_c4"] / d["TT_mean_c4"], np.nan)

    hemi_d = d[(d["cn_class"] == "WGS_confirmed_hemi") & (d["TT_mean_c4"] >= 10.0)].copy()
    ctrl_d = d[(d["cn_class"] == "WGS_confirmed_diploid_ctrl") & (d["TT_mean_c4"] >= 10.0)].copy()
    both_hemi = hemi_d.dropna(subset=["ratio_c3", "ratio_c4"])
    r_c3_c4, _ = stats.pearsonr(both_hemi["ratio_c3"], both_hemi["ratio_c4"])
    rho_c3_c4, _ = stats.spearmanr(both_hemi["ratio_c3"], both_hemi["ratio_c4"])
    hm4, hlo4, hhi4 = bootstrap_median_ci(hemi_d["ratio_c4"].to_numpy())
    cm4, clo4, chi4 = bootstrap_median_ci(ctrl_d["ratio_c4"].to_numpy())
    print("=== 1. EXPRESSION DOSAGE INVARIANCE: CODE3 (Standard) vs CODE4 (N-Masked) ===")
    print(f"  WGS_confirmed_hemi (n={len(hemi_d)}): CODE4 RNA TB/TT med = {hm4:.4f} [{hlo4:.4f}, {hhi4:.4f}] (log2FC={np.log2(hm4):+.4f})")
    print(f"  WGS_confirmed_ctrl (n={len(ctrl_d)}): CODE4 RNA TB/TT med = {cm4:.4f} [{clo4:.4f}, {chi4:.4f}]")
    print(f"  Gene-level concordance CODE3 vs CODE4 (n={len(both_hemi)}): Pearson r = {r_c3_c4:.6f}, Spearman rho = {rho_c3_c4:.6f}, max|diff| = {np.max(np.abs(both_hemi['ratio_c4'] - both_hemi['ratio_c3'])):.4f}")

    # 2. Scan CODE4 N-masked ASE table AND tag exact distance to nearest WGS INDEL
    print("\nLoading Ensembl 12X.52 exonic intervals & 20,003 WGS INDELs...")
    exon_lookup = build_exon_lookup(load_exonic_intervals(C3_DIR / "pkg_ref" / "Vitis_vinifera.12X.52.gtf.gz", {"1", "2", "5"}))
    indel_idx = load_indel_intervals(C4_DIR / "ase_nmask" / "wgs_indels_10regions.tsv.gz")
    cn_map = dosage_c3.set_index("gene_id")["cn_class"].to_dict()
    seg_map = dosage_c3.set_index("gene_id")["hemi_segment"].to_dict()

    def scan_ase_file(ase_gz: Path, tag: str) -> tuple[pd.DataFrame, pd.DataFrame]:
        hemi_rows, ctrl_rows = [], []
        with gzip.open(ase_gz, "rt", encoding="utf-8") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            col_ix = {c: i for i, c in enumerate(hdr)}
            ix_wtt = col_ix["WGS_TT_SRR2895164"]
            ix_wtb = col_ix["WGS_TB_SRR2895165"]
            ix_tt = [col_ix[a] for a in tt_all]
            ix_tb = [col_ix[a] for a in tb_all]
            ix_fl = [col_ix[a] for a in tt_flesh]
            ix_sk = [col_ix[a] for a in tt_skin]
            ix_rep = {r: [col_ix[a] for a in tt_by_rep[r]] for r in (1, 2, 3)}

            def sgrp(p_row, ixs):
                sr = sa = so = 0
                for ix in ixs:
                    r, a, o = parse_ad3(p_row[ix])
                    sr += r; sa += a; so += o
                return sr, sa, so

            for line in fh:
                p = line.rstrip("\n").split("\t")
                tt_gt, tb_gt = p[5], p[6]
                if tt_gt not in ("0/1", "1/0"):
                    continue
                ch, pos = p[0], int(p[1])
                gid = map_unique_exon_gene(exon_lookup, ch, pos)
                if gid is None:
                    continue
                cn = cn_map.get(gid, "other")
                if cn not in ("WGS_confirmed_hemi", "WGS_confirmed_diploid_ctrl"):
                    continue
                qual = float(p[4])
                if qual < 30.0:
                    continue
                wtt_r, wtt_a, wtt_o = parse_ad3(p[ix_wtt])
                wtb_r, wtb_a, wtb_o = parse_ad3(p[ix_wtb])
                wtt_dp, wtb_dp = wtt_r + wtt_a, wtb_r + wtb_a
                if wtt_dp < 12 or wtt_o / max(1, wtt_dp + wtt_o) > 0.02 or not (0.25 <= wtt_a / wtt_dp <= 0.75):
                    continue
                tt_r, tt_a, tt_o = sgrp(p, ix_tt)
                if (tt_r + tt_a) < 5:
                    continue
                tb_r, tb_a, tb_o = sgrp(p, ix_tb)
                idist = min_indel_dist(indel_idx, ch, pos)

                if cn == "WGS_confirmed_diploid_ctrl":
                    if tb_gt in ("0/1", "1/0") and wtb_dp >= 12 and (0.25 <= wtb_a / wtb_dp <= 0.75):
                        ctrl_rows.append({
                            "chrom": ch, "pos": pos, "gene_id": gid, "indel_dist_bp": idist,
                            "wgs_tt_ref": wtt_r, "wgs_tt_alt": wtt_a,
                            "tt_rna_ref": tt_r, "tt_rna_alt": tt_a,
                            "tb_rna_ref": tb_r, "tb_rna_alt": tb_a,
                        })
                    continue

                if wtb_dp < 8 or wtb_o / max(1, wtb_dp + wtb_o) > 0.02:
                    continue
                if tb_gt == "0/0" and wtb_r >= 8 and (wtb_a / wtb_dp) <= 0.02:
                    rem_dir = "REM_IS_REF"
                    tt_rem, tt_lost, tb_rem, tb_lost = tt_r, tt_a, tb_r, tb_a
                elif tb_gt == "1/1" and wtb_a >= 8 and (wtb_r / wtb_dp) <= 0.02:
                    rem_dir = "REM_IS_ALT"
                    tt_rem, tt_lost, tb_rem, tb_lost = tt_a, tt_r, tb_a, tb_r
                else:
                    continue

                fl_r, fl_a, _ = sgrp(p, ix_fl)
                sk_r, sk_a, _ = sgrp(p, ix_sk)
                rads = {r: sgrp(p, ix_rep[r]) for r in (1, 2, 3)}
                if rem_dir == "REM_IS_REF":
                    fl_rem, fl_lost, sk_rem, sk_lost = fl_r, fl_a, sk_r, sk_a
                    r_rem = {r: rads[r][0] for r in (1, 2, 3)}
                    r_lost = {r: rads[r][1] for r in (1, 2, 3)}
                else:
                    fl_rem, fl_lost, sk_rem, sk_lost = fl_a, fl_r, sk_a, sk_r
                    r_rem = {r: rads[r][1] for r in (1, 2, 3)}
                    r_lost = {r: rads[r][0] for r in (1, 2, 3)}

                hemi_rows.append({
                    "chrom": ch, "pos": pos, "ref": p[2], "alt": p[3], "qual": qual,
                    "gene_id": gid, "hemi_segment": seg_map.get(gid, "none"), "rem_dir": rem_dir,
                    "indel_dist_bp": idist,
                    "wgs_tt_ref": wtt_r, "wgs_tt_alt": wtt_a, "wgs_tb_ref": wtb_r, "wgs_tb_alt": wtb_a,
                    "tt_rna_rem": tt_rem, "tt_rna_lost": tt_lost, "tt_rna_other": tt_o,
                    "tb_rna_rem": tb_rem, "tb_rna_lost": tb_lost, "tb_rna_other": tb_o,
                    "tt_flesh_rem": fl_rem, "tt_flesh_lost": fl_lost,
                    "tt_skin_rem": sk_rem, "tt_skin_lost": sk_lost,
                    "tt_rep1_rem": r_rem[1], "tt_rep1_lost": r_lost[1],
                    "tt_rep2_rem": r_rem[2], "tt_rep2_lost": r_lost[2],
                    "tt_rep3_rem": r_rem[3], "tt_rep3_lost": r_lost[3],
                })
        print(f"  [{tag}] phased hemi exonic SNPs={len(hemi_rows):,} ({len(set(r['gene_id'] for r in hemi_rows))} genes) | ctrl het exonic SNPs={len(ctrl_rows):,}")
        return pd.DataFrame(hemi_rows), pd.DataFrame(ctrl_rows)

    c3_hemi, c3_ctrl = scan_ase_file(C3_DIR / "ase_joint" / "wgs_anchored_tempranillo_ase_ad.tsv.gz", "CODE3_STD")
    c4_hemi, c4_ctrl = scan_ase_file(C4_DIR / "ase_nmask" / "wgs_anchored_tempranillo36_nmask_ad.tsv.gz", "CODE4_NMASK")

    # 3. Reference-mapping bias audit across 3 tiers (exonic diploid controls, RNA DP >= 20)
    print("\n=== 2. EXONIC DIPLOID-CONTROL REFERENCE-MAPPING BIAS AUDIT (RNA DP >= 20) ===")
    bias_summary = {}
    for lbl, df_c, min_id in [
        ("CODE3_Standard_Ref (all)", c3_ctrl, -1),
        ("CODE4_Nmask_Ref (all)", c4_ctrl, -1),
        ("CODE4_Nmask_Ref (INDEL-free +-50bp)", c4_ctrl, 51),
        ("CODE4_Nmask_Ref (INDEL-free +-100bp)", c4_ctrl, 101),
    ]:
        sub = df_c[((df_c["tt_rna_ref"] + df_c["tt_rna_alt"]) >= 20) & (df_c["indel_dist_bp"] >= min_id)].copy()
        tt_rf = sub["tt_rna_ref"] / (sub["tt_rna_ref"] + sub["tt_rna_alt"])
        tb_sub = sub[(sub["tb_rna_ref"] + sub["tb_rna_alt"]) >= 20]
        tb_rf = tb_sub["tb_rna_ref"] / (tb_sub["tb_rna_ref"] + tb_sub["tb_rna_alt"])
        m_tt, lo_tt, hi_tt = bootstrap_median_ci(tt_rf.to_numpy())
        m_tb, lo_tb, hi_tb = bootstrap_median_ci(tb_rf.to_numpy())
        print(f"  {lbl:38s} | n={len(sub):4d} | TT REF={m_tt:.4f} [{lo_tt:.4f},{hi_tt:.4f}] | TB REF={m_tb:.4f} [{lo_tb:.4f},{hi_tb:.4f}]")
        bias_summary[lbl] = {"n_tt": int(len(sub)), "tt_ref_med": m_tt, "tt_ref_ci": [lo_tt, hi_tt], "tb_ref_med": m_tb}

    # TB RNA physical deletion purity in CODE4
    c4_tb_hi = c4_hemi[(c4_hemi["tb_rna_rem"] + c4_hemi["tb_rna_lost"]) >= 20].copy()
    c4_pur = c4_tb_hi["tb_rna_rem"] / (c4_tb_hi["tb_rna_rem"] + c4_tb_hi["tb_rna_lost"])
    print(f"  CODE4 Hemizygous TB RNA purity (n={len(c4_tb_hi)} exonic SNPs, DP>=20): median={c4_pur.median():.5f}, mean={c4_pur.mean():.5f}, >=99%={(c4_pur>=0.99).mean()*100:.1f}%")

    # Helper to build full gene-level ASE model from SNP table + chosen norm count matrix
    def build_gene_model(snps: pd.DataFrame, norm_mat: pd.DataFrame, min_indel_dist_bp: int = -1) -> pd.DataFrame:
        s = snps[snps["indel_dist_bp"] >= min_indel_dist_bp].copy()
        # Per-SNP unweighted mean f_rem (for SNPs with TT DP>=10) to test read-sum vs equal-SNP-weight sensitivity
        s["snp_dp"] = s["tt_rna_rem"] + s["tt_rna_lost"]
        s["snp_frem"] = np.where(s["snp_dp"] >= 10, s["tt_rna_rem"] / np.maximum(1, s["snp_dp"]), np.nan)
        agg = s.groupby(["gene_id", "hemi_segment"], as_index=False).agg(
            n_snps=("pos", "count"),
            n_ref_snps=("rem_dir", lambda x: int((x == "REM_IS_REF").sum())),
            n_alt_snps=("rem_dir", lambda x: int((x == "REM_IS_ALT").sum())),
            min_snp_indel_dist=("indel_dist_bp", "min"),
            f_rem_snp_mean=("snp_frem", "mean"),
            tt_rna_rem=("tt_rna_rem", "sum"), tt_rna_lost=("tt_rna_lost", "sum"),
            tb_rna_rem=("tb_rna_rem", "sum"), tb_rna_lost=("tb_rna_lost", "sum"),
            tt_flesh_rem=("tt_flesh_rem", "sum"), tt_flesh_lost=("tt_flesh_lost", "sum"),
            tt_skin_rem=("tt_skin_rem", "sum"), tt_skin_lost=("tt_skin_lost", "sum"),
            tt_rep1_rem=("tt_rep1_rem", "sum"), tt_rep1_lost=("tt_rep1_lost", "sum"),
            tt_rep2_rem=("tt_rep2_rem", "sum"), tt_rep2_lost=("tt_rep2_lost", "sum"),
            tt_rep3_rem=("tt_rep3_rem", "sum"), tt_rep3_lost=("tt_rep3_lost", "sum"),
        )
        ref_agg = s[s["rem_dir"] == "REM_IS_REF"].groupby("gene_id")[["tt_rna_rem", "tt_rna_lost"]].sum().rename(
            columns={"tt_rna_rem": "ref_only_rem", "tt_rna_lost": "ref_only_lost"})
        alt_agg = s[s["rem_dir"] == "REM_IS_ALT"].groupby("gene_id")[["tt_rna_rem", "tt_rna_lost"]].sum().rename(
            columns={"tt_rna_rem": "alt_only_rem", "tt_rna_lost": "alt_only_lost"})
        agg = agg.merge(ref_agg, on="gene_id", how="left").merge(alt_agg, on="gene_id", how="left")

        gm = agg.merge(
            dosage_c3[["gene_id", "chr", "start", "end", "is_myba_region", "TT_wgs_depth", "TB_wgs_depth", "TB_TT_wgs_norm_ratio"]],
            on="gene_id", how="left",
        )
        gm["TT_mean_all"] = norm_mat[tt_all].mean(axis=1).reindex(gm["gene_id"]).to_numpy()
        gm["TB_mean_all"] = norm_mat[tb_all].mean(axis=1).reindex(gm["gene_id"]).to_numpy()
        gm["pooled_ratio_TB_TT"] = np.where(gm["TT_mean_all"] >= 10.0, gm["TB_mean_all"] / gm["TT_mean_all"], np.nan)
        gm["TT_flesh_expr"] = norm_mat[tt_flesh].mean(axis=1).reindex(gm["gene_id"]).to_numpy()
        gm["TB_flesh_expr"] = norm_mat[tb_flesh].mean(axis=1).reindex(gm["gene_id"]).to_numpy()
        gm["TT_skin_expr"] = norm_mat[tt_skin].mean(axis=1).reindex(gm["gene_id"]).to_numpy()
        gm["TB_skin_expr"] = norm_mat[tb_skin].mean(axis=1).reindex(gm["gene_id"]).to_numpy()
        gm["ratio_flesh"] = np.where(gm["TT_flesh_expr"] >= 10.0, gm["TB_flesh_expr"] / gm["TT_flesh_expr"], np.nan)
        gm["ratio_skin"] = np.where(gm["TT_skin_expr"] >= 10.0, gm["TB_skin_expr"] / gm["TT_skin_expr"], np.nan)
        for r in (1, 2, 3):
            gm[f"TT_rep{r}_expr"] = norm_mat[tt_by_rep[r]].mean(axis=1).reindex(gm["gene_id"]).to_numpy()
            gm[f"TB_rep{r}_expr"] = norm_mat[tb_by_rep[r]].mean(axis=1).reindex(gm["gene_id"]).to_numpy()
            gm[f"ratio_TB_vs_TTrep{r}"] = np.where(gm[f"TT_rep{r}_expr"] >= 10.0, gm["TB_mean_all"] / gm[f"TT_rep{r}_expr"], np.nan)

        gm["tt_ase_dp"] = gm["tt_rna_rem"] + gm["tt_rna_lost"]
        gm["f_rem_TT"] = gm["tt_rna_rem"] / np.maximum(1, gm["tt_ase_dp"])
        gm["f_rem_TT_flesh"] = np.where((gm["tt_flesh_rem"] + gm["tt_flesh_lost"]) >= 20,
                                        gm["tt_flesh_rem"] / np.maximum(1, gm["tt_flesh_rem"] + gm["tt_flesh_lost"]), np.nan)
        gm["f_rem_TT_skin"] = np.where((gm["tt_skin_rem"] + gm["tt_skin_lost"]) >= 20,
                                       gm["tt_skin_rem"] / np.maximum(1, gm["tt_skin_rem"] + gm["tt_skin_lost"]), np.nan)
        gm["cis_comp_C"] = np.where((gm["f_rem_TT"] > 0.02) & gm["pooled_ratio_TB_TT"].notna(),
                                    gm["pooled_ratio_TB_TT"] / gm["f_rem_TT"], np.nan)
        gm["log2_cis_comp"] = np.where(gm["cis_comp_C"] > 0, np.log2(gm["cis_comp_C"]), np.nan)
        # Binomial test of pre-deletion allelic imbalance in TT (vs 0.50)
        pvals = []
        for rem, dp in zip(gm["tt_rna_rem"], gm["tt_ase_dp"]):
            pvals.append(float(stats.binomtest(int(rem), int(dp), 0.5).pvalue) if dp > 0 else np.nan)
        gm["tt_ase_binom_p"] = pvals
        return gm

    gm_c3 = build_gene_model(c3_hemi, norm_c3, -1)
    gm_c4 = build_gene_model(c4_hemi, norm_c4, -1)
    gm_c4_i100 = build_gene_model(c4_hemi, norm_c4, 101)
    gm_c4_i50 = build_gene_model(c4_hemi, norm_c4, 51)

    # 4. Head-to-head comparison table across CODE3, CODE4 N-mask, CODE4 + INDEL-free (+-50 / +-100bp)
    print("\n=== 3. HEAD-TO-HEAD REMAINING-ALLELE MODEL: CODE3 vs CODE4 N-MASK vs INDEL-FREE ===")
    suite = {}
    for lbl, gm in [
        ("CODE3_Standard_Ref", gm_c3),
        ("CODE4_Nmask_All", gm_c4),
        ("CODE4_Nmask_INDELfree_50bp", gm_c4_i50),
        ("CODE4_Nmask_INDELfree_100bp", gm_c4_i100),
    ]:
        v = gm[(gm["TT_mean_all"] >= 10.0) & (gm["tt_ase_dp"] >= 20)].dropna(subset=["pooled_ratio_TB_TT", "f_rem_TT"]).copy()
        vp = v[(v["f_rem_TT"] > 0.02) & (v["pooled_ratio_TB_TT"] > 0.02)].copy()
        v_no = v[v["gene_id"] != "VIT_05s0136g00260"].copy()
        rho_all, p_rho = stats.spearmanr(v["f_rem_TT"], v["pooled_ratio_TB_TT"])
        r_all, p_r = stats.pearsonr(v["f_rem_TT"], v["pooled_ratio_TB_TT"])
        r_no, _ = stats.pearsonr(v_no["f_rem_TT"], v_no["pooled_ratio_TB_TT"])
        rho_no, _ = stats.spearmanr(v_no["f_rem_TT"], v_no["pooled_ratio_TB_TT"])
        rmse05 = float(np.sqrt(np.mean((v["pooled_ratio_TB_TT"] - 0.50) ** 2)))
        rmsef = float(np.sqrt(np.mean((v["pooled_ratio_TB_TT"] - v["f_rem_TT"]) ** 2)))
        mae05 = float(np.mean(np.abs(v["pooled_ratio_TB_TT"] - 0.50)))
        maef = float(np.mean(np.abs(v["pooled_ratio_TB_TT"] - v["f_rem_TT"])))
        cm, clo, chi = bootstrap_median_ci(vp["cis_comp_C"].to_numpy())
        p_w = float(stats.wilcoxon(vp["cis_comp_C"] - 1.0).pvalue)

        # REM_IS_REF vs REM_IS_ALT symmetry
        sub_r = gm[(gm["TT_mean_all"] >= 10.0) & ((gm["ref_only_rem"].fillna(0) + gm["ref_only_lost"].fillna(0)) >= 20)].copy()
        sub_r["f"] = sub_r["ref_only_rem"] / (sub_r["ref_only_rem"] + sub_r["ref_only_lost"])
        sub_r["c"] = np.where(sub_r["f"] > 0.02, sub_r["pooled_ratio_TB_TT"] / sub_r["f"], np.nan)
        cr_m, cr_lo, cr_hi = bootstrap_median_ci(sub_r["c"].dropna().to_numpy())

        sub_a = gm[(gm["TT_mean_all"] >= 10.0) & ((gm["alt_only_rem"].fillna(0) + gm["alt_only_lost"].fillna(0)) >= 20)].copy()
        sub_a["f"] = sub_a["alt_only_rem"] / (sub_a["alt_only_rem"] + sub_a["alt_only_lost"])
        sub_a["c"] = np.where(sub_a["f"] > 0.02, sub_a["pooled_ratio_TB_TT"] / sub_a["f"], np.nan)
        ca_m, ca_lo, ca_hi = bootstrap_median_ci(sub_a["c"].dropna().to_numpy())

        # Cross-tissue zero-overlap
        fl2sk = gm.dropna(subset=["f_rem_TT_flesh", "ratio_skin"])
        sk2fl = gm.dropna(subset=["f_rem_TT_skin", "ratio_flesh"])
        rho_f2s, p_f2s = stats.spearmanr(fl2sk["f_rem_TT_flesh"], fl2sk["ratio_skin"])
        r_f2s, _ = stats.pearsonr(fl2sk["f_rem_TT_flesh"], fl2sk["ratio_skin"])
        rho_s2f, p_s2f = stats.spearmanr(sk2fl["f_rem_TT_skin"], sk2fl["ratio_flesh"])
        r_s2f, _ = stats.pearsonr(sk2fl["f_rem_TT_skin"], sk2fl["ratio_flesh"])
        cf2s_m, _, _ = bootstrap_median_ci((fl2sk["ratio_skin"] / fl2sk["f_rem_TT_flesh"]).replace([np.inf, -np.inf], np.nan).dropna().to_numpy())
        cs2f_m, _, _ = bootstrap_median_ci((sk2fl["ratio_flesh"] / sk2fl["f_rem_TT_skin"]).replace([np.inf, -np.inf], np.nan).dropna().to_numpy())

        # Split-half reliability & disattenuation (excluding trans-target VIT_05s0136g00260 AND including all)
        ct_both = gm.dropna(subset=["f_rem_TT_flesh", "f_rem_TT_skin", "ratio_flesh", "ratio_skin"]).copy()
        ct_no = ct_both[ct_both["gene_id"] != "VIT_05s0136g00260"].copy()
        r_xx_all = stats.pearsonr(ct_both["f_rem_TT_flesh"], ct_both["f_rem_TT_skin"])[0]
        r_yy_all = stats.pearsonr(ct_both["ratio_flesh"], ct_both["ratio_skin"])[0]
        r_xy_all = 0.5 * (stats.pearsonr(ct_both["f_rem_TT_flesh"], ct_both["ratio_skin"])[0] + stats.pearsonr(ct_both["f_rem_TT_skin"], ct_both["ratio_flesh"])[0])
        r_dis_all = r_xy_all / np.sqrt(max(1e-9, r_xx_all * r_yy_all))

        r_xx_no = stats.pearsonr(ct_no["f_rem_TT_flesh"], ct_no["f_rem_TT_skin"])[0]
        r_yy_no = stats.pearsonr(ct_no["ratio_flesh"], ct_no["ratio_skin"])[0]
        r_xy_no = 0.5 * (stats.pearsonr(ct_no["f_rem_TT_flesh"], ct_no["ratio_skin"])[0] + stats.pearsonr(ct_no["f_rem_TT_skin"], ct_no["ratio_flesh"])[0])
        r_dis_no = r_xy_no / np.sqrt(max(1e-9, r_xx_no * r_yy_no))

        print(f"\n  [{lbl}] (n={len(v)} genes; excl trans-target n={len(v_no)})")
        print(f"    Pooled all:  rho={rho_all:.4f} (P={p_rho:.2e}), r={r_all:.4f} (R^2={r_all**2:.3f}) | excl trans-target: rho={rho_no:.4f}, r={r_no:.4f} (R^2={r_no**2:.3f})")
        print(f"    Error vs 0.5: RMSE {rmse05:.4f}->{rmsef:.4f} ({100*(rmsef-rmse05)/rmse05:+.1f}%) | MAE {mae05:.4f}->{maef:.4f} ({100*(maef-mae05)/mae05:+.1f}%)")
        print(f"    Cis-comp C_g: med={cm:.4f} [{clo:.4f}, {chi:.4f}] (Wilcoxon vs 1.0 P={p_w:.3e})")
        print(f"    REF/ALT sym:  REM_IS_REF C_g={cr_m:.4f} [{cr_lo:.4f},{cr_hi:.4f}] (n={len(sub_r)}) | REM_IS_ALT C_g={ca_m:.4f} [{ca_lo:.4f},{ca_hi:.4f}] (n={len(sub_a)}) | gap={abs(ca_m-cr_m):.4f}")
        print(f"    Cross-tissue: Fl->Sk rho={rho_f2s:.4f} r={r_f2s:.4f} C_g={cf2s_m:.4f} (n={len(fl2sk)}) | Sk->Fl rho={rho_s2f:.4f} r={r_s2f:.4f} C_g={cs2f_m:.4f} (n={len(sk2fl)})")
        print(f"    Disattenuated: all(n={len(ct_both)}) r_dis={r_dis_all:.4f} (R^2_bio={r_dis_all**2:.3f}) | excl trans(n={len(ct_no)}) r_dis={r_dis_no:.4f} (R^2_bio={r_dis_no**2:.3f})")
        suite[lbl] = {
            "n_genes": int(len(v)), "rho": float(rho_all), "p_rho": float(p_rho), "r": float(r_all), "r2": float(r_all**2),
            "r_excl_trans": float(r_no), "r2_excl_trans": float(r_no**2),
            "rmse_05": rmse05, "rmse_frem": rmsef, "mae_05": mae05, "mae_frem": maef,
            "C_med": cm, "C_ci95": [clo, chi], "C_wilcoxon_p": p_w,
            "C_ref_only": cr_m, "n_ref_only": int(len(sub_r)),
            "C_alt_only": ca_m, "n_alt_only": int(len(sub_a)),
            "ref_alt_gap": float(abs(ca_m - cr_m)),
            "f2s_rho": float(rho_f2s), "f2s_r": float(r_f2s), "f2s_C": cf2s_m, "n_f2s": int(len(fl2sk)),
            "s2f_rho": float(rho_s2f), "s2f_r": float(r_s2f), "s2f_C": cs2f_m, "n_s2f": int(len(sk2fl)),
            "r_disatt_all": float(r_dis_all), "r_disatt_excl_trans": float(r_dis_no),
        }

    # 5. Deep biological & referee-proofing tests on PRIMARY CODE4 N-masked model
    v4 = gm_c4[(gm_c4["TT_mean_all"] >= 10.0) & (gm_c4["tt_ase_dp"] >= 20)].dropna(subset=["pooled_ratio_TB_TT", "f_rem_TT"]).copy()
    v4p = v4[(v4["f_rem_TT"] > 0.02) & (v4["pooled_ratio_TB_TT"] > 0.02)].copy()

    print("\n=== 4. DEEP BIOLOGICAL & REFEREE-PROOFING TESTS (CODE4 N-MASKED PRIMARY) ===")
    # 4A. Equal-SNP-weighted f_rem vs read-summed f_rem
    v4_eq = v4.dropna(subset=["f_rem_snp_mean"])
    rho_eq, p_eq = stats.spearmanr(v4_eq["f_rem_snp_mean"], v4_eq["pooled_ratio_TB_TT"])
    r_eq, _ = stats.pearsonr(v4_eq["f_rem_snp_mean"], v4_eq["pooled_ratio_TB_TT"])
    c_eq_m, c_eq_lo, c_eq_hi = bootstrap_median_ci((v4_eq["pooled_ratio_TB_TT"] / v4_eq["f_rem_snp_mean"]).replace([np.inf, -np.inf], np.nan).dropna().to_numpy())
    print(f"  4A. Equal-SNP-weight f_rem (n={len(v4_eq)}): rho={rho_eq:.4f} (P={p_eq:.2e}), r={r_eq:.4f} | C_g={c_eq_m:.4f} [{c_eq_lo:.4f},{c_eq_hi:.4f}]")

    # 4B. Cross-replicate 3-fold rotation on CODE4 N-masked
    rep_rhos, rep_cs = [], []
    for k in (1, 2, 3):
        others = [r for r in (1, 2, 3) if r != k]
        rem_o = gm_c4[f"tt_rep{others[0]}_rem"] + gm_c4[f"tt_rep{others[1]}_rem"]
        lost_o = gm_c4[f"tt_rep{others[0]}_lost"] + gm_c4[f"tt_rep{others[1]}_lost"]
        dp_o = rem_o + lost_o
        f_o = np.where(dp_o >= 20, rem_o / np.maximum(1, dp_o), np.nan)
        y_k = gm_c4[f"ratio_TB_vs_TTrep{k}"].to_numpy()
        ok = np.isfinite(f_o) & np.isfinite(y_k) & (f_o > 0.02)
        rk, pk = stats.spearmanr(f_o[ok], y_k[ok])
        ck = float(np.median(y_k[ok] / f_o[ok]))
        rep_rhos.append(rk); rep_cs.append(ck)
        print(f"  4B. Cross-Rep holdout rep{k} (n={int(ok.sum())}): rho={rk:.4f} (P={pk:.2e}) | C_g={ck:.4f}")

    # 4C. Depth-cutoff sensitivity on CODE4 N-masked
    print("  4C. ASE Depth-cutoff sensitivity (CODE4 N-masked):")
    for cut in (10, 20, 50, 100, 200):
        sub = gm_c4[(gm_c4["TT_mean_all"] >= 10.0) & (gm_c4["tt_ase_dp"] >= cut)].dropna(subset=["pooled_ratio_TB_TT", "f_rem_TT"])
        subp = sub[(sub["f_rem_TT"] > 0.02) & (sub["pooled_ratio_TB_TT"] > 0.02)]
        rh, ph = stats.spearmanr(sub["f_rem_TT"], sub["pooled_ratio_TB_TT"])
        rs, _ = stats.pearsonr(sub["f_rem_TT"], sub["pooled_ratio_TB_TT"])
        cm, clo, chi = bootstrap_median_ci(subp["cis_comp_C"].to_numpy())
        print(f"      ASE_DP >= {cut:3d}: n={len(sub):2d} | rho={rh:.4f} (P={ph:.2e}), r={rs:.4f} | C_g={cm:.4f} [{clo:.4f},{chi:.4f}]")

    # 4D. Selective compensation test: When MINOR allele is retained (f_rem < 0.40) vs Balanced (0.40-0.60) vs MAJOR retained (>0.60)
    print("  4D. Selective Cis-Compensation Test by Retained-Allele Dominance Bin (excl trans-target VIT_05s0136g00260):")
    v4_sel = v4p[v4p["gene_id"] != "VIT_05s0136g00260"].copy()
    v4_sel["f_bin"] = pd.cut(v4_sel["f_rem_TT"], bins=[0.0, 0.40, 0.60, 1.01], labels=["Minor_retained (<0.40)", "Balanced (0.40-0.60)", "Major_retained (>0.60)"])
    for b, grp in v4_sel.groupby("f_bin", observed=True):
        cm, clo, chi = bootstrap_median_ci(grp["cis_comp_C"].to_numpy())
        pw = float(stats.wilcoxon(grp["cis_comp_C"] - 1.0).pvalue) if len(grp) >= 5 else np.nan
        print(f"      {str(b):24s} (n={len(grp):2d}) | med f_rem={grp['f_rem_TT'].median():.3f} | med TB/TT={grp['pooled_ratio_TB_TT'].median():.3f} | C_g={cm:.4f} [{clo:.4f},{chi:.4f}] (P vs 1.0={pw:.3e})")
    rho_fc, p_fc = stats.spearmanr(v4_sel["f_rem_TT"], v4_sel["cis_comp_C"])
    print(f"      Continuous corr(f_rem_TT, C_g): Spearman rho={rho_fc:.4f} (P={p_fc:.3e})")

    # 4E. Chr2 vs Chr5 C_g & Expression-level correlation with C_g
    for ch in ("2", "5"):
        sub = v4_sel[v4_sel["chr"].astype(str) == ch]
        cm, clo, chi = bootstrap_median_ci(sub["cis_comp_C"].to_numpy())
        print(f"  4E. Chr{ch} (n={len(sub):2d}): med C_g={cm:.4f} [{clo:.4f},{chi:.4f}]")
    u_ch = stats.mannwhitneyu(v4_sel[v4_sel["chr"].astype(str) == "2"]["cis_comp_C"], v4_sel[v4_sel["chr"].astype(str) == "5"]["cis_comp_C"]).pvalue
    rho_ec, p_ec = stats.spearmanr(v4_sel["TT_mean_all"], v4_sel["cis_comp_C"])
    print(f"      Chr2 vs Chr5 Mann-Whitney P={u_ch:.3e} | corr(TT_expr, C_g) rho={rho_ec:.4f} (P={p_ec:.3e})")

    # 4F. Within-Gene Tissue Shift Test: Does Delta_f_rem (Skin - Flesh) predict Delta_(TB/TT) (Skin - Flesh)?
    ct4 = gm_c4.dropna(subset=["f_rem_TT_flesh", "f_rem_TT_skin", "ratio_flesh", "ratio_skin"]).copy()
    ct4_no = ct4[ct4["gene_id"] != "VIT_05s0136g00260"].copy()
    ct4_no["d_frem"] = ct4_no["f_rem_TT_skin"] - ct4_no["f_rem_TT_flesh"]
    ct4_no["d_ratio"] = ct4_no["ratio_skin"] - ct4_no["ratio_flesh"]
    rho_dt, p_dt = stats.spearmanr(ct4_no["d_frem"], ct4_no["d_ratio"])
    r_dt, pr_dt = stats.pearsonr(ct4_no["d_frem"], ct4_no["d_ratio"])
    print(f"  4F. Within-Gene Tissue Shift (Skin - Flesh, n={len(ct4_no)}): corr(Delta f_rem, Delta TB/TT) Spearman rho={rho_dt:.4f} (P={p_dt:.3e}), Pearson r={r_dt:.4f} (P={pr_dt:.3e})")
    # Show top tissue-divergent ASE genes
    top_dt = ct4_no.reindex(ct4_no["d_frem"].abs().sort_values(ascending=False).index).head(6)
    print("      Top 6 tissue-divergent ASE genes:")
    print(top_dt[["gene_id", "hemi_segment", "f_rem_TT_flesh", "ratio_flesh", "f_rem_TT_skin", "ratio_skin", "d_frem", "d_ratio"]].round(3).to_string(index=False))

    # 4G. Phased vs Unphased Hemizygous Genes Selection-Bias Audit
    phased_ids = set(v4["gene_id"])
    ph = hemi_d[hemi_d["gene_id"].isin(phased_ids)]["ratio_c4"].dropna().to_numpy()
    unph = hemi_d[~hemi_d["gene_id"].isin(phased_ids)]["ratio_c4"].dropna().to_numpy()
    pm, plo, phi = bootstrap_median_ci(ph)
    um, ulo, uhi = bootstrap_median_ci(unph)
    p_pu = stats.mannwhitneyu(ph, unph).pvalue
    p_var = stats.levene(ph, unph).pvalue
    print(f"  4G. Phased (n={len(ph)}) vs Unphased (n={len(unph)}) Hemizygous Genes:")
    print(f"      Phased   med={pm:.4f} [{plo:.4f},{phi:.4f}] SD={np.std(ph):.4f} IQR={np.percentile(ph,75)-np.percentile(ph,25):.4f}")
    print(f"      Unphased med={um:.4f} [{ulo:.4f},{uhi:.4f}] SD={np.std(unph):.4f} IQR={np.percentile(unph,75)-np.percentile(unph,25):.4f}")
    print(f"      Mann-Whitney P={p_pu:.3e} | Levene variance P={p_var:.3e}")

    # 4H. Pre-deletion TT allelic imbalance prevalence (FDR < 0.upstream & |f_rem - 0.5| >= 0.10)
    from scipy.stats import false_discovery_control
    v4["tt_ase_fdr"] = false_discovery_control(v4["tt_ase_binom_p"].to_numpy())
    n_sig_ase = int(((v4["tt_ase_fdr"] < 0.05) & ((v4["f_rem_TT"] - 0.5).abs() >= 0.10)).sum())
    print(f"  4H. Pre-deletion TT cis-ASE prevalence: {n_sig_ase}/{len(v4)} ({100*n_sig_ase/len(v4):.1f}%) hemizygous genes have FDR<0.05 & |f_rem-0.5|>=0.10")

    # 4I. Inspect ALL genes with apparent dosage compensation (TB/TT >= 0.60) OR C_g extremes (<0.75 or >1.20) in CODE4
    print("\n=== 5. ALL APPARENTLY COMPENSATED (TB/TT>=0.60) OR C_g EXTREME (<0.75 or >1.20) GENES (CODE4 N-MASKED) ===")
    interesting = v4[(v4["pooled_ratio_TB_TT"] >= 0.60) | (v4["cis_comp_C"] < 0.75) | (v4["cis_comp_C"] > 1.20)].sort_values("pooled_ratio_TB_TT", ascending=False)
    print(interesting[["gene_id", "hemi_segment", "n_snps", "n_ref_snps", "n_alt_snps", "tt_ase_dp", "TT_mean_all", "f_rem_TT", "pooled_ratio_TB_TT", "cis_comp_C", "min_snp_indel_dist"]].round(3).to_string(index=False))

    # 6. Forensic Audit of chr9 WGS Copy Number (1,244 valid genes + 15 genes < 0.70)
    print("\n=== 6. CHR9 WGS COPY-NUMBER FORENSIC AUDIT ===")
    chr9 = pd.read_csv(C4_DIR / "ase_nmask" / "wgs_tt_tb_chr9_depth.tsv", sep="\t")
    chr9_v = chr9[chr9["TT_wgs_depth"] >= 5.0].copy()
    chr9_v["bin_2mb"] = (chr9_v["start"] // 2_000_000) * 2
    # Merge RNA TB/TT ratio from CODE4
    chr9_v = chr9_v.merge(d[["gene_id", "TT_mean_c4", "ratio_c4"]], on="gene_id", how="left")
    print("  2-Mb binned chr9 WGS depth profile:")
    for b, grp in chr9_v.groupby("bin_2mb"):
        n_low = int((grp["TB_TT_wgs_norm_ratio"] < 0.70).sum())
        rna_med = float(grp["ratio_c4"].median()) if grp["ratio_c4"].notna().any() else np.nan
        print(f"    chr9:{b:2d}-{b+2:2d} Mb | n_genes={len(grp):3d} | WGS_med={grp['TB_TT_wgs_norm_ratio'].median():.4f} | n_WGS<0.70={n_low:2d} | RNA_med={rna_med:.4f}")
    low9 = chr9_v[chr9_v["TB_TT_wgs_norm_ratio"] < 0.70].sort_values("start")
    print(f"\n  Inspecting all {len(low9)} chr9 genes with WGS TB/TT < 0.70:")
    print(low9[["gene_id", "start", "end", "span_bp", "TT_wgs_depth", "TB_wgs_depth", "TB_TT_wgs_norm_ratio", "TT_mean_c4", "ratio_c4"]].round(3).to_string(index=False))

    # Save master outputs
    c4_hemi.to_csv(RES / "tempranillo_code4_nmask_phased_snps.csv", index=False)
    gm_c4.to_csv(RES / "tempranillo_code4_nmask_ase_gene_model.csv", index=False)
    gm_c4_i100.to_csv(RES / "tempranillo_code4_nmask_indelfree100_gene_model.csv", index=False)
    chr9_v.to_csv(RES / "chr9_wgs_and_rna_audit.csv", index=False)

    out_json = {
        "code3_vs_code4_hemi_ratio_pearson_r": float(r_c3_c4),
        "code3_vs_code4_hemi_ratio_spearman_rho": float(rho_c3_c4),
        "code4_hemi_n": int(len(hemi_d)),
        "code4_hemi_ratio_med": hm4, "code4_hemi_ratio_ci95": [hlo4, hhi4],
        "code4_ctrl_n": int(len(ctrl_d)),
        "code4_ctrl_ratio_med": cm4, "code4_ctrl_ratio_ci95": [clo4, chi4],
        "bias_audit": bias_summary,
        "code4_tb_rna_purity_median": float(c4_pur.median()),
        "models_comparison": suite,
        "code4_cross_rep_rhos": [float(x) for x in rep_rhos],
        "code4_cross_rep_Cs": [float(x) for x in rep_cs],
        "code4_equal_snp_weight": {"n": int(len(v4_eq)), "rho": float(rho_eq), "r": float(r_eq), "C_med": c_eq_m, "C_ci95": [c_eq_lo, c_eq_hi]},
        "code4_within_gene_tissue_shift": {"n": int(len(ct4_no)), "rho": float(rho_dt), "p_rho": float(p_dt), "r": float(r_dt), "p_r": float(pr_dt)},
        "code4_phased_vs_unphased": {"n_phased": int(len(ph)), "med_phased": pm, "n_unphased": int(len(unph)), "med_unphased": um, "mw_p": float(p_pu), "levene_p": float(p_var)},
        "code4_tt_cis_ase_sig_count": n_sig_ase,
        "chr9_wgs_n_valid": int(len(chr9_v)),
        "chr9_wgs_median": float(chr9_v["TB_TT_wgs_norm_ratio"].median()),
        "chr9_wgs_n_lt_070": int(len(low9)),
    }
    (RES / "code4_nmask_verification_summary.json").write_text(json.dumps(out_json, indent=2), encoding="utf-8")
    print(f"\nSaved all CODE4 verification tables & {RES / 'code4_nmask_verification_summary.json'}")


if __name__ == "__main__":
    main()
