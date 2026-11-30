"""Vitis biological dissection: diploid Garnacha Chr5 trans screen, cis-heterozygosity variance test,
VIT_02s0033g00870 CODE3-vs-CODE4 Forensics, and Ensembl Plants / UniProt Annotation of All 126 Hemizygous Genes.
"""
from __future__ import annotations

import gzip
import json
import re
import urllib.request
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

PROJ = Path(os.environ.get("PLANT_ALLELE_DOSAGE_DIR", str(Path(__file__).resolve().parents[2])))
C3_DIR = PROJ / "data" / "ceres_v1.0.2"
C4_DIR = PROJ / "data" / "ceres_code4_nmask_v1.0.0"
RES = PROJ / "results"


def fetch_ensembl_plants_annotations(gene_ids: list[str]) -> dict[str, dict]:
    """Batch-POST Ensembl Plants REST lookup/id for curated Vitis vinifera descriptions."""
    out: dict[str, dict] = {}
    urls = ["https://rest.ensembl.org/lookup/id?expand=0", "https://rest.ensemblgenomes.org/lookup/id?expand=0"]
    for i in range(0, len(gene_ids), 50):
        chunk = gene_ids[i:i + 50]
        payload = json.dumps({"ids": chunk}).encode("utf-8")
        for url in urls:
            req = urllib.request.Request(
                url, data=payload,
                headers={"Content-Type": "application/json", "Accept": "application/json"},
                method="POST",
            )
            try:
                with urllib.request.urlopen(req, timeout=25) as resp:
                    data = json.loads(resp.read().decode("utf-8"))
                hits = 0
                for gid, rec in data.items():
                    if isinstance(rec, dict) and rec.get("id"):
                        out[gid] = {
                            "display_name": rec.get("display_name", ""),
                            "description": rec.get("description", ""),
                            "biotype": rec.get("biotype", ""),
                        }
                        hits += 1
                if hits > 0:
                    break
            except Exception as e:
                print(f"[WARN] {url} batch {i} failed: {e}")
    return out


def main() -> None:
    dosage = pd.read_csv(RES / "tempranillo_gene_dosage_table.csv")
    gm4 = pd.read_csv(RES / "tempranillo_code4_nmask_ase_gene_model.csv")
    gm3 = pd.read_csv(RES / "tempranillo_ase_gene_model.csv")
    norm72 = pd.read_csv(RES / "counts_diploid_norm_72samples.tsv.gz", sep="\t", index_col=0)
    norm_c4 = pd.read_csv(RES / "counts_diploid_norm_tempranillo36_code4_nmask.tsv.gz", sep="\t", index_col=0)
    garn_meta = pd.read_csv(RES / "garnacha_36samples_resolved_table.csv")
    t_meta = pd.read_csv(C4_DIR / "meta" / "tempranillo36_samples.tsv", sep="\t")
    t_meta["geno"] = t_meta["ena_sample_title"].str[:2]
    t_meta["context"] = t_meta["tissue"] + "_" + t_meta["stage_paper"]

    # 1. Compute Garnacha GB/GT on CLEAN samples (excluding tissue-swapped ERR11156403 and stage-mislabeled ERR11156391)
    # Check columns in garn_meta
    print("Garnacha meta columns:", list(garn_meta.columns))
    gt_clean = garn_meta[(garn_meta["geno_empirical_chr2"] == "GT") & (~garn_meta["run_accession"].isin(["ERR11156391", "ERR11156403"]))]["run_accession"].tolist()
    gb_clean = garn_meta[(garn_meta["geno_empirical_chr2"] == "GB") & (~garn_meta["run_accession"].isin(["ERR11156391", "ERR11156403"]))]["run_accession"].tolist()
    print(f"Garnacha clean samples: GT={len(gt_clean)}, GB={len(gb_clean)}")

    gt_mean = norm72[gt_clean].mean(axis=1)
    gb_mean = norm72[gb_clean].mean(axis=1)
    garn_ratio = pd.Series(np.where(gt_mean >= 10.0, gb_mean / gt_mean, np.nan), index=norm72.index, name="garn_GB_GT_clean")

    # Also Skin Veraison/Post-Veraison in Garnacha (anthocyanin-active contexts)
    gt_sk_vpm = garn_meta[(garn_meta["geno_empirical_chr2"] == "GT") & (garn_meta["tissue"] == "Skin") & (garn_meta["stage_resolved"].isin(["V", "PM"]))]["run_accession"].tolist()
    gb_sk_vpm = garn_meta[(garn_meta["geno_empirical_chr2"] == "GB") & (garn_meta["tissue"] == "Skin") & (garn_meta["stage_resolved"].isin(["V", "PM"]))]["run_accession"].tolist()
    garn_sk_vpm = pd.Series(
        np.where(norm72[gt_sk_vpm].mean(axis=1) >= 10.0, norm72[gb_sk_vpm].mean(axis=1) / norm72[gt_sk_vpm].mean(axis=1), np.nan),
        index=norm72.index, name="garn_skin_VPM_GB_GT",
    )

    # 2. Check chr5 C_g residuals vs Garnacha diploid chr5 GB/GT (Direct Quantitative Trans-Effect Test)
    v4 = gm4[(gm4["TT_mean_all"] >= 10.0) & (gm4["tt_ase_dp"] >= 20)].dropna(subset=["pooled_ratio_TB_TT", "f_rem_TT"]).copy()
    v4["garn_GB_GT_clean"] = garn_ratio.reindex(v4["gene_id"]).to_numpy()
    v4["garn_skin_VPM_GB_GT"] = garn_sk_vpm.reindex(v4["gene_id"]).to_numpy()

    chr5_v4 = v4[(v4["chr"].astype(str) == "5") & v4["cis_comp_C"].notna() & v4["garn_GB_GT_clean"].notna()].copy()
    chr5_v4_no = chr5_v4[chr5_v4["gene_id"] != "VIT_05s0136g00260"].copy()
    r_tr_all, p_tr_all = stats.pearsonr(np.log2(chr5_v4["cis_comp_C"]), np.log2(chr5_v4["garn_GB_GT_clean"]))
    rho_tr_all, pr_tr_all = stats.spearmanr(chr5_v4["cis_comp_C"], chr5_v4["garn_GB_GT_clean"])
    r_tr_no, p_tr_no = stats.pearsonr(np.log2(chr5_v4_no["cis_comp_C"]), np.log2(chr5_v4_no["garn_GB_GT_clean"]))
    rho_tr_no, pr_tr_no = stats.spearmanr(chr5_v4_no["cis_comp_C"], chr5_v4_no["garn_GB_GT_clean"])

    print("\n=== 1. DIRECT TRANS-EFFECT TEST: TEMPRANILLO CHR5 C_g vs GARNACHA DIPLOID CHR5 GB/GT ===")
    print(f"  All chr5 phased genes (n={len(chr5_v4)}):    log2 Pearson r={r_tr_all:.4f} (P={p_tr_all:.3e}) | Spearman rho={rho_tr_all:.4f} (P={pr_tr_all:.3e})")
    print(f"  Excl VIT_05s0136g00260 (n={len(chr5_v4_no)}): log2 Pearson r={r_tr_no:.4f} (P={p_tr_no:.3e}) | Spearman rho={rho_tr_no:.4f} (P={pr_tr_no:.3e})")

    # Inspect ALL chr5 genes with |log2(C_g)| > 0.25 or |log2(garn_GB_GT)| > 0.30
    print("\n  Chr5 phased genes with largest |log2(C_g)| vs their DIPLOID Garnacha GB/GT:")
    chr5_v4["abs_log2_C"] = np.abs(np.log2(chr5_v4["cis_comp_C"]))
    print(chr5_v4.sort_values("abs_log2_C", ascending=False).head(12)[
        ["gene_id", "hemi_segment", "f_rem_TT", "pooled_ratio_TB_TT", "cis_comp_C", "garn_GB_GT_clean", "garn_skin_VPM_GB_GT"]
    ].round(3).to_string(index=False))

    # 3. Exact split-half reliabilities r_xx, r_yy, r_xy (Flesh vs Skin) in CODE4 N-masked
    ct4 = gm4.dropna(subset=["f_rem_TT_flesh", "f_rem_TT_skin", "ratio_flesh", "ratio_skin"]).copy()
    ct4_no = ct4[ct4["gene_id"] != "VIT_05s0136g00260"].copy()
    print("\n=== 2. CROSS-TISSUE RELIABILITY DECOMPOSITION (CODE4 N-MASKED) ===")
    for lbl, sub in [("All genes", ct4), ("Excl trans-target VIT_05s0136g00260", ct4_no)]:
        r_xx = stats.pearsonr(sub["f_rem_TT_flesh"], sub["f_rem_TT_skin"])[0]
        rho_xx = stats.spearmanr(sub["f_rem_TT_flesh"], sub["f_rem_TT_skin"])[0]
        r_yy = stats.pearsonr(sub["ratio_flesh"], sub["ratio_skin"])[0]
        rho_yy = stats.spearmanr(sub["ratio_flesh"], sub["ratio_skin"])[0]
        r_f2s = stats.pearsonr(sub["f_rem_TT_flesh"], sub["ratio_skin"])[0]
        r_s2f = stats.pearsonr(sub["f_rem_TT_skin"], sub["ratio_flesh"])[0]
        r_dis = 0.5 * (r_f2s + r_s2f) / np.sqrt(r_xx * r_yy)
        print(f"  {lbl:36s} (n={len(sub)}): r_xx(f_rem Fl vs Sk)={r_xx:.4f} (rho={rho_xx:.4f}) | r_yy(TB/TT Fl vs Sk)={r_yy:.4f} (rho={rho_yy:.4f}) | r_disatt={r_dis:.4f} (R^2_bio={r_dis**2:.3f})")

    # 4. CIS-HETEROZYGOSITY vs |TB/TT - 0.50| ACROSS ALL 126 WGS-CONFIRMED HEMIZYGOUS GENES
    # Count TT WGS heterozygous SNPs inside gene body + 2kb upstream/downstream from CODE4 N-masked ASE table
    hemi126 = dosage[(dosage["cn_class"] == "WGS_confirmed_hemi")].copy()
    hemi126["TT_mean_c4"] = norm_c4[t_meta[t_meta["geno"] == "TT"]["run_accession"]].mean(axis=1).reindex(hemi126["gene_id"]).to_numpy()
    hemi126["TB_mean_c4"] = norm_c4[t_meta[t_meta["geno"] == "TB"]["run_accession"]].mean(axis=1).reindex(hemi126["gene_id"]).to_numpy()
    hemi126 = hemi126[hemi126["TT_mean_c4"] >= 10.0].copy()
    hemi126["ratio_c4"] = hemi126["TB_mean_c4"] / hemi126["TT_mean_c4"]
    hemi126["dev_from_05"] = np.abs(hemi126["ratio_c4"] - 0.50)

    # Scan TT WGS het SNPs in the 201,282 sites and count per gene (body +- 2kb)
    het_pos_by_chr = {"2": [], "5": []}
    with gzip.open(C4_DIR / "ase_nmask" / "wgs_anchored_tempranillo36_nmask_ad.tsv.gz", "rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix_wtt = hdr.index("WGS_TT_SRR2895164")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            ch = p[0]
            if ch not in het_pos_by_chr or p[5] not in ("0/1", "1/0") or float(p[4]) < 30.0:
                continue
            r, a, _ = (int(x) for x in p[ix_wtt].split(","))
            if (r + a) >= 12 and 0.25 <= a / (r + a) <= 0.75:
                het_pos_by_chr[ch].append(int(p[1]))
    for ch in het_pos_by_chr:
        het_pos_by_chr[ch].sort()

    import bisect
    n_het_body, n_het_2kb, het_per_kb = [], [], []
    for row in hemi126.itertuples():
        arr = het_pos_by_chr[str(row.chr)]
        cb = bisect.bisect_right(arr, row.end) - bisect.bisect_left(arr, row.start)
        c2 = bisect.bisect_right(arr, row.end + 2000) - bisect.bisect_left(arr, max(1, row.start - 2000))
        span_kb = max(0.5, (row.end - row.start + 4000) / 1000.0)
        n_het_body.append(cb)
        n_het_2kb.append(c2)
        het_per_kb.append(c2 / span_kb)
    hemi126["wgs_tt_het_body"] = n_het_body
    hemi126["wgs_tt_het_2kb"] = n_het_2kb
    hemi126["wgs_tt_het_per_kb"] = het_per_kb

    hemi126_no = hemi126[hemi126["gene_id"] != "VIT_05s0136g00260"].copy()
    rho_h, p_h = stats.spearmanr(hemi126_no["wgs_tt_het_per_kb"], hemi126_no["dev_from_05"])
    hi_het = hemi126_no[hemi126_no["wgs_tt_het_per_kb"] >= hemi126_no["wgs_tt_het_per_kb"].median()]
    lo_het = hemi126_no[hemi126_no["wgs_tt_het_per_kb"] < hemi126_no["wgs_tt_het_per_kb"].median()]
    p_hl = stats.mannwhitneyu(hi_het["dev_from_05"], lo_het["dev_from_05"]).pvalue
    p_lev = stats.levene(hi_het["ratio_c4"], lo_het["ratio_c4"]).pvalue
    print("\n=== 3. GENOME-WIDE HETEROZYGOSITY vs DOSAGE DISPERSION (ALL n=125 NON-TRANS HEMIZYGOUS GENES) ===")
    print(f"  Spearman corr(TT WGS het/kb, |TB/TT - 0.50|) = {rho_h:.4f} (P = {p_h:.3e})")
    print(f"  High-het half (n={len(hi_het)}, med het/kb={hi_het['wgs_tt_het_per_kb'].median():.2f}): med |TB/TT-0.5|={hi_het['dev_from_05'].median():.4f}, SD(TB/TT)={hi_het['ratio_c4'].std():.4f}")
    print(f"  Low-het  half (n={len(lo_het)}, med het/kb={lo_het['wgs_tt_het_per_kb'].median():.2f}): med |TB/TT-0.5|={lo_het['dev_from_05'].median():.4f}, SD(TB/TT)={lo_het['ratio_c4'].std():.4f}")
    print(f"  Mann-Whitney |TB/TT-0.5| P={p_hl:.3e} | Levene SD(TB/TT) P={p_lev:.3e}")

    # 5. Forensic dissection of VIT_02s0033g00870 (why CODE3 TB/TT=0.008 -> CODE4 TB/TT=0.111)
    print("\n=== 4. FORENSICS OF VIT_02s0033g00870 (CODE3 vs CODE4 N-MASK RECOVERY) ===")
    gid870 = "VIT_02s0033g00870"
    for ctx in sorted(t_meta["context"].unique()):
        tt_c = t_meta[(t_meta["context"] == ctx) & (t_meta["geno"] == "TT")]["run_accession"].tolist()
        tb_c = t_meta[(t_meta["context"] == ctx) & (t_meta["geno"] == "TB")]["run_accession"].tolist()
        print(f"  {ctx:10s} | CODE3 TT={norm72.loc[gid870, tt_c].mean():6.1f} TB={norm72.loc[gid870, tb_c].mean():5.1f} | CODE4 TT={norm_c4.loc[gid870, tt_c].mean():6.1f} TB={norm_c4.loc[gid870, tb_c].mean():5.1f}")
    # Also compare its phased SNPs in CODE3 vs CODE4
    s3 = pd.read_csv(RES / "tempranillo_ase_phased_snps.csv")
    s4 = pd.read_csv(RES / "tempranillo_code4_nmask_phased_snps.csv")
    print("  CODE3 phased SNPs:", s3[s3["gene_id"] == gid870][["pos", "rem_dir", "tt_rna_rem", "tt_rna_lost", "tb_rna_rem", "tb_rna_lost"]].to_dict("records"))
    print("  CODE4 phased SNPs:", s4[s4["gene_id"] == gid870][["pos", "rem_dir", "tt_rna_rem", "tt_rna_lost", "tb_rna_rem", "tb_rna_lost"]].to_dict("records"))

    # 6. Annotate ALL 126 WGS-confirmed hemizygous genes using frozen Ensembl Plants release 52 lookup
    print("\n=== 5. ANNOTATING ALL 126 HEMIZYGOUS GENES (ENSEMBL PLANTS RELEASE 52) ===")
    repo_root = Path(__file__).resolve().parents[2]
    ens52_candidates = [
        PROJ / "data" / "ref_annotations" / "vitis_12x_ensembl52_gene_annotations.tsv.gz",
        repo_root / "data" / "ref_annotations" / "vitis_12x_ensembl52_gene_annotations.tsv.gz",
    ]
    ens52_p = next((p for p in ens52_candidates if p.exists() and p.stat().st_size > 1000), None)
    if ens52_p is not None:
        ens52_df = pd.read_csv(ens52_p, sep="\t", dtype=str).fillna("")
        sym_map = dict(zip(ens52_df["gene_id"], ens52_df["gene_symbol"]))
        desc52_map = dict(zip(ens52_df["gene_id"], ens52_df["ensembl52_description"]))
        uni_map = dict(zip(ens52_df["gene_id"], ens52_df["uniprot_xref"]))
        hemi126["display_name"] = hemi126["gene_id"].map(lambda g: sym_map.get(g, ""))
        hemi126["ensembl_description"] = hemi126["gene_id"].map(lambda g: desc52_map.get(g, ""))
        print(f"  Loaded frozen Ensembl Plants release 52 lookup ({ens52_p.name}) for {len(hemi126)} hemizygous genes.")
    else:
        ann = fetch_ensembl_plants_annotations(hemi126["gene_id"].tolist())
        print(f"  Retrieved annotations for {len(ann)}/{len(hemi126)} genes from Ensembl Plants REST.")
        sym_map = {g: a.get("display_name", "") for g, a in ann.items()}
        desc52_map = {g: a.get("description", "") for g, a in ann.items()}
        uni_map = {}
        hemi126["display_name"] = hemi126["gene_id"].map(lambda g: sym_map.get(g, ""))
        hemi126["ensembl_description"] = hemi126["gene_id"].map(lambda g: desc52_map.get(g, ""))

    # Merge CODE4 ASE model + Garnacha ratio + Ensembl Plants 52 columns onto master 126-gene table
    master = hemi126.merge(
        gm4[["gene_id", "n_snps", "tt_ase_dp", "f_rem_TT", "cis_comp_C", "f_rem_TT_flesh", "ratio_flesh", "f_rem_TT_skin", "ratio_skin"]],
        on="gene_id", how="left",
    )
    master["garn_GB_GT_clean"] = garn_ratio.reindex(master["gene_id"]).to_numpy()
    master["garn_skin_VPM_GB_GT"] = garn_sk_vpm.reindex(master["gene_id"]).to_numpy()
    master["gene_symbol"] = master["gene_id"].map(lambda g: sym_map.get(g, ""))
    master["ensembl52_description"] = master["gene_id"].map(lambda g: desc52_map.get(g, ""))
    master["uniprot_xref"] = master["gene_id"].map(lambda g: uni_map.get(g, ""))
    master.to_csv(RES / "tempranillo_126_hemizygous_master_annotated.csv", index=False)

    # Export official six-context N-masked dosage table (tempranillo_code4_context6_official.csv)
    g_qc72 = pd.read_csv(RES / "sample_qc_and_garnacha_diagnostics.csv")
    g_qc72["resolved_geno"] = g_qc72["geno_from_fastq"].fillna(g_qc72["geno_from_title"]).astype(str)
    temp_meta = g_qc72[g_qc72["cultivar"] == "Tempranillo"].copy()
    hemi_126_ids = sorted(set(master["gene_id"]))
    ctrl_ids = sorted(set(dosage.loc[dosage["cn_class"] == "WGS_confirmed_diploid_ctrl", "gene_id"]))
    rng_ctx = np.random.default_rng(2026)
    ctx_rows = []
    for tissue in ["Flesh", "Skin"]:
        for stage in ["PV", "V", "M"]:
            tt_runs = list(temp_meta[(temp_meta["resolved_geno"] == "TT") & (temp_meta["tissue"] == tissue) & (temp_meta["stage_code_ena"] == stage)]["run_accession"])
            tb_runs = list(temp_meta[(temp_meta["resolved_geno"] == "TB") & (temp_meta["tissue"] == tissue) & (temp_meta["stage_code_ena"] == stage)]["run_accession"])
            tt_m = norm_c4[tt_runs].mean(axis=1)
            tb_m = norm_c4[tb_runs].mean(axis=1)
            h_idx = [g for g in hemi_126_ids if g in tt_m.index and tt_m[g] >= 20.0]
            h_rat = (tb_m.loc[h_idx] / tt_m.loc[h_idx]).to_numpy(dtype=float)
            c_idx = [g for g in ctrl_ids if g in tt_m.index and tt_m[g] >= 20.0]
            c_rat = (tb_m.loc[c_idx] / tt_m.loc[c_idx]).to_numpy(dtype=float)
            h_med = float(np.median(h_rat))
            c_med = float(np.median(c_rat))
            boot = np.median(rng_ctx.choice(h_rat, size=(2000, len(h_rat)), replace=True), axis=1)
            p_vs_05 = float(stats.wilcoxon(h_rat - 0.50).pvalue)
            ctx_rows.append({
                "context": f"{tissue}_{stage}",
                "tissue": tissue,
                "stage_official": stage,
                "n_hemi_expr20": len(h_idx),
                "hemi_median_code4_nmask": round(h_med, 4),
                "hemi_ci95_lo": round(float(np.percentile(boot, 2.5)), 4),
                "hemi_ci95_hi": round(float(np.percentile(boot, 97.5)), 4),
                "n_ctrl_expr20": len(c_idx),
                "ctrl_median_code4_nmask": round(c_med, 4),
                "ctrl_adj_hemi_median": round(h_med / c_med, 4),
                "wilcoxon_p_vs_050": p_vs_05,
            })
    pd.DataFrame(ctx_rows).to_csv(RES / "tempranillo_code4_context6_official.csv", index=False)


    # Print key genes with their curated Ensembl Plants functional descriptions
    spotlight_ids = [
        "VIT_05s0136g00260",  # sole severe trans outlier (chr5A)
        "VIT_05s0062g00140",  # apparent comp (TB/TT=0.892, f_rem=0.979)
        "VIT_02s0033g00800",  # apparent comp (TB/TT=0.866, f_rem=0.730)
        "VIT_05s0165g00160",  # apparent comp (TB/TT=0.813, f_rem=0.900)
        "VIT_02s0033g00270",  # apparent comp (TB/TT=0.778, f_rem=0.710)
        "VIT_02s0033g00540",  # apparent comp (TB/TT=0.715, f_rem=0.625)
        "VIT_05s0136g00140",  # highest C_g=1.361
        "VIT_02s0033g00390",  # C_g=1.341
        "VIT_05s0124g00450",  # low C_g=0.660
        "VIT_02s0033g00870",  # super-sensitive + N-mask recovery
        "VIT_02s0033g00410",  # VvMYBA1 (check if in 126)
        "VIT_02s0033g00380",  # VvMYBA2
    ]
    print("\n  Spotlight Gene Functional Annotations:")
    for gid in spotlight_ids:
        sub = master[master["gene_id"] == gid]
        if len(sub) > 0:
            r = sub.iloc[0]
            print(f"    {gid} ({r['hemi_segment']:10s}) | TT={r['TT_mean_c4']:7.1f} | f_rem={r['f_rem_TT'] if pd.notna(r['f_rem_TT']) else -1:5.3f} | TB/TT={r['ratio_c4']:5.3f} | C_g={r['cis_comp_C'] if pd.notna(r['cis_comp_C']) else -1:5.3f} | Garn={r['garn_GB_GT_clean'] if pd.notna(r['garn_GB_GT_clean']) else -1:5.3f} | {r['display_name']} :: {r['ensembl_description']}")
        else:
            print(f"    {gid} (not in n=126 expr) | {sym_map.get(gid, '')} :: {desc52_map.get(gid, '')}")

    print(f"\nSaved {RES / 'tempranillo_126_hemizygous_master_annotated.csv'}")


if __name__ == "__main__":
    main()
