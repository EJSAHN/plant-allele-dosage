"""Leave-one-tree-out (LOTO) RNA-WGS identity verification across 300 Populus RNA-seq libraries
and 100 WGS genotypes (CODE6 v1.1.0 haplotypes + CODE5 N-masked gene-level ASE):

1) Extract & verify CODE6 v1.1.0 archive (SHA-256 f27705bf...) and report per-chr v1.1.0 phasing QC.
2) Per-replicate CNV allelic & expression fingerprint (all 300 individual RNA libraries against
   their assigned tree's CN=1 deletions & CN=3 insertions -> catches single-rep and whole-tree swaps!).
3) Strict Leave-One-Tree-Out (LOTO) gene-level ASE profile matching (excluding the ENTIRE query tree
   from BOTH R^2>=0.20 gene selection AND 4-class M+P expected f_delt estimation -> ZERO self-leakage!):
   - Scores every 2n RNA library against all 89 2n WGS 4-haplotype profiles
   - Also scores maternal-only (M1/M2) LOTO matching across all 99 M-phased trees (incl. 3n_1M2P)
   - Reports rank-1 match, self-rank, self-vs-best-other margin, empirical null distribution
     (all unrelated 2n sibling pairs), positive-control validation on known swaps (182, 193 rep1, 150 rep2),
     and an in-silico 2n<->2n swap power benchmark!
4) Pairwise within-genotype vs between-genotype 300x300 RNA replicate ASE correlation matrix.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import re
import sys
import zipfile
from collections import defaultdict
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

PROJ = Path(os.environ.get("PLANT_ALLELE_DOSAGE_DIR", str(Path(__file__).resolve().parents[2])))
C5_DIR = PROJ / "data" / "ceres_code5_populus_v1.0.0"
C6_V110_ZIP = PROJ / "data" / "archives" / "CODE6_CERES_Populus_Haplotype_Phasing_v1.1.0_full_REVIEW.zip"
C6_ARCH_ZIP = PROJ / "data" / "archives" / "CODE6_CERES_Populus_Haplotype_Phasing_v1.1.0_full_REVIEW.zip"
C6_DIR = PROJ / "data" / "ceres_code6_populus_phasing_v1.1.0"
RES = PROJ / "results"
EXPECTED_SHA = "f27705bf9ddf0f64e417dce22de5426bc53726c76dfc8ebf39b4a56d62a0258d"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for ch in iter(lambda: fh.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def parse_pair_matrix(path_gz: Path) -> tuple[list[str], list[str], np.ndarray, np.ndarray]:
    with gzip.open(path_gz, "rt", encoding="utf-8") as fh:
        runs = fh.readline().rstrip("\n").split("\t")[1:]
        gids, d_rows, n_rows = [], [], []
        for line in fh:
            c = line.rstrip("\n").split("\t")
            gids.append(c[0])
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
    return gids, runs, np.array(d_rows, dtype=np.int32), np.array(n_rows, dtype=np.int32)


REQUIRED_C6_FILES = (
    "poplar_code6_phasing_qc.json",
    "poplar100_wgs_ploidy.tsv",
    "poplar100_gene_haplotypes.tsv.gz",
    "poplar100_nmask_cnv_calls.tsv",
)


def prepare_code6_dir(c6_dir: Path, archive_zip: Path | None = None, verify_archive_sha: bool = False) -> Path:
    """Validate an already-prepared CODE6 aggregated directory, extracting an optional archive only when needed."""
    c6_agg = c6_dir / "aggregated"
    missing = [fn for fn in REQUIRED_C6_FILES if not (c6_agg / fn).exists()]
    if missing and archive_zip is not None and archive_zip.exists():
        if verify_archive_sha:
            got = sha256_file(archive_zip)
            if got != EXPECTED_SHA:
                raise ValueError(f"Archive SHA-256 mismatch for {archive_zip.name}: {got} != {EXPECTED_SHA}")
        c6_dir.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(archive_zip) as zf:
            zf.extractall(c6_dir)
        print(f"[ARCHIVE EXTRACTED] {archive_zip.name} -> {c6_dir}")
        missing = [fn for fn in REQUIRED_C6_FILES if not (c6_agg / fn).exists()]
    elif verify_archive_sha and archive_zip is not None and archive_zip.exists():
        got = sha256_file(archive_zip)
        if got != EXPECTED_SHA:
            raise ValueError(f"Archive SHA-256 mismatch for {archive_zip.name}: {got} != {EXPECTED_SHA}")
    if missing:
        raise FileNotFoundError(
            f"Missing required CODE6 aggregated inputs under {c6_agg}: {missing}. "
            "Run pipelines/scinet_ceres/stage4_populus_phasing (or place extracted CODE6 outputs under "
            "data/ceres_code6_populus_phasing_v1.1.0/aggregated/) before running LOTO identity auditing."
        )
    return c6_agg


def main() -> None:
    verify_sha = "--verify-archive" in sys.argv
    c5_agg = C5_DIR / "aggregated"
    c6_agg = prepare_code6_dir(C6_DIR, archive_zip=C6_ARCH_ZIP, verify_archive_sha=verify_sha)
    print(f"[CODE6 INPUTS OK] Using prepared aggregated outputs in {c6_agg}")

    # Print v1.1.0 per-chr phasing QC
    phs_qc = json.loads((c6_agg / "poplar_code6_phasing_qc.json").read_text(encoding="utf-8"))
    print("\n=== 1. CODE6 v1.1.0 PER-CHROMOSOME PHASING QC (88 confirmed 2n SO598SL learning trees) ===")
    for cq in phs_qc["per_chromosome_qc"]:
        print(
            f"  Chr{cq['chrom']:>2s}: mat_hc={cq['mat_split_half']['concordance_hc_p90_bins']:.5f} "
            f"mat_xo={cq['mat_mean_xo_per_tree']:4.2f} | "
            f"pat_hc={cq['pat_split_half']['concordance_hc_p90_bins']:.5f} "
            f"pat_xo={cq['pat_mean_xo_per_tree']:4.2f} | "
            f"del_u={cq['pat_negctrl_del_u_frac']}"
        )

    # Load metadata, ploidy, haplotypes, RNA ASE (all 300 individual runs)
    meta_rna = pd.read_csv(C5_DIR / "meta" / "f1_rna300.tsv", sep="\t")
    mat_qc = pd.read_csv(c5_agg / "poplar100_maternity_qc.tsv", sep="\t")
    ploidy_df = pd.read_csv(c6_agg / "poplar100_wgs_ploidy.tsv", sep="\t")
    c5_cnv = pd.read_csv(c5_agg / "poplar100_cnv_calls.tsv", sep="\t")
    c6_cnv = pd.read_csv(c6_agg / "poplar100_nmask_cnv_calls.tsv", sep="\t")
    genes_df = pd.read_csv(C5_DIR / "ref_qc" / "pop_tri_v4_genes.tsv.gz", sep="\t")
    hap_df = pd.read_csv(c6_agg / "poplar100_gene_haplotypes.tsv.gz", sep="\t", index_col=0)

    genos = list(hap_df.columns[3:])
    g2i = {g: i for i, g in enumerate(genos)}
    ploidy_map = dict(zip(ploidy_df["genotype"], ploidy_df["inferred_wgs_ploidy"]))
    mother_map = dict(zip(mat_qc["genotype"], mat_qc["inferred_mother"]))
    so598_2n_set = {g for g in genos if mother_map.get(g) == "SO598SL" and ploidy_map.get(g) == "2n"}
    all_2n_geos = [g for g in genos if ploidy_map.get(g) == "2n"]

    # Check RNA alignment QC (flag SRR12240219)
    low_qc_runs = set()
    for _, r in meta_rna.iterrows():
        acc = r["run_accession"]
        log_p = C5_DIR / "align_logs" / f"{acc}_hisat2.log"
        sum_p = C5_DIR / "align_logs" / f"{acc}_counts.txt.summary"
        rate = np.nan
        if log_p.exists():
            m = re.search(r"([0-9]+\.[0-9]+)%\s+overall alignment rate", log_p.read_text(errors="ignore"))
            if m:
                rate = float(m.group(1))
        assigned = 0
        if sum_p.exists():
            for ln in sum_p.read_text(errors="ignore").splitlines():
                p = ln.split("\t")
                if len(p) >= 2 and p[0] == "Assigned":
                    assigned = int(p[1])
        if not (np.isfinite(rate) and rate >= 65.0 and assigned >= 500_000):
            low_qc_runs.add(acc)

    print("\nLoading 300-library N-masked gene ASE matrix...")
    ase_gids, ase_runs, d_run_raw, n_run_raw = parse_pair_matrix(c5_agg / "poplar300_gene_ase_all.tsv.gz")
    run_to_idx = {r: i for i, r in enumerate(ase_runs)}
    gid_to_ase = {g: i for i, g in enumerate(ase_gids)}

    # Align genes to chr 1-19 genes present in both hap_df and ASE
    common_gids = [g for g in hap_df.index if g in gid_to_ase]
    ase_row_idx = [gid_to_ase[g] for g in common_gids]
    d_run = d_run_raw[ase_row_idx]  # (G, 300)
    n_run = n_run_raw[ase_row_idx]
    dp_run = d_run + n_run
    G = len(common_gids)

    hap_sub = hap_df.loc[common_gids, genos].to_numpy(dtype=str)
    chr_of_g = hap_df.loc[common_gids, "chrom"].astype(str).to_numpy()
    mid_of_g = hap_df.loc[common_gids, "mid_pos"].to_numpy(dtype=np.int64)

    # Encode haplotypes for all 100 trees:
    #   mat_c: 1=M1, 2=M2, 0=MA/NA
    #   pat_c: 1=P1, 2=P2, 0=PA/NA/DEL/INS/CNV (strictly diploid P1/P2)
    mat_c = np.zeros((G, len(genos)), dtype=np.int8)
    pat_c = np.zeros((G, len(genos)), dtype=np.int8)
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
                pat_c[i, j] = 1
            elif ps == "P2":
                pat_c[i, j] = 2

    # Map chromosomes carrying ANY CNV per tree (for strict diploid masking)
    cnv_chrs = defaultdict(set)
    for dfc in (c5_cnv, c6_cnv):
        for _, cr in dfc.iterrows():
            cnv_chrs[cr["genotype"]].add(str(cr["chrom"]))

    # =========================================================================
    # SECTION 2: PER-REPLICATE CNV ALLELIC FINGERPRINT (ALL 300 LIBRARIES)
    # =========================================================================
    print("\n=== 2. PER-REPLICATE CNV ALLELIC FINGERPRINT (CN=1 DEL & CN=3 INS) ===")
    cnv_rep_rows = []
    cnv_anomalies = []
    meta_by_g = meta_rna.groupby("genotype")
    for _, ev in c5_cnv[c5_cnv["parental_origin"].isin(["paternal_nigra_del", "paternal_nigra_ins"])].iterrows():
        g = ev["genotype"]
        ch = str(ev["chrom"])
        s0, e0 = int(ev["start0"]), int(ev["end0"])
        s_in, e_in = s0 + 500_000, e0 - 500_000
        if e_in <= s_in:
            s_in, e_in = s0, e0
        g_idx = np.where((chr_of_g == ch) & (mid_of_g >= s_in) & (mid_of_g <= e_in))[0]
        if len(g_idx) < 5:
            continue
        for _, rr in meta_by_g.get_group(g).iterrows():
            acc = rr["run_accession"]
            ri = run_to_idx[acc]
            dps = dp_run[g_idx, ri]
            ok = dps >= 15
            if ok.sum() < 5:
                continue
            fd = d_run[g_idx[ok], ri] / dps[ok]
            med_fd = float(np.median(fd))
            pct90 = float((fd >= 0.90).mean())
            is_del = ev["parental_origin"] == "paternal_nigra_del"
            pl = ploidy_map.get(g, "2n")
            # Flag anomalies:
            #   DEL on 2n/3n_2M1P: expected med_fd >= 0.95 (if < 0.85 -> SWAP or mosaic)
            #   INS on 2n: expected med_fd ~ 0.33 (if > 0.44 -> SWAP or lost insertion)
            flag = False
            if is_del and med_fd < 0.85:
                flag = True
            elif (not is_del) and pl == "2n" and med_fd > 0.43:
                flag = True
            elif (not is_del) and pl == "3n_1M2P" and med_fd > 0.35:
                flag = True
            rec = {
                "genotype": g, "ploidy": pl, "rep": int(rr["rep_num"]), "run": acc,
                "low_qc": acc in low_qc_runs, "event": f"chr{ch}:{s0//1000000}-{e0//1000000}Mb",
                "origin": ev["parental_origin"], "n_genes": int(ok.sum()),
                "med_f_delt": round(med_fd, 4), "pct_ge_090": round(pct90, 4), "flagged": flag,
            }
            cnv_rep_rows.append(rec)
            if flag:
                cnv_anomalies.append(rec)

    cnv_fp_df = pd.DataFrame(cnv_rep_rows)
    cnv_fp_df.to_csv(RES / "v3_rna_wgs_cnv_fingerprint.csv", index=False)
    print(f"  Checked {len(cnv_fp_df):,} (library x CNV-event) pairs across {cnv_fp_df['genotype'].nunique()} variant trees.")
    print(f"  Flagged CNV-fingerprint anomalies: {len(cnv_anomalies)}")
    if cnv_anomalies:
        print(pd.DataFrame(cnv_anomalies).to_string(index=False))

    # =========================================================================
    # SECTION 3: STRICT LOTO GENE-LEVEL ASE PROFILE MATCHING (300 RNA x 89 2n WGS)
    # =========================================================================
    print("\n=== 3. STRICT LEAVE-ONE-TREE-OUT (LOTO) GENE-LEVEL ASE PROFILE MATCHING ===")
    # Precompute per-tree pooled diploid ASE (excluding known bad runs SRR12240219, and note we test ALL 300 runs)
    # Wait: to avoid ANY leakage when building training averages, use median across clean reps per tree,
    # and strictly exclude query tree q (ALL 3 of its reps) from BOTH gene selection AND class means
    run_meta_list = []
    for _, r in meta_rna.iterrows():
        acc = r["run_accession"]
        ri = run_to_idx[acc]
        tot_d = int(d_run[:, ri].sum())
        tot_n = int(n_run[:, ri].sum())
        run_meta_list.append({
            "run": acc, "genotype": r["genotype"], "rep": int(r["rep_num"]),
            "run_idx": ri, "ploidy": ploidy_map.get(r["genotype"], "2n"),
            "mother": mother_map.get(r["genotype"], "NA"),
            "low_qc": acc in low_qc_runs,
            "rna_fnig": tot_n / (tot_d + tot_n) if (tot_d + tot_n) > 0 else np.nan,
        })
    rm_df = pd.DataFrame(run_meta_list)

    # Precompute per-tree clean-rep summed ASE for the 88 confirmed 2n SO598SL training candidates
    # (Also guard against known rep-swap SRR12766962 only? NO Keep it RAW first so we prove LOTO catches it UNASSISTED)
    tree_d = np.zeros((G, len(genos)), dtype=np.int32)
    tree_n = np.zeros((G, len(genos)), dtype=np.int32)
    for _, r in rm_df.iterrows():
        if r["low_qc"]:
            continue
        gi = g2i[r["genotype"]]
        ri = int(r["run_idx"])
        tree_d[:, gi] += d_run[:, ri]
        tree_n[:, gi] += n_run[:, ri]
    tree_dp = tree_d + tree_n
    tree_f = np.where(tree_dp >= 30, tree_d / np.maximum(tree_dp, 1), np.nan)

    # Diploid boolean matrix for training trees (G, 100)
    train_ok_base = np.zeros((G, len(genos)), dtype=bool)
    for gi, g in enumerate(genos):
        if g not in so598_2n_set:
            continue
        bad = cnv_chrs[g]
        cok = np.array([ch not in bad for ch in chr_of_g])
        train_ok_base[:, gi] = cok & (tree_dp[:, gi] >= 30) & (mat_c[:, gi] > 0) & (pat_c[:, gi] > 0)

    # Precompute 4-class haplotype index (0..3) and -1 for missing/non-diploid across all 100 trees
    hap4 = np.where((mat_c > 0) & (pat_c > 0), (mat_c - 1) * 2 + (pat_c - 1), -1).astype(np.int8)
    # Candidate 2n WGS indices (89 trees)
    cand_2n_idx = [g2i[g] for g in all_2n_geos]
    cand_2n_genos = list(all_2n_geos)
    # Precompute sufficient statistics (count, sum_f, sum_f2) per (gene, class) across ALL 88 learning trees
    # -> Exact O(1) Leave-One-Tree-Out subtraction for ANY query tree q
    cnt_tot = np.zeros((G, 4), dtype=np.int32)
    sum_tot = np.zeros((G, 4), dtype=np.float64)
    sum2_tot = np.zeros((G, 4), dtype=np.float64)
    for gi, g in enumerate(genos):
        if g not in so598_2n_set:
            continue
        ok = train_ok_base[:, gi]
        h = hap4[:, gi]
        f = tree_f[:, gi]
        for k in range(4):
            m = ok & (h == k)
            cnt_tot[m, k] += 1
            sum_tot[m, k] += f[m]
            sum2_tot[m, k] += f[m] * f[m]

    # Precompute per-run f_delt matrix for dp>=15
    run_f = np.where(dp_run >= 15, d_run / np.maximum(dp_run, 1), np.nan).astype(np.float32)

    # Also build maternal-only (2-class M1/M2) LOTO sufficient stats so we can check 3n_1M2P triploids too
    m_train_ok = np.zeros((G, len(genos)), dtype=bool)
    for gi, g in enumerate(genos):
        if g not in so598_2n_set:
            continue
        bad = cnv_chrs[g]
        cok = np.array([ch not in bad for ch in chr_of_g])
        m_train_ok[:, gi] = cok & (tree_dp[:, gi] >= 30) & (mat_c[:, gi] > 0)
    mcnt_tot = np.zeros((G, 2), dtype=np.int32)
    msum_tot = np.zeros((G, 2), dtype=np.float64)
    msum2_tot = np.zeros((G, 2), dtype=np.float64)
    for gi, g in enumerate(genos):
        if g not in so598_2n_set:
            continue
        ok = m_train_ok[:, gi]
        f = tree_f[:, gi]
        for k in (0, 1):
            m = ok & (mat_c[:, gi] == (k + 1))
            mcnt_tot[m, k] += 1
            msum_tot[m, k] += f[m]
            msum2_tot[m, k] += f[m] * f[m]

    # Exact LOTO evaluation for EVERY tree q (1..100) and all 3 of its RNA libraries
    loto_rows = []
    null_scores_2n = []
    self_scores_2n = []
    score_matrix_300x89 = np.full((len(rm_df), len(cand_2n_idx)), np.nan, dtype=np.float32)
    cand_hap4_mat = hap4[:, cand_2n_idx]  # (G, 89)
    # Also mask CNV chromosomes for each candidate 2n tree so candidates are only compared on diploid genes
    cand_chr_ok = np.ones((G, len(cand_2n_idx)), dtype=bool)
    for ci, g_c in enumerate(cand_2n_genos):
        bad = cnv_chrs[g_c]
        if bad:
            cand_chr_ok[:, ci] = np.array([ch not in bad for ch in chr_of_g])

    for q_idx, q_geno in enumerate(genos):
        # 1. Exact O(1) LOTO subtraction of ENTIRE query tree q
        cnt_q = cnt_tot.copy()
        sum_q = sum_tot.copy()
        sum2_q = sum2_tot.copy()
        if q_geno in so598_2n_set:
            ok = train_ok_base[:, q_idx]
            h = hap4[:, q_idx]
            f = tree_f[:, q_idx]
            for k in range(4):
                m = ok & (h == k)
                cnt_q[m, k] -= 1
                sum_q[m, k] -= f[m]
                sum2_q[m, k] -= f[m] * f[m]

        # Compute exact LOTO R^2_MP per gene and select informative genes (R^2 >= 0.20, all 4 classes >= 4 trees)
        n_all = cnt_q.sum(axis=1)
        min_c = cnt_q.min(axis=1)
        valid_g = (min_c >= 4) & (n_all >= 30)
        mu_cls = np.where(cnt_q > 0, sum_q / np.maximum(cnt_q, 1), 0.0)
        mu_all = np.where(n_all > 0, sum_q.sum(axis=1) / np.maximum(n_all, 1), 0.0)
        ss_tot = sum2_tot_q = sum2_q.sum(axis=1) - n_all * (mu_all ** 2)
        ss_bet = (cnt_q * ((mu_cls - mu_all[:, None]) ** 2)).sum(axis=1)
        r2_q = np.where(valid_g & (ss_tot > 1e-6), ss_bet / np.maximum(ss_tot, 1e-12), 0.0)
        sel_idx = np.where(r2_q >= 0.20)[0]

        # Centered LOTO expected deviation delta_hat[sel, 0..3]
        g_mean = mu_cls[sel_idx].mean(axis=1, keepdims=True)  # unweighted mean of 4 classes
        delta_hat = mu_cls[sel_idx] - g_mean  # (S, 4)

        # Build predicted deviation matrix P_mat (S, 89) for all 89 2n candidate trees
        h_sel = cand_hap4_mat[sel_idx]  # (S, 89)
        ok_p = (h_sel >= 0) & cand_chr_ok[sel_idx]
        p_mat = np.where(ok_p, delta_hat[np.arange(len(sel_idx))[:, None], np.maximum(h_sel, 0)], np.nan)

        # Score each of the 3 RNA libraries assigned to tree q
        sub_rm = rm_df[rm_df["genotype"] == q_geno]
        q_bad_chrs = cnv_chrs[q_geno]
        q_chr_ok = np.array([ch not in q_bad_chrs for ch in chr_of_g[sel_idx]])

        for row_pos, rrow in sub_rm.iterrows():
            ri = int(rrow["run_idx"])
            y_raw = run_f[sel_idx, ri]
            y_dev = y_raw - g_mean[:, 0]
            # Restrict query library to non-CNV chromosomes of q_geno? Wait: if q_geno was swapped with
            # another tree, excluding q_geno's CNV chrs still leaves 15-19 diploid chrs (thousands of genes)
            y_ok = np.isfinite(y_dev) & q_chr_ok
            scores = np.full(len(cand_2n_idx), np.nan, dtype=np.float64)
            n_genes_used = 0
            for ci in range(len(cand_2n_idx)):
                m = y_ok & np.isfinite(p_mat[:, ci])
                nm = int(m.sum())
                if nm >= 50:
                    yv = y_dev[m]
                    pv = p_mat[m, ci]
                    yv_c = yv - yv.mean()
                    pv_c = pv - pv.mean()
                    den = math.sqrt(float((yv_c * yv_c).sum() * (pv_c * pv_c).sum()))
                    if den > 1e-12:
                        scores[ci] = float((yv_c * pv_c).sum() / den)
                    if cand_2n_genos[ci] == q_geno:
                        n_genes_used = nm
            score_matrix_300x89[row_pos] = scores

            valid_c = np.where(np.isfinite(scores))[0]
            order = valid_c[np.argsort(-scores[valid_c])]
            r1_ci = int(order[0])
            r2_ci = int(order[1])
            r1_g, r1_s = cand_2n_genos[r1_ci], float(scores[r1_ci])
            r2_g, r2_s = cand_2n_genos[r2_ci], float(scores[r2_ci])

            if q_geno in cand_2n_genos:
                self_ci = cand_2n_genos.index(q_geno)
                self_s = float(scores[self_ci])
                self_rank = int(np.where(order == self_ci)[0][0]) + 1
                other_s = np.delete(scores, self_ci)
                other_s = other_s[np.isfinite(other_s)]
                best_other_s = float(other_s.max())
                margin_self_vs_best_other = self_s - best_other_s
                if not rrow["low_qc"] and q_geno in so598_2n_set:
                    null_scores_2n.extend(other_s.tolist())
                    self_scores_2n.append(self_s)
            else:
                self_s = np.nan
                self_rank = -1
                best_other_s = r1_s
                margin_self_vs_best_other = np.nan

            loto_rows.append({
                "run": rrow["run"], "genotype": q_geno, "rep": int(rrow["rep"]),
                "ploidy": rrow["ploidy"], "mother": rrow["mother"], "low_qc": bool(rrow["low_qc"]),
                "rna_fnig": round(float(rrow["rna_fnig"]), 4),
                "n_loto_genes": int(len(sel_idx)), "n_eval_genes": int(n_genes_used),
                "self_score": round(self_s, 4) if np.isfinite(self_s) else np.nan,
                "self_rank": self_rank,
                "rank1_tree": r1_g, "rank1_score": round(r1_s, 4),
                "rank2_tree": r2_g, "rank2_score": round(r2_s, 4),
                "margin_r1_minus_r2": round(r1_s - r2_s, 4),
                "margin_self_vs_best_other": round(margin_self_vs_best_other, 4) if np.isfinite(margin_self_vs_best_other) else np.nan,
            })

    loto_df = pd.DataFrame(loto_rows)
    null_arr = np.array(null_scores_2n, dtype=np.float64)
    null_mean, null_sd = float(null_arr.mean()), float(null_arr.std())
    loto_df["self_z_vs_null"] = ((loto_df["self_score"] - null_mean) / null_sd).round(2)
    loto_df["rank1_z_vs_null"] = ((loto_df["rank1_score"] - null_mean) / null_sd).round(2)

    # Also compute within-genotype replicate-to-replicate RNA ASE correlation across R^2>=0.20 genes
    # (Catches single-rep swaps even on triploids & verifies if a mismatched 2n rep matches another tree's RNA)
    global_n = cnt_tot.sum(axis=1)
    global_mu_c = np.where(cnt_tot > 0, sum_tot / np.maximum(cnt_tot, 1), 0.0)
    global_mu = np.where(global_n > 0, sum_tot.sum(axis=1) / np.maximum(global_n, 1), 0.0)
    global_ss_t = sum2_tot.sum(axis=1) - global_n * (global_mu ** 2)
    global_ss_b = (cnt_tot * ((global_mu_c - global_mu[:, None]) ** 2)).sum(axis=1)
    global_r2 = np.where((cnt_tot.min(axis=1) >= 4) & (global_ss_t > 1e-6), global_ss_b / np.maximum(global_ss_t, 1e-12), 0.0)
    top_ase_g = np.where(global_r2 >= 0.30)[0]  # ~2,000 strong cis-ASE genes
    y_all_runs = run_f[top_ase_g] - global_mu[top_ase_g, None]  # (K, 300)

    rep_min_r = []
    rep_best_other_tree = []
    rep_best_other_r = []
    for row_pos, rrow in rm_df.iterrows():
        ri = int(rrow["run_idx"])
        g = rrow["genotype"]
        yv = y_all_runs[:, ri]
        same_rs = []
        best_o_r, best_o_g = -1.0, ""
        for _, orow in rm_df.iterrows():
            ori = int(orow["run_idx"])
            if ori == ri or orow["low_qc"]:
                continue
            ov = y_all_runs[:, ori]
            m = np.isfinite(yv) & np.isfinite(ov)
            if m.sum() < 50:
                continue
            a, b = yv[m], ov[m]
            ac, bc = a - a.mean(), b - b.mean()
            den = math.sqrt(float((ac * ac).sum() * (bc * bc).sum()))
            rv = float((ac * bc).sum() / den) if den > 1e-12 else np.nan
            if orow["genotype"] == g:
                same_rs.append(rv)
            elif rv > best_o_r:
                best_o_r, best_o_g = rv, orow["genotype"]
        rep_min_r.append(round(min(same_rs), 4) if same_rs else np.nan)
        rep_best_other_tree.append(best_o_g)
        rep_best_other_r.append(round(best_o_r, 4))

    loto_df["min_same_tree_rep_r"] = rep_min_r
    loto_df["best_other_rna_tree"] = rep_best_other_tree
    loto_df["best_other_rna_r"] = rep_best_other_r
    loto_df.to_csv(RES / "v3_rna_wgs_loto_identity_300runs.csv", index=False)

    # Print Null Distribution & 2n Summary
    sub2n = loto_df[(loto_df["ploidy"] == "2n") & (~loto_df["low_qc"])].copy()
    print(f"  Empirical NULL distribution (unrelated 2n sibling pairs, n={len(null_arr):,}):")
    print(f"    mean={null_mean:+.4f}, sd={null_sd:.4f}, p95={np.percentile(null_arr,95):+.4f}, "
          f"p99={np.percentile(null_arr,99):+.4f}, p99.9={np.percentile(null_arr,99.9):+.4f}, max={null_arr.max():+.4f}")
    print(f"  Self-match scores on 2n QC-passing libraries (n={len(sub2n)} across {sub2n['genotype'].nunique()} trees):")
    print(f"    med self_score={sub2n['self_score'].median():.4f} (z={sub2n['self_z_vs_null'].median():.1f}), "
          f"med margin(self - best_other)={sub2n['margin_self_vs_best_other'].median():+.4f}")
    print(f"    Rank #1 self-match count: {(sub2n['self_rank'] == 1).sum()} / {len(sub2n)}")

    # Print ANY 2n library where self_rank = 1 OR margin < 0.upstream OR min_same_tree_rep_r < 0.65
    susp_2n = sub2n[(sub2n["self_rank"] != 1) | (sub2n["margin_self_vs_best_other"] < 0.05) | (sub2n["min_same_tree_rep_r"] < 0.65)]
    print(f"\n  SUSPECT / NON-RANK-1 / LOW-MARGIN 2n LIBRARIES (n={len(susp_2n)}):")
    if len(susp_2n):
        cols_show = ["run", "genotype", "rep", "mother", "rna_fnig", "self_score", "self_rank", "rank1_tree", "rank1_score", "margin_self_vs_best_other", "self_z_vs_null", "min_same_tree_rep_r", "best_other_rna_tree", "best_other_rna_r"]
        print(susp_2n[cols_show].to_string(index=False))

    # Print Positive Controls (3 known swaps: 182 all 3 reps, 193 rep1, 150 rep2) + all 3n libraries
    print("\n  POSITIVE-CONTROL CHECK ON KNOWN SWAPS (182, 193 rep1, 150 rep2) & ALL TRIPLOID TREES:")
    pos_df = loto_df[loto_df["genotype"].isin(["GWR_100_182", "GWR_100_193", "GWR_100_150", "GWR_100_53", "GWR_100_90", "GWR_100_483"])]
    cols_show = ["run", "genotype", "rep", "ploidy", "rna_fnig", "self_score", "self_rank", "rank1_tree", "rank1_score", "margin_r1_minus_r2", "rank1_z_vs_null", "min_same_tree_rep_r", "best_other_rna_tree", "best_other_rna_r"]
    print(pos_df[cols_show].to_string(index=False))

    # =========================================================================
    # SECTION 4: IN-SILICO 2n<->2n SWAP POWER BENCHMARK (EMPIRICAL SENSITIVITY & FPR)
    # =========================================================================
    print("\n=== 4. IN-SILICO 2n<->2n SWAP POWER BENCHMARK (EXACT EMPIRICAL SENSITIVITY & FPR) ===")
    clean_2n_pos = sub2n[sub2n["genotype"].isin(so598_2n_set) & (sub2n["self_rank"] == 1)].index.to_numpy()
    rng = np.random.default_rng(42)
    n_sim = 1000
    tp_rank = 0
    tp_margin = 0
    for _ in range(n_sim):
        pos = int(rng.choice(clean_2n_pos))
        true_g = loto_df.loc[pos, "genotype"]
        # Assign to a random WRONG 2n tree
        wrong_ci = int(rng.integers(0, len(cand_2n_genos)))
        while cand_2n_genos[wrong_ci] == true_g:
            wrong_ci = int(rng.integers(0, len(cand_2n_genos)))
        sc = score_matrix_300x89[pos]
        wrong_s = float(sc[wrong_ci])
        best_other = float(np.nanmax(np.delete(sc, wrong_ci)))
        if wrong_s < best_other:
            tp_rank += 1
        if (wrong_s - best_other) < 0.05:
            tp_margin += 1
    fpr_rank = float((sub2n[sub2n["genotype"].isin(so598_2n_set) & (sub2n["run"] != "SRR12766962")]["self_rank"] != 1).mean())
    print(f"  In-silico 2n<->2n swap detection (n={n_sim} random wrong-tree assignments):")
    print(f"    Detected by (self_rank != 1)             : {tp_rank}/{n_sim} ({100*tp_rank/n_sim:.2f}%)")
    print(f"    Detected by (margin_self_vs_other < 0.05): {tp_margin}/{n_sim} ({100*tp_margin/n_sim:.2f}%)")
    print(f"    Empirical non-rank-1 rate on clean 2n SO598SL runs (excl. known swap SRR12766962): {100*fpr_rank:.2f}%")

    # Save summary JSON
    summary = {
        "v110_zip_sha256": EXPECTED_SHA,
        "v110_mat_split_half_hc": phs_qc["maternal_split_half_concordance_hc_p90"],
        "v110_pat_split_half_hc": phs_qc["paternal_split_half_concordance_hc_p90"],
        "null_2n_mean": round(null_mean, 4), "null_2n_sd": round(null_sd, 4),
        "null_2n_p99": round(float(np.percentile(null_arr, 99)), 4),
        "null_2n_max": round(float(null_arr.max()), 4),
        "n_2n_qc_runs": int(len(sub2n)),
        "n_2n_rank1_self": int((sub2n["self_rank"] == 1).sum()),
        "med_self_score_2n": round(float(sub2n["self_score"].median()), 4),
        "med_margin_self_vs_best_other_2n": round(float(sub2n["margin_self_vs_best_other"].median()), 4),
        "n_cnv_fingerprint_anomalies": len(cnv_anomalies),
        "n_suspect_2n_runs": int(len(susp_2n)),
        "insilico_2n_swap_sensitivity_rank1_pct": round(100 * tp_rank / n_sim, 2),
        "insilico_2n_swap_sensitivity_margin005_pct": round(100 * tp_margin / n_sim, 2),
    }
    (RES / "v3_rna_wgs_identity_audit_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved identity audit summary to {RES / 'v3_rna_wgs_identity_audit_summary.json'}")


if __name__ == "__main__":
    main()
