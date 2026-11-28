"""Comprehensive synthetic & adversarial unit test suite for CODE6_CERES_Populus_Haplotype_Phasing_v1.0.0.
Tests:
  1. extract_testcross_snps.py: depth caps, allele balance, INDEL +/-50bp exclusion, N-mask enforcement, >=100bp spacing
  2. aggregate_nmask_wgs_cnv.py: 2-pass diploid normalization under multi-CNV trees & recurrent CNV hotspots
  3. phase_fullsib_haplotypes.py (Stress Test A - EXTREME low depth 0.008x-0.068x + 3-Mb desert + 5% paralogs + CN=1/CN=3 + AMBIG mother)
  4. phase_fullsib_haplotypes.py (Stress Test B - Realistic HISAT2 N-masked depth 0.04x-0.28x)
  5. Zero-leakage test: corrupt CN=1/CN=3/AMBIG trees' data and prove diploid SNP phases (snp_llr) are bit-for-bit IDENTICAL!
  6. CN=3 paternal 3-state zygosity classification accuracy (2xP1 vs 2xP2 vs P1+P2)
"""
from __future__ import annotations

import gzip
import json
import math
import random
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

CODE6_SCRIPTS = Path(__file__).resolve().parent.parent / "src" / "phasing"
sys.path.insert(0, str(CODE6_SCRIPTS))

import aggregate_nmask_wgs_cnv as agg_mod
import phase_fullsib_haplotypes as phs_mod


def test_extract_testcross_snps() -> None:
    print("\n=== TEST 1: extract_testcross_snps.py (filters, N-mask, INDEL, spacing) ===")
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        (tmp / "snps").mkdir()
        (tmp / "indels").mkdir()
        out_dir = tmp / "out"

        # Build tiny 19-chr reference (chr 1 = 5000 bp, chr 2..19 = 1000 bp)
        unmask_fa = tmp / "unmask.fa"
        nmask_fa = tmp / "nmask.fa"
        # Put 'N' at selected positions on chr 1 (except pos 2500 which is NOT N-masked to test rejection!)
        nmask_pos_chr1 = {200, 250, 500, 700, 900, 1200, 1500, 1800, 2100}
        with unmask_fa.open("w", newline="\n") as fu, nmask_fa.open("w", newline="\n") as fn:
            for c in range(1, 20):
                L = 5000 if c == 1 else 1000
                seq_u = ["A"] * L
                seq_n = ["A"] * L
                if c == 1:
                    for p in nmask_pos_chr1:
                        seq_n[p - 1] = "N"
                    # Also mask pos 3000 for wgs_diag
                    seq_n[2999] = "N"
                fu.write(f">{c}\n{''.join(seq_u)}\n")
                fn.write(f">{c}\n{''.join(seq_n)}\n")

        # INDEL at chr 1 pos 520 (within 50 bp of pos 500 -> pos 500 MUST be excluded!)
        for c in range(1, 20):
            (tmp / "indels" / f"indels_chr{c}.tsv").write_text(
                "1\t520\tAT\tA\t50\n" if c == 1 else "", encoding="utf-8"
            )
            # Candidate SNPs on chr 1:
            # 200: clean MAT het (598=10,10; 361=12,0) -> KEEP
            # 250: clean MAT het but only 50 bp from 200 (<100 bp spacing) -> DROP spacing
            # 500: clean MAT het but 20 bp from INDEL at 520 -> DROP indel
            # 700: 598 collapsed paralog DP=80 (>45 cap!) -> DROP depth cap
            # 900: 598 skewed AB (20,2 -> minor<4, ab<0.25) -> DROP AB
            # 1200: clean PAT het (598=16,0; 361=8,8) -> KEEP
            # 1500: clean MAT het (598=8,7; 361=0,10 -> shared=C, unique=A=REF!) -> KEEP (ref_match='U')
            # 1800: clean PAT het (598=0,15; 361=6,7 -> shared=G, unique=A=REF!) -> KEEP (ref_match='U')
            # 2100: 361 has minor contamination (598=8,8; 361=10,2 -> purity=0.83<0.98) -> DROP
            # 2500: clean MAT het but NOT N-masked in nmask.fa! -> DROP not_nmasked
            if c == 1:
                lines = [
                    "1\t200\tA\tG\t60\t10,10\t12,0\t12,0\n",
                    "1\t250\tA\tG\t60\t10,10\t12,0\t12,0\n",
                    "1\t500\tA\tG\t60\t10,10\t12,0\t12,0\n",
                    "1\t700\tA\tG\t60\t40,40\t12,0\t12,0\n",
                    "1\t900\tA\tG\t60\t20,2\t12,0\t12,0\n",
                    "1\t1200\tA\tT\t60\t16,0\t12,0\t8,8\n",
                    "1\t1500\tA\tC\t60\t8,7\t10,0\t0,10\n",
                    "1\t1800\tA\tG\t60\t0,15\t10,0\t6,7\n",
                    "1\t2100\tA\tG\t60\t8,8\t10,0\t10,2\n",
                    "1\t2500\tA\tG\t60\t10,10\t12,0\t12,0\n",
                ]
                (tmp / "snps" / "snps_chr1.tsv").write_text("".join(lines), encoding="utf-8")
            else:
                (tmp / "snps" / f"snps_chr{c}.tsv").write_text("", encoding="utf-8")

        wgs_diag = tmp / "wgs_diag.tsv.gz"
        with gzip.open(wgs_diag, "wt", newline="\n") as fh:
            fh.write("chrom\tpos\tref\tdelt_base\tnig_base\tref_match\n")
            fh.write("1\t3000\tA\tA\tC\tD\n")

        # Run script (expect non-zero exit because tiny synthetic has <100k SNPs, but QC JSON & outputs are written!)
        proc = subprocess.run(
            [
                sys.executable, str(CODE6_SCRIPTS / "extract_testcross_snps.py"),
                "--unmasked-fasta", str(unmask_fa),
                "--nmask-fasta", str(nmask_fa),
                "--wgs-diag-snps-gz", str(wgs_diag),
                "--snp-tsv-dir", str(tmp / "snps"),
                "--indel-tsv-dir", str(tmp / "indels"),
                "--out-dir", str(out_dir),
            ],
            capture_output=True, text=True,
        )
        qc = json.loads((out_dir / "testcross_snps_qc.json").read_text())
        mat_rows = gzip.open(out_dir / "mat_testcross_snps.tsv.gz", "rt").read().splitlines()[1:]
        pat_rows = gzip.open(out_dir / "pat_testcross_snps.tsv.gz", "rt").read().splitlines()[1:]
        mat_pos = [int(r.split("\t")[2]) for r in mat_rows]
        pat_pos = [int(r.split("\t")[2]) for r in pat_rows]
        assert mat_pos == [200, 1500], f"Unexpected mat_pos: {mat_pos}"
        assert pat_pos == [1200, 1800], f"Unexpected pat_pos: {pat_pos}"
        assert qc["filter_stats"]["mat_dropped_not_nmasked"] == 1
        assert qc["filter_stats"]["mat_dropped_spacing"] == 1
        assert qc["n_wgs_diag_snps_verified_nmasked"] == 1
        # Check ref_match and unique/shared base assignment at pos 1500 (598=A/C, 361=C/C -> unique=A, shared=C, rm=U)
        c1500 = mat_rows[1].split("\t")
        assert (c1500[4], c1500[5], c1500[6]) == ("A", "C", "U"), f"Bad 1500 assignment: {c1500}"
        print(f"  [PASS] extract_testcross_snps.py: mat_pos={mat_pos}, pat_pos={pat_pos}, dropped_not_nmask=1, dropped_spacing=1")


def test_2pass_diploid_normalization() -> None:
    print("\n=== TEST 2: aggregate_nmask_wgs_cnv.py (2-pass diploid normalization) ===")
    rng = random.Random(42)
    genos = [f"T{i:03d}" for i in range(100)]
    # 200 bins of 500 kb on chr 1..4 (50 bins each)
    bins_meta = []
    for c in range(1, 5):
        for b in range(50):
            bins_meta.append((f"{c}:{b}", str(c), b * 500_000, (b + 1) * 500_000))
    n_bins = len(bins_meta)
    # Heterogeneous bin mappability (0.5x to 1.8x) & tree depth (0.5x to 2.5x)
    bin_bias = [rng.uniform(0.5, 1.8) for _ in range(n_bins)]
    raw = {}
    for ti, g in enumerate(genos):
        depth = rng.uniform(500.0, 2500.0)
        counts = []
        for i in range(n_bins):
            true_cn = 1.0
            # Tree 0 has massive 80-bin (40 Mb!) deletion on chr 1-2 to stress sample-level normalization
            if ti == 0 and i < 80:
                true_cn = 0.5
            # Tree 1 has 20-bin CN=3 insertion
            if ti == 1 and 10 <= i < 30:
                true_cn = 1.5
            # Recurrent CN=3 hotspot in 40/100 trees at bins 120..130
            if ti < 40 and 120 <= i < 130:
                true_cn = 1.5
            counts.append(max(1, int(round(depth * bin_bias[i] * true_cn))))
        raw[g] = counts

    rel_cn, dip_mask = agg_mod.normalize_2pass_diploid(genos, bins_meta, raw)
    # Check Tree 0 (40% of genome deleted!): diploid-only norm MUST recover EXACT 0.500!
    t0_del_med = statistics.median(rel_cn["T000"][5:75])
    t1_ins_med = statistics.median(rel_cn["T001"][12:28])
    hot_ins_med = statistics.median(rel_cn["T005"][122:128])
    hot_dip_med = statistics.median(rel_cn["T080"][122:128])
    assert abs(t0_del_med - 0.500) < 0.005, f"Tree 0 DEL biased: {t0_del_med}"
    assert abs(t1_ins_med - 1.500) < 0.005, f"Tree 1 INS biased: {t1_ins_med}"
    assert abs(hot_ins_med - 1.500) < 0.005, f"Hotspot INS biased: {hot_ins_med}"
    assert abs(hot_dip_med - 1.000) < 0.005, f"Hotspot DIP biased: {hot_dip_med}"
    print(f"  [PASS] 2-pass diploid norm: T0_DEL={t0_del_med:.4f}, T1_INS={t1_ins_med:.4f}, "
          f"Hotspot_INS={hot_ins_med:.4f}, Hotspot_DIP={hot_dip_med:.4f}")


def simulate_and_verify_phasing(
    label: str,
    depth_min: float,
    depth_max: float,
    snps_per_mb: int,
    seed: int,
) -> None:
    print(f"\n=== TEST ({label}): depth=[{depth_min:.3f}x, {depth_max:.3f}x], {snps_per_mb} SNPs/Mb ===")
    t0 = time.time()
    rng = random.Random(seed)
    n_trees = 100
    chr_mb = 25.0
    bin_mb = 0.25
    n_bins = int(chr_mb / bin_mb)  # 100 bins
    eps = 0.005
    recomb_rate = 0.06  # 1.5 crossovers per 25 Mb chr

    # 99 SO598SL full-sib trees + 1 AMBIGUOUS mother tree (tree 99)
    is_so598 = [True] * 99 + [False]

    # Log-uniform heterogeneous tree depths (8x range mimicking empirical f1_wgs100.tsv)
    tree_depths = [
        math.exp(rng.uniform(math.log(depth_min), math.log(depth_max)))
        for _ in range(n_trees)
    ]
    # Force tree 0 to be the lowest-depth tree so we explicitly check worst-case tree!
    tree_depths[0] = depth_min

    # Simulate true maternal (M1=1, M2=0) and paternal (P1=1, P2=0) haplotypes with realistic crossovers
    p_xo = 0.5 * (1.0 - math.exp(-2.0 * recomb_rate * bin_mb))
    true_mat = []
    true_pat = []
    for t in range(n_trees):
        m_st = rng.randint(0, 1)
        p_st = rng.randint(0, 1)
        mrow, prow = [], []
        for b in range(n_bins):
            if b > 0 and rng.random() < p_xo:
                m_st = 1 - m_st
            if b > 0 and rng.random() < p_xo:
                p_st = 1 - p_st
            mrow.append(m_st)
            prow.append(p_st)
        true_mat.append(mrow)
        true_pat.append(prow)

    # Inject 10 CN=1 paternal deletions (trees 1..10) and 6 CN=3 paternal insertions (trees 11..16: two 2xP1, two 2xP2, two P1+P2)
    cn_state = [["DIP"] * n_bins for _ in range(n_trees)]
    for t in range(1, 11):
        b0 = rng.randint(5, 55)
        b1 = b0 + rng.randint(12, 30)  # 3-7.5 Mb deletion
        for b in range(b0, min(n_bins, b1)):
            cn_state[t][b] = "PAT_DEL"
        if b0 - 1 >= 0:
            cn_state[t][b0 - 1] = "FLANK"
        if b1 < n_bins:
            cn_state[t][b1] = "FLANK"

    true_cn3_models = {}
    cn3_events = []
    model_cycle = ["2xP1", "2xP2", "P1+P2", "2xP1", "2xP2", "P1+P2"]
    for idx, t in enumerate(range(11, 17)):
        b0 = rng.randint(10, 50)
        b1 = b0 + 20  # 5 Mb insertion
        for b in range(b0, b1):
            cn_state[t][b] = "PAT_INS"
        cn_state[t][b0 - 1] = "FLANK"
        cn_state[t][b1] = "FLANK"
        true_cn3_models[t] = model_cycle[idx]
        cn3_events.append((t, {"genotype": f"T{t:03d}", "chrom": "1", "start0": b0 * 250_000, "end0": b1 * 250_000}))

    # Generate SNPs with a 3-Mb pericentromeric ZERO-SNP desert (bins 44..55 = 11.0-14.0 Mb!) and 5% collapsed paralogs!
    def sim_snps(role: str):
        n_snps = int(chr_mb * snps_per_mb)
        positions = []
        bins_list = []
        true_phase = []  # +1 (unique on H=1) or -1 (unique on H=0) or 0 (paralog!)
        obs_list = []
        pos_cursor = 500
        step = int(25_000_000 / n_snps)
        for s in range(n_snps):
            pos1 = pos_cursor + rng.randint(0, max(1, step // 2))
            pos_cursor += step
            if pos1 >= 25_000_000:
                break
            b = (pos1 - 1) // 250_000
            if 44 <= b <= 55:  # 3-Mb pericentromeric desert!
                continue
            is_paralog = (rng.random() < 0.05)
            ph = 0 if is_paralog else (1 if rng.random() < 0.5 else -1)
            obs = []
            for t in range(n_trees):
                # Poisson read depth at this SNP
                lam = tree_depths[t]
                # Simple Poisson draw
                L_exp = math.exp(-lam)
                dp = 0
                prod = 1.0
                while True:
                    prod *= rng.random()
                    if prod <= L_exp:
                        break
                    dp += 1
                if dp == 0:
                    continue
                st = cn_state[t][b]
                if is_paralog:
                    q = 0.50
                elif not is_so598[t] and role == "maternal":
                    # Ambiguous mother tree: random unrelated maternal genotype
                    q = 0.50 if rng.random() < 0.5 else eps
                elif role == "maternal":
                    has_u = (true_mat[t][b] == 1) if (ph == 1) else (true_mat[t][b] == 0)
                    if not has_u:
                        q = eps
                    elif st == "PAT_DEL":
                        q = 1.0 - eps
                    elif st == "PAT_INS":
                        q = 1.0 / 3.0
                    else:
                        q = 0.5 - 0.5 * eps
                else:  # paternal
                    if st == "PAT_DEL":
                        q = eps  # 0 paternal copies!
                    elif st == "PAT_INS":
                        mod = true_cn3_models[t]
                        if mod == "2xP1":
                            q = (2.0 / 3.0) if ph == 1 else eps
                        elif mod == "2xP2":
                            q = (2.0 / 3.0) if ph == -1 else eps
                        else:  # P1+P2
                            q = 1.0 / 3.0
                    else:
                        has_u = (true_pat[t][b] == 1) if (ph == 1) else (true_pat[t][b] == 0)
                        q = (0.5 - 0.5 * eps) if has_u else eps
                u = sum(1 for _ in range(dp) if rng.random() < q)
                v = dp - u
                obs.append((t, u, v))
            positions.append(pos1)
            bins_list.append(b)
            true_phase.append(ph)
            obs_list.append(obs)
        return positions, bins_list, true_phase, obs_list

    mat_pos, mat_bins, mat_tph, mat_obs = sim_snps("maternal")
    pat_pos, pat_bins, pat_tph, pat_obs = sim_snps("paternal")

    # Run full phasing
    m_res = phs_mod.run_single_parent_phasing(n_trees, n_bins, "maternal", mat_bins, mat_obs, cn_state, is_so598)
    p_res = phs_mod.run_single_parent_phasing(n_trees, n_bins, "paternal", pat_bins, pat_obs, cn_state, is_so598)

    # Evaluate true accuracy against ground truth (allowing global chromosome sign flip)
    def eval_truth(gamma, true_h, role):
        same = diff = 0
        for t in range(99):
            for b in range(n_bins):
                if role == "paternal" and cn_state[t][b] != "DIP":
                    continue
                if (gamma[t][b] >= 0.5) == (true_h[t][b] == 1):
                    same += 1
                else:
                    diff += 1
        flip = diff > same
        ok_all = tot_all = ok_hc = tot_hc = ok_del = tot_del = ok_t0 = tot_t0 = 0
        for t in range(99):
            for b in range(n_bins):
                if role == "paternal" and cn_state[t][b] != "DIP":
                    continue
                p = (1.0 - gamma[t][b]) if flip else gamma[t][b]
                pred = 1 if p >= 0.5 else 0
                truth = true_h[t][b]
                tot_all += 1
                ok_all += int(pred == truth)
                if abs(p - 0.5) >= 0.40:
                    tot_hc += 1
                    ok_hc += int(pred == truth)
                if role == "maternal" and cn_state[t][b] == "PAT_DEL":
                    tot_del += 1
                    ok_del += int(pred == truth)
                if t == 0:
                    tot_t0 += 1
                    ok_t0 += int(pred == truth)
        return {
            "acc_all": ok_all / tot_all,
            "acc_hc": ok_hc / tot_hc if tot_hc else 0.0,
            "hc_frac": tot_hc / tot_all,
            "acc_pat_del": ok_del / tot_del if tot_del else None,
            "acc_lowest_depth_tree0": ok_t0 / tot_t0,
            "flip": flip,
        }

    m_acc = eval_truth(m_res["gamma"], true_mat, "maternal")
    p_acc = eval_truth(p_res["gamma"], true_pat, "paternal")

    # Run independent 50/50 split-half CV
    rm_o = phs_mod.run_single_parent_phasing(n_trees, n_bins, "maternal", mat_bins[0::2], mat_obs[0::2], cn_state, is_so598)
    rm_e = phs_mod.run_single_parent_phasing(n_trees, n_bins, "maternal", mat_bins[1::2], mat_obs[1::2], cn_state, is_so598)
    m_sh = phs_mod.compute_split_half_concordance(rm_o["gamma"], rm_e["gamma"], is_so598, cn_state, "maternal")

    # Test CN=3 paternal 3-state zygosity classification
    zyg_ok = 0
    zyg_wrong = 0
    zyg_details = []
    for ti, ev in cn3_events:
        z = phs_mod.classify_cn3_paternal_zygosity(ti, ev, pat_pos, pat_obs, p_res["snp_llr"], p_res["snp_active"])
        exp_m = true_cn3_models[ti]
        if p_acc["flip"]:
            exp_m = {"2xP1": "2xP2", "2xP2": "2xP1", "P1+P2": "P1+P2"}[exp_m]
        zyg_details.append((ev["genotype"], round(tree_depths[ti], 3), exp_m, z["called_pat_zygosity"], z["p1_u_reads"] + z["p1_s_reads"] + z["p2_u_reads"] + z["p2_s_reads"]))
        if z["called_pat_zygosity"] == exp_m:
            zyg_ok += 1
        elif not z["called_pat_zygosity"].startswith("AMBIGUOUS"):
            zyg_wrong += 1

    # ZERO-LEAKAGE PROOF: violently corrupt ALL observations in CN=1, CN=3, FLANK, and AMBIG tree 99,
    # re-run maternal phasing, and prove diploid-learned snp_llr AND purely diploid trees' gamma are BIT-FOR-BIT IDENTICAL!
    mat_obs_corrupt = []
    for si, obs in enumerate(mat_obs):
        b = mat_bins[si]
        new_o = []
        for t, u, v in obs:
            if (not is_so598[t]) or cn_state[t][b] != "DIP":
                new_o.append((t, v + 5, u))  # maliciously invert & inflate non-DIP reads!
            else:
                new_o.append((t, u, v))
        mat_obs_corrupt.append(new_o)
    m_res_c = phs_mod.run_single_parent_phasing(n_trees, n_bins, "maternal", mat_bins, mat_obs_corrupt, cn_state, is_so598)
    max_llr_leak = max(abs(a - b) for a, b in zip(m_res["snp_llr"], m_res_c["snp_llr"]))
    # Purely diploid trees (no CNVs on chr) must also have bit-for-bit identical gamma!
    pure_dip_trees = [t for t in range(99) if all(cn_state[t][b] == "DIP" for b in range(n_bins))]
    max_dip_gamma_leak = max(
        abs(m_res["gamma"][t][b] - m_res_c["gamma"][t][b])
        for t in pure_dip_trees for b in range(n_bins)
    )

    elapsed = time.time() - t0
    print(f"  Elapsed: {elapsed:.2f}s (1 chr incl. split-half + zero-leakage check)")
    print(f"  Maternal truth acc : ALL={m_acc['acc_all']:.4f}, HC(P>=0.9)={m_acc['acc_hc']:.4f} (cov={m_acc['hc_frac']:.3f}), "
          f"Inside PAT_DEL={m_acc['acc_pat_del']:.4f}, Lowest-depth tree0={m_acc['acc_lowest_depth_tree0']:.4f}")
    print(f"  Maternal split-half: ALL={m_sh['concordance_all_bins']}, HC={m_sh['concordance_hc_p90_bins']}, "
          f"PAT_DEL={m_sh['concordance_inside_pat_del']}, paralogs_rej={m_res['n_paralog_rejected']}")
    print(f"  Paternal truth acc : ALL={p_acc['acc_all']:.4f}, HC(P>=0.9)={p_acc['acc_hc']:.4f} (cov={p_acc['hc_frac']:.3f}), "
          f"Lowest-depth tree0={p_acc['acc_lowest_depth_tree0']:.4f}")
    print(f"  CN=3 paternal zygosity: correct={zyg_ok}/{len(cn3_events)}, wrong={zyg_wrong} | {zyg_details}")
    print(f"  ZERO-LEAKAGE CHECK : max |Delta snp_llr|={max_llr_leak:.2e}, max |Delta pure-DIP gamma|={max_dip_gamma_leak:.2e}")

    min_hc = 0.985 if depth_max < 0.10 else 0.995
    min_sh = 0.975 if depth_max < 0.10 else 0.992
    assert m_acc["acc_hc"] >= min_hc, f"Maternal HC accuracy too low: {m_acc}"
    assert m_acc["acc_pat_del"] >= 0.985, f"Maternal PAT_DEL accuracy too low: {m_acc}"
    assert p_acc["acc_hc"] >= min_hc, f"Paternal HC accuracy too low: {p_acc}"
    assert m_sh["concordance_hc_p90_bins"] >= min_sh, f"Split-half HC too low: {m_sh}"
    assert max_llr_leak == 0.0 and max_dip_gamma_leak == 0.0, f"DATA LEAKAGE DETECTED! {max_llr_leak}, {max_dip_gamma_leak}"
    assert zyg_wrong == 0 and zyg_ok >= (5 if depth_max < 0.10 else 6), f"CN=3 zygosity error: {zyg_details}"
    print(f"  [PASS] {label} PASSED ALL ASSERTIONS (ZERO-LEAKAGE EXACT 0.00e+00)!")


if __name__ == "__main__":
    test_extract_testcross_snps()
    test_2pass_diploid_normalization()
    # Stress Test A: EXTREME low-depth worst-case (0.008x-0.068x, 1500 SNPs/Mb + 3-Mb desert + 5% paralogs!)
    simulate_and_verify_phasing("STRESS-A EXTREME 0.03x + 3Mb desert + 5% paralogs", 0.008, 0.068, 1500, seed=101)
    # Stress Test B: Realistic HISAT2 N-masked depth (0.04x-0.28x, 2000 SNPs/Mb + 3-Mb desert + 5% paralogs!)
    simulate_and_verify_phasing("STRESS-B HISAT2 0.12x + 3Mb desert + 5% paralogs", 0.040, 0.280, 2000, seed=202)
    print("\nALL CODE6 UNIT, ADVERSARIAL & ZERO-LEAKAGE TESTS PASSED 100%!")
