"""Full-sib 4-haplotype phasing (maternal SO598SL M1/M2 and paternal SO361SL P1/P2) across 100 F1
Populus trees and 19 chromosomes using low-pass N-masked WGS pseudo-testcross SNPs.

Pure Python >=3.8 standard library implementation (zero external package dependencies on HPC!).

Key methodological & statistical safeguards:
1) STRICT ZERO DATA LEAKAGE: SNP coupling/repulsion phases p_s in {+1, -1} are learned EXCLUSIVELY
   from confirmed SO598SL diploid siblings (cn_state == 'DIP' outside +/-250 kb CNV flanks).
   CN=1 deletions, CN=3 insertions, other CNVs, and ambiguous-mother trees (GWR_100_90) NEVER
   contribute to spectral initialization or M-step SNP phase estimation.
2) EXACT LEAVE-ONE-TREE-OUT (LOTO) E-STEP: When computing emission likelihoods for diploid tree t
   at SNP s, tree t's own M-step contribution is subtracted (LLR_{s,-t} = LLR_s - contrib_{s,t}),
   mathematically eliminating EM self-locking / overfitting at low WGS depth.
3) AUTOMATIC 3-HYPOTHESIS PARALOG FILTER: Every SNP is evaluated under p_s=+1, p_s=-1, and a
   collapsed-paralog/artifact model where BOTH haplotypes carry the unique allele at rate 0.50;
   sites favoring the paralog model (L_both > max(L_pos, L_neg) + 2.0) are automatically rejected.
4) EXACT CN-AWARE BINOMIAL EMISSIONS + 2-STATE FORWARD-BACKWARD HMM:
   - Maternal phasing uses exact copy-number-specific unique-allele rates (DIP: 0.4975 vs 0.005;
     PAT_DEL: 0.995 vs 0.005; PAT_INS: 1/3 vs 0.005), cleanly phasing maternal haplotypes even
     directly inside paternal CN=1 deletions and CN=3 insertions.
   - Paternal phasing masks PAT_DEL/PAT_INS neutrally during diploid HMM phasing, verifies near-zero
     paternal unique-allele rate inside PAT_DEL as an independent negative control, and then scores
     every CN=3 paternal insertion under an exact 3-state zygosity model (2xP1 vs 2xP2 vs P1+P2)!
5) HONEST 50/50 ODD-VS-EVEN SNP SPLIT-HALF CROSS-VALIDATION: Runs the entire phasing pipeline
   independently from scratch (separate spectral init + separate LOTO-EM + HMM) on odd vs even
   >=100 bp spaced SNPs (zero shared reads!) on every chromosome for both parents.
"""
from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import json
import math
import os
import statistics
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

MAIN_CHRS = [str(i) for i in range(1, 20)]


def logaddexp(a: float, b: float) -> float:
    if a == -math.inf:
        return b
    if b == -math.inf:
        return a
    if a >= b:
        return a + math.log1p(math.exp(b - a))
    return b + math.log1p(math.exp(a - b))


def sigmoid(x: float) -> float:
    if x >= 35.0:
        return 1.0 - 1e-15
    if x <= -35.0:
        return 1e-15
    return 1.0 / (1.0 + math.exp(-x))


def make_ll_fn(q: float):
    lq = math.log(q)
    l1q = math.log(1.0 - q)
    return lq, l1q


def power_iteration_symmetric(mat: list[list[float]], n: int, max_iter: int = 80) -> tuple[list[float], float]:
    """Deterministic leading eigenvector of an n x n symmetric matrix (pure Python stdlib)."""
    if n <= 1:
        return [1.0] * n, 0.0

    best_v: list[float] | None = None
    best_lam = -math.inf

    # 3 deterministic orthogonal-ish starting vectors prevent slow convergence on near-tied modes
    starts = [
        [math.cos((i + 1) * 1.6180339887) for i in range(n)],
        [math.sin((i + 1) * 2.7182818284) for i in range(n)],
        [1.0 if (i % 2 == 0) else -1.0 for i in range(n)],
    ]
    for v0 in starts:
        norm = math.sqrt(sum(x * x for x in v0))
        if norm == 0.0:
            continue
        v = [x / norm for x in v0]
        lam = 0.0
        for _ in range(max_iter):
            w = [0.0] * n
            for i in range(n):
                row = mat[i]
                s = 0.0
                for j in range(n):
                    s += row[j] * v[j]
                w[i] = s
            wnorm = math.sqrt(sum(x * x for x in w))
            if wnorm < 1e-12:
                lam = 0.0
                break
            v_new = [x / wnorm for x in w]
            # Rayleigh quotient
            lam_new = sum(v_new[i] * w[i] for i in range(n))
            diff = sum((v_new[i] - v[i]) ** 2 for i in range(n))
            v = v_new
            lam = lam_new
            if diff < 1e-12:
                break
        if lam > best_lam:
            best_lam = lam
            best_v = v

    if best_v is None:
        return [1.0 / math.sqrt(n)] * n, 0.0
    return best_v, best_lam


def spectral_partition_window(
    n_trees: int,
    snp_obs_list: list[list[tuple[int, int, int]]],
    learn_ok_window: list[bool],
) -> tuple[list[float] | None, int, float]:
    """Build double-centered signed tree-tree co-occurrence matrix over learn_ok trees in a window
    and return its leading eigenvector (length n_trees; 0.0 for non-learn trees), edge count, and SNR.
    """
    active_trees = [t for t in range(n_trees) if learn_ok_window[t]]
    m = len(active_trees)
    if m < 10:
        return None, 0, 0.0
    t_to_local = {t: idx for idx, t in enumerate(active_trees)}

    A = [[0.0] * m for _ in range(m)]
    pos_edges = 0
    for obs in snp_obs_list:
        u_loc: list[int] = []
        s_loc: list[int] = []
        for t, u, v in obs:
            li = t_to_local.get(t)
            if li is None:
                continue
            if u >= 1:
                u_loc.append(li)
            elif v >= 1:
                s_loc.append(li)
        n_cov = len(u_loc) + len(s_loc)
        if len(u_loc) < 2 or n_cov < 3:
            continue
        # Reject obvious paralogous SNPs where >70% of covered trees show 'unique'
        if len(u_loc) > 0.70 * n_cov and len(u_loc) >= 4:
            continue
        # Cap weight of very high-depth SNPs so no repeat dominates the window
        w_pos = 4.0 if len(u_loc) <= 20 else 80.0 / len(u_loc)
        w_neg = 0.5 if len(u_loc) <= 20 else 10.0 / len(u_loc)
        nu = len(u_loc)
        for a_i in range(nu):
            ia = u_loc[a_i]
            row_a = A[ia]
            for b_i in range(a_i + 1, nu):
                ib = u_loc[b_i]
                row_a[ib] += w_pos
                A[ib][ia] += w_pos
                pos_edges += 1
            for jb in s_loc:
                row_a[jb] -= w_neg
                A[jb][ia] -= w_neg

    if pos_edges < 30:
        return None, pos_edges, 0.0

    # Degree-corrected symmetric normalization (D^{-1/2} A D^{-1/2}) handles 8x heterogeneous
    # F1 WGS sequencing depths (370k - 2.97M reads/tree) so high-depth trees cannot dominate,
    # followed by double-centering to orthogonalize out the constant mode.
    deg = [sum(abs(x) for x in row) for row in A]
    inv_sqrt_d = [1.0 / math.sqrt(d) if d > 1e-9 else 0.0 for d in deg]
    for i in range(m):
        di = inv_sqrt_d[i]
        row = A[i]
        for j in range(m):
            row[j] = row[j] * di * inv_sqrt_d[j]

    row_means = [sum(row) / m for row in A]
    grand_mean = sum(row_means) / m
    for i in range(m):
        ri = row_means[i]
        row = A[i]
        for j in range(m):
            row[j] = row[j] - ri - row_means[j] + grand_mean
        row[i] = 0.0

    v_loc, lam = power_iteration_symmetric(A, m)
    if lam <= 0.0:
        return None, pos_edges, 0.0

    # Frobenius norm proxy for spectral SNR
    frob2 = sum(A[i][j] * A[i][j] for i in range(m) for j in range(m))
    snr = (lam * lam) / frob2 if frob2 > 0 else 0.0

    out = [0.0] * n_trees
    for li, t in enumerate(active_trees):
        out[t] = v_loc[li]
    return out, pos_edges, snr


def forward_backward_and_viterbi(
    e_pos: list[float],
    e_neg: list[float],
    p_trans: float,
    compute_viterbi: bool = False,
) -> tuple[list[float], list[int] | None, int]:
    """Exact log-space 2-state Forward-Backward HMM (state 0 = -1, state 1 = +1)."""
    B = len(e_pos)
    if B == 0:
        return [], ([] if compute_viterbi else None), 0
    log_stay = math.log(1.0 - p_trans)
    log_sw = math.log(p_trans)
    log_half = math.log(0.5)

    a0 = [0.0] * B
    a1 = [0.0] * B
    a0[0] = log_half + e_neg[0]
    a1[0] = log_half + e_pos[0]
    for b in range(1, B):
        p0 = logaddexp(a0[b - 1] + log_stay, a1[b - 1] + log_sw)
        p1 = logaddexp(a0[b - 1] + log_sw, a1[b - 1] + log_stay)
        m = p0 if p0 >= p1 else p1
        a0[b] = (p0 - m) + e_neg[b]
        a1[b] = (p1 - m) + e_pos[b]

    b0 = [0.0] * B
    b1 = [0.0] * B
    for b in range(B - 2, -1, -1):
        n0 = b0[b + 1] + e_neg[b + 1]
        n1 = b1[b + 1] + e_pos[b + 1]
        q0 = logaddexp(log_stay + n0, log_sw + n1)
        q1 = logaddexp(log_sw + n0, log_stay + n1)
        m = q0 if q0 >= q1 else q1
        b0[b] = q0 - m
        b1[b] = q1 - m

    gamma = [sigmoid((a1[b] + b1[b]) - (a0[b] + b0[b])) for b in range(B)]

    if not compute_viterbi:
        return gamma, None, 0

    # Viterbi decoding
    v0 = log_half + e_neg[0]
    v1 = log_half + e_pos[0]
    bp0 = [0] * B
    bp1 = [0] * B
    for b in range(1, B):
        s00 = v0 + log_stay
        s10 = v1 + log_sw
        if s00 >= s10:
            nv0, bp0[b] = s00 + e_neg[b], 0
        else:
            nv0, bp0[b] = s10 + e_neg[b], 1

        s01 = v0 + log_sw
        s11 = v1 + log_stay
        if s01 >= s11:
            nv1, bp1[b] = s01 + e_pos[b], 0
        else:
            nv1, bp1[b] = s11 + e_pos[b], 1
        v0, v1 = nv0, nv1

    path = [0] * B
    path[B - 1] = 1 if v1 >= v0 else 0
    for b in range(B - 2, -1, -1):
        path[b] = bp1[b + 1] if path[b + 1] == 1 else bp0[b + 1]
    n_xo = sum(1 for b in range(1, B) if path[b] != path[b - 1])
    return gamma, path, n_xo


def run_single_parent_phasing(
    n_trees: int,
    n_bins: int,
    parent_role: str,  # "maternal" or "paternal"
    snp_bins: list[int],
    snp_obs: list[list[tuple[int, int, int]]],
    cn_state: list[list[str]],  # [t][b] in {"DIP", "PAT_DEL", "PAT_INS", "FLANK", "OTHER_CNV"}
    is_learn: list[bool],  # True ONLY for confirmed 2n SO598SL diploid learning trees!
    tree_ploidy: list[str] | None = None,  # "2n", "3n_1M2P", "3n_2M1P", "OTHER_PLOIDY"
    bin_size_mb: float = 0.25,
    recomb_rate_per_mb: float = 0.06,
    eps: float = 0.005,
    max_iter: int = 12,
    bin_llr_cap: float = 40.0,
) -> dict:
    """Core zero-leakage spectral-init + LOTO-EM + 2-state Forward-Backward phasing engine.

    Phase 1 learns SNP phases STRICTLY from 2n confirmed SO598SL diploid bins (is_learn[t] & DIP).
    Phase 2 freezes SNP phases and scores all trees using ploidy- and CN-exact binomial emissions:
      - 2n: maternal (DIP/FLANK=0.4975, PAT_DEL=0.995, PAT_INS=1/3); paternal (DIP=0.4975, else neutral)
      - 3n_1M2P (1M+2P paternal triploid): maternal scored genome-wide with q=1/3 (1/4 in PAT_INS, 0.4975 in PAT_DEL); paternal neutral (NA)
      - 3n_2M1P (2M+1P maternal triploid): maternal neutral (NA); paternal scored genome-wide with q=1/3 (neutral/bridged inside PAT_DEL)
    """
    pl_arr = tree_ploidy if tree_ploidy is not None else ["2n"] * n_trees
    learn_ok = [
        [is_learn[t] and cn_state[t][b] == "DIP" for b in range(n_bins)]
        for t in range(n_trees)
    ]

    # Group SNP indices by bin
    snps_in_bin: list[list[int]] = [[] for _ in range(n_bins)]
    for si, b in enumerate(snp_bins):
        if 0 <= b < n_bins:
            snps_in_bin[b].append(si)

    # 1. Overlapping 4-Mb (16-bin) windows stepped by 1 Mb (4 bins) -> independent spectral bisection + sign alignment
    win_bins = max(4, int(round(4.0 / bin_size_mb)))
    step_bins = max(1, int(round(1.0 / bin_size_mb)))
    win_starts = list(range(0, max(1, n_bins - win_bins + 1), step_bins))
    if not win_starts or win_starts[-1] + win_bins < n_bins:
        win_starts.append(max(0, n_bins - win_bins))

    win_results: list[tuple[int, int, list[float], int, float]] = []
    for ws in win_starts:
        we = min(n_bins, ws + win_bins)
        w_obs: list[list[tuple[int, int, int]]] = []
        for b in range(ws, we):
            for si in snps_in_bin[b]:
                # STRICT ZERO LEAKAGE: filter to learn_ok[t][b] (confirmed SO598SL DIP) BEFORE spectral init!
                f_obs = [(t, u, v) for t, u, v in snp_obs[si] if learn_ok[t][b]]
                if len(f_obs) >= 2:
                    w_obs.append(f_obs)
        # A tree is learn_ok in window if >=75% of its bins in the window are learn_ok
        w_len = we - ws
        ok_w = [sum(1 for b in range(ws, we) if learn_ok[t][b]) >= max(1, int(0.75 * w_len)) for t in range(n_trees)]
        vec, nedges, snr = spectral_partition_window(n_trees, w_obs, ok_w)
        if vec is not None:
            win_results.append((ws, we, vec, nedges, snr))

    if not win_results:
        # Extreme fallback (should never happen on real Populus chr)
        gamma = [[0.5] * n_bins for _ in range(n_trees)]
        return {
            "gamma": gamma,
            "viterbi": [[0] * n_bins for _ in range(n_trees)],
            "n_crossovers": [0] * n_trees,
            "snp_llr": [0.0] * len(snp_bins),
            "snp_active": [False] * len(snp_bins),
            "n_strong_windows": 0,
            "min_adj_window_abs_corr": 0.0,
            "n_paralog_rejected": 0,
            "n_phased_snps_llr3": 0,
            "em_iters": 0,
        }

    # Orient consecutive strong windows unambiguously by signed correlation over shared diploid trees
    oriented_vecs: list[tuple[int, int, list[float]]] = [(win_results[0][0], win_results[0][1], list(win_results[0][2]))]
    adj_corrs: list[float] = []
    for idx in range(1, len(win_results)):
        ws, we, vec, _, _ = win_results[idx]
        prev_vec = oriented_vecs[-1][2]
        dot = 0.0
        n_a = 0.0
        n_b = 0.0
        for t in range(n_trees):
            if prev_vec[t] != 0.0 and vec[t] != 0.0:
                dot += prev_vec[t] * vec[t]
                n_a += prev_vec[t] * prev_vec[t]
                n_b += vec[t] * vec[t]
        corr = dot / math.sqrt(n_a * n_b) if (n_a > 0 and n_b > 0) else 0.0
        adj_corrs.append(abs(corr))
        if corr < 0.0:
            vec = [-x for x in vec]
        oriented_vecs.append((ws, we, vec))

    # Build soft initial posteriors gamma[t][b] in [0.15, 0.85]
    gamma = [[0.5] * n_bins for _ in range(n_trees)]
    for b in range(n_bins):
        # Find all covering windows; if bin sits in a gap, borrow nearest oriented window
        cov = [vec for ws, we, vec in oriented_vecs if ws <= b < we]
        if not cov:
            nearest = min(oriented_vecs, key=lambda x: min(abs(b - x[0]), abs(b - (x[1] - 1))))
            cov = [nearest[2]]
        for t in range(n_trees):
            if not is_learn[t]:
                gamma[t][b] = 0.5
                continue
            s = sum(1.0 if v[t] > 0 else (-1.0 if v[t] < 0 else 0.0) for v in cov)
            if s > 0:
                gamma[t][b] = 0.85
            elif s < 0:
                gamma[t][b] = 0.15
            else:
                gamma[t][b] = 0.5

    # Precompute log-likelihood parameters for each emission state
    q_dip_p, q_dip_n = 0.5 - 0.5 * eps, eps
    lq_dp, l1q_dp = make_ll_fn(q_dip_p)
    lq_dn, l1q_dn = make_ll_fn(q_dip_n)
    lq_del_p, l1q_del_p = make_ll_fn(1.0 - eps)
    lq_ins_p, l1q_ins_p = make_ll_fn(1.0 / 3.0)
    lq_q4_p, l1q_q4_p = make_ll_fn(0.25)

    # Haldane transition probability per bin step
    p_trans = max(1e-5, min(0.25, 0.5 * (1.0 - math.exp(-2.0 * recomb_rate_per_mb * bin_size_mb))))

    # 2. Phase-1 Global Chromosome-Wide LOTO-EM STRICTLY on learn_ok (confirmed SO598SL DIP) observations!
    #    ZERO reads from PAT_DEL, PAT_INS, FLANK, OTHER_CNV, or AMBIGUOUS-mother trees EVER enter Phase 1,
    #    guaranteeing mathematically exact zero leakage (even second-order via HMM transitions!).
    n_snps = len(snp_bins)
    snp_llr = [0.0] * n_snps
    snp_active = [True] * n_snps
    snp_contrib_maps: list[dict[int, float]] = [{} for _ in range(n_snps)]
    n_paralog_rej = 0
    iters_done = 0

    for it in range(max_iter):
        iters_done = it + 1
        e_pos = [[0.0] * n_bins for _ in range(n_trees)]
        e_neg = [[0.0] * n_bins for _ in range(n_trees)]
        n_paralog_rej = 0

        for si in range(n_snps):
            obs = snp_obs[si]
            if not obs:
                snp_llr[si] = 0.0
                snp_active[si] = False
                snp_contrib_maps[si] = {}
                continue
            b = snp_bins[si]

            # M-step strictly on learn_ok (confirmed SO598SL diploid) trees
            l_pos = 0.0
            l_neg = 0.0
            l_both = 0.0
            contribs: list[tuple[int, float]] = []
            n_learn_cov = 0
            for t, u, v in obs:
                if not learn_ok[t][b]:
                    continue
                n_learn_cov += 1
                lp = u * lq_dp + v * l1q_dp
                ln = u * lq_dn + v * l1q_dn
                g = gamma[t][b]
                c_pos = g * lp + (1.0 - g) * ln
                c_neg = (1.0 - g) * lp + g * ln
                l_pos += c_pos
                l_neg += c_neg
                l_both += lp
                contribs.append((t, c_pos - c_neg))

            if n_learn_cov == 0:
                snp_llr[si] = 0.0
                snp_active[si] = False
                snp_contrib_maps[si] = {}
                continue

            best_phased = l_pos if l_pos >= l_neg else l_neg
            if l_both > best_phased + 2.0:
                snp_llr[si] = 0.0
                snp_active[si] = False
                snp_contrib_maps[si] = {}
                n_paralog_rej += 1
                continue

            llr_tot = l_pos - l_neg
            snp_llr[si] = llr_tot
            snp_active[si] = True
            contrib_map = dict(contribs)
            snp_contrib_maps[si] = contrib_map

            # Phase-1 E-step: ONLY learn_ok (DIP) bins receive emissions (with exact LOTO subtraction!)
            for t, u, v in obs:
                if not learn_ok[t][b]:
                    continue
                llr_other = llr_tot - contrib_map.get(t, 0.0)
                if -1.5 < llr_other < 1.5:
                    continue
                pi = sigmoid(llr_other)
                l_pi = math.log(pi)
                l_1pi = math.log(1.0 - pi)
                lp_t = u * lq_dp + v * l1q_dp
                ln_t = u * lq_dn + v * l1q_dn
                ep = logaddexp(l_pi + lp_t, l_1pi + ln_t)
                en = logaddexp(l_1pi + lp_t, l_pi + ln_t)
                m = 0.5 * (ep + en)
                e_pos[t][b] += (ep - m)
                e_neg[t][b] += (en - m)

        # Cap per-bin emission LLR and run exact Forward-Backward HMM per learning tree
        max_delta = 0.0
        new_gamma: list[list[float]] = []
        for t in range(n_trees):
            if not is_learn[t]:
                new_gamma.append([0.5] * n_bins)
                continue
            ep_t = e_pos[t]
            en_t = e_neg[t]
            for b in range(n_bins):
                diff = ep_t[b] - en_t[b]
                if diff > bin_llr_cap:
                    ep_t[b], en_t[b] = 0.5 * bin_llr_cap, -0.5 * bin_llr_cap
                elif diff < -bin_llr_cap:
                    ep_t[b], en_t[b] = -0.5 * bin_llr_cap, 0.5 * bin_llr_cap
            g_t, _, _ = forward_backward_and_viterbi(ep_t, en_t, p_trans, compute_viterbi=False)
            for b in range(n_bins):
                if learn_ok[t][b]:
                    d = abs(g_t[b] - gamma[t][b])
                    if d > max_delta:
                        max_delta = d
            new_gamma.append(g_t)
        gamma = new_gamma
        if it >= 3 and max_delta < 1e-4:
            break

    # 3. Phase-2 One-Shot Frozen-SNP-Phase Scoring of ALL Trees & ALL Bins (2n CN=1/CN=3, 3n triploids, AMBIG mother!)
    #    SNP phases (snp_llr, snp_active) are FROZEN from Phase 1 and NEVER updated here.
    e_pos_final = [[0.0] * n_bins for _ in range(n_trees)]
    e_neg_final = [[0.0] * n_bins for _ in range(n_trees)]
    for si in range(n_snps):
        if not snp_active[si]:
            continue
        b = snp_bins[si]
        llr_tot = snp_llr[si]
        contrib_map = snp_contrib_maps[si]
        for t, u, v in snp_obs[si]:
            llr_other = llr_tot - contrib_map.get(t, 0.0)
            if -1.5 < llr_other < 1.5:
                continue
            pi = sigmoid(llr_other)
            l_pi = math.log(pi)
            l_1pi = math.log(1.0 - pi)
            st = cn_state[t][b]
            pl = pl_arr[t]
            if parent_role == "maternal":
                if pl == "2n":
                    if st == "DIP" or st == "FLANK":
                        lp_t = u * lq_dp + v * l1q_dp
                        ln_t = u * lq_dn + v * l1q_dn
                    elif st == "PAT_DEL":
                        lp_t = u * lq_del_p + v * l1q_del_p
                        ln_t = u * lq_dn + v * l1q_dn
                    elif st == "PAT_INS":
                        lp_t = u * lq_ins_p + v * l1q_ins_p
                        ln_t = u * lq_dn + v * l1q_dn
                    else:
                        continue
                elif pl == "3n_1M2P":
                    # 1M+2P paternal triploid: 1 maternal copy out of 3 (q=1/3 genome-wide; 1/4 in 4n PAT_INS; 1/2 in 2n PAT_DEL)
                    if st == "DIP" or st == "FLANK":
                        lp_t = u * lq_ins_p + v * l1q_ins_p
                        ln_t = u * lq_dn + v * l1q_dn
                    elif st == "PAT_INS":
                        lp_t = u * lq_q4_p + v * l1q_q4_p
                        ln_t = u * lq_dn + v * l1q_dn
                    elif st == "PAT_DEL":
                        lp_t = u * lq_dp + v * l1q_dp
                        ln_t = u * lq_dn + v * l1q_dn
                    else:
                        continue
                else:
                    # 3n_2M1P (2 maternal copies) or OTHER_PLOIDY: neutral -> maternal NA
                    continue
            else:  # paternal phasing
                if pl == "2n":
                    if st == "DIP":
                        lp_t = u * lq_dp + v * l1q_dp
                        ln_t = u * lq_dn + v * l1q_dn
                    else:
                        continue
                elif pl == "3n_2M1P":
                    # 2M+1P maternal triploid: 1 paternal copy out of 3 (q=1/3 in normal bins; neutral/bridged in PAT_DEL)
                    if st == "DIP":
                        lp_t = u * lq_ins_p + v * l1q_ins_p
                        ln_t = u * lq_dn + v * l1q_dn
                    else:
                        continue
                else:
                    # 3n_1M2P (2 paternal copies) or OTHER_PLOIDY: neutral -> paternal NA
                    continue
            ep = logaddexp(l_pi + lp_t, l_1pi + ln_t)
            en = logaddexp(l_1pi + lp_t, l_pi + ln_t)
            m = 0.5 * (ep + en)
            e_pos_final[t][b] += (ep - m)
            e_neg_final[t][b] += (en - m)

    # Final Forward-Backward + Viterbi pass on frozen emissions
    viterbi_paths: list[list[int]] = []
    n_xos: list[int] = []
    final_gamma: list[list[float]] = []
    for t in range(n_trees):
        ep_t = e_pos_final[t]
        en_t = e_neg_final[t]
        for b in range(n_bins):
            diff = ep_t[b] - en_t[b]
            if diff > bin_llr_cap:
                ep_t[b], en_t[b] = 0.5 * bin_llr_cap, -0.5 * bin_llr_cap
            elif diff < -bin_llr_cap:
                ep_t[b], en_t[b] = -0.5 * bin_llr_cap, 0.5 * bin_llr_cap
        g_t, vp, xo = forward_backward_and_viterbi(ep_t, en_t, p_trans, compute_viterbi=True)
        final_gamma.append(g_t)
        assert vp is not None
        viterbi_paths.append(vp)
        n_xos.append(xo)
    gamma = final_gamma

    # Canonical deterministic chromosome sign: anchor first 2n learning tree with confident bin 0 to state 1
    anchor_t = next((t for t in range(n_trees) if is_learn[t] and abs(gamma[t][0] - 0.5) >= 0.30), 0)
    if gamma[anchor_t][0] < 0.5:
        gamma = [[1.0 - g for g in row] for row in gamma]
        viterbi_paths = [[1 - s for s in row] for row in viterbi_paths]
        snp_llr = [-x for x in snp_llr]

    return {
        "gamma": gamma,
        "viterbi": viterbi_paths,
        "n_crossovers": n_xos,
        "snp_llr": snp_llr,
        "snp_active": snp_active,
        "n_strong_windows": len(win_results),
        "min_adj_window_abs_corr": round(min(adj_corrs), 4) if adj_corrs else 1.0,
        "n_paralog_rejected": n_paralog_rej,
        "n_phased_snps_llr3": sum(1 for a, x in zip(snp_active, snp_llr) if a and abs(x) >= 3.0),
        "em_iters": iters_done,
    }


def compute_split_half_concordance(
    g_odd: list[list[float]],
    g_even: list[list[float]],
    is_so598: list[bool],
    cn_state: list[list[str]],
    parent_role: str,
) -> dict:
    """Align single global chromosome sign (+1 vs -1) between independent odd-SNP and even-SNP runs,
    then compute exact tree x bin concordance across all bins and high-confidence (P>=0.90) bins.
    """
    n_trees = len(g_odd)
    n_bins = len(g_odd[0]) if n_trees else 0
    same_all = diff_all = 0
    for t in range(n_trees):
        if not is_so598[t]:
            continue
        for b in range(n_bins):
            if parent_role == "paternal" and cn_state[t][b] != "DIP":
                continue
            if abs(g_odd[t][b] - 0.5) < 0.05 or abs(g_even[t][b] - 0.5) < 0.05:
                continue
            if (g_odd[t][b] >= 0.5) == (g_even[t][b] >= 0.5):
                same_all += 1
            else:
                diff_all += 1
    flip = diff_all > same_all

    tot_all = agree_all = 0
    tot_hc = agree_hc = 0
    tot_cn1 = agree_cn1 = 0
    for t in range(n_trees):
        if not is_so598[t]:
            continue
        for b in range(n_bins):
            if parent_role == "paternal" and cn_state[t][b] != "DIP":
                continue
            po = g_odd[t][b]
            pe = (1.0 - g_even[t][b]) if flip else g_even[t][b]
            so = 1 if po >= 0.5 else 0
            se = 1 if pe >= 0.5 else 0
            tot_all += 1
            if so == se:
                agree_all += 1
            if abs(po - 0.5) >= 0.40 and abs(pe - 0.5) >= 0.40:
                tot_hc += 1
                if so == se:
                    agree_hc += 1
            if parent_role == "maternal" and cn_state[t][b] == "PAT_DEL":
                tot_cn1 += 1
                if so == se:
                    agree_cn1 += 1

    return {
        "concordance_all_bins": round(agree_all / tot_all, 5) if tot_all > 0 else None,
        "n_eval_all_bins": tot_all,
        "concordance_hc_p90_bins": round(agree_hc / tot_hc, 5) if tot_hc > 0 else None,
        "n_eval_hc_p90_bins": tot_hc,
        "hc_coverage_frac": round(tot_hc / tot_all, 5) if tot_all > 0 else None,
        "concordance_inside_pat_del": round(agree_cn1 / tot_cn1, 5) if tot_cn1 > 0 else None,
        "n_eval_pat_del_bins": tot_cn1,
    }


def classify_cn3_paternal_zygosity(
    geno_idx: int,
    ev: dict,
    pat_positions: list[int],
    pat_obs: list[list[tuple[int, int, int]]],
    pat_llr: list[float],
    pat_active: list[bool],
    eps: float = 0.005,
) -> dict:
    """Classify a paternal CN=3 insertion into 2xP1, 2xP2, or P1+P2 using diploid-phased paternal SNPs."""
    s0 = int(ev["start0"])
    e0 = int(ev["end0"])
    core_s0 = s0 + 500_000
    core_e0 = e0 - 500_000
    use_core = core_e0 > core_s0
    lo = core_s0 if use_core else s0
    hi = core_e0 if use_core else e0

    i0 = bisect.bisect_left(pat_positions, lo)
    i1 = bisect.bisect_right(pat_positions, hi)

    u_p1 = s_p1 = u_p2 = s_p2 = 0
    n_snps_p1 = n_snps_p2 = 0
    for si in range(i0, i1):
        if not pat_active[si] or abs(pat_llr[si]) < 3.0:
            continue
        is_p1 = pat_llr[si] > 0.0
        for t, u, v in pat_obs[si]:
            if t == geno_idx:
                if is_p1:
                    u_p1 += u
                    s_p1 += v
                    n_snps_p1 += 1
                else:
                    u_p2 += u
                    s_p2 += v
                    n_snps_p2 += 1
                break

    def ll_binom(u: int, v: int, q: float) -> float:
        return u * math.log(q) + v * math.log(1.0 - q)

    # Five competing hypotheses for the paternal content of the called CN=3 segment.
    # Trisomic: 2xP1, 2xP2, P1+P2. Non-trisomic alternatives: single paternal copy (DIP_P1, DIP_P2)
    # and no paternal-unique signal (NONE; e.g., spurious call or missing paternal copy).
    hyps = {
        "2xP1": (2.0 / 3.0, eps),
        "2xP2": (eps, 2.0 / 3.0),
        "P1+P2": (1.0 / 3.0, 1.0 / 3.0),
        "DIP_P1": (0.5, eps),
        "DIP_P2": (eps, 0.5),
        "NONE": (eps, eps),
    }
    lls = {h: ll_binom(u_p1, s_p1, q1) + ll_binom(u_p2, s_p2, q2) for h, (q1, q2) in hyps.items()}
    m = max(lls.values())
    z = sum(math.exp(v - m) for v in lls.values())
    post = {h: math.exp(v - m) / z for h, v in lls.items()}
    p_2p1, p_2p2, p_p12 = post["2xP1"], post["2xP2"], post["P1+P2"]

    # Goodness of fit of the best hypothesis (G-test vs saturated binomial model, df = 2)
    def sat_ll(u: int, v: int) -> float:
        n = u + v
        if n == 0:
            return 0.0
        out = 0.0
        if u > 0:
            out += u * math.log(u / n)
        if v > 0:
            out += v * math.log(v / n)
        return out

    # Identity of the paternal haplotype(s) present is the quantity needed for haplotype-matched
    # f_delt; copy number (2/3 vs 1/2 unique-allele rate) is weakly identified at low pass, so it is
    # reported separately (trisomy_support) instead of being folded into the call.
    grp = {
        "P1": post["2xP1"] + post["DIP_P1"],
        "P2": post["2xP2"] + post["DIP_P2"],
        "P1+P2": post["P1+P2"],
        "NONE": post["NONE"],
    }
    best_grp = max(grp, key=grp.get)
    best_p = grp[best_grp]
    best_lab = max(post, key=post.get)
    # Goodness of fit: G-test only on components whose hypothesized unique-allele rate exceeds eps
    # (an error-floor component is checked as an upper bound: observed rate must stay <= 0.05).
    q1_b, q2_b = hyps[best_lab]
    g_stat = 0.0
    df = 0
    floor_ok = True
    for (u_c, v_c, q_c) in ((u_p1, s_p1, q1_b), (u_p2, s_p2, q2_b)):
        if q_c > eps:
            g_stat += 2.0 * (sat_ll(u_c, v_c) - ll_binom(u_c, v_c, q_c))
            df += 1
        elif (u_c + v_c) > 0 and u_c / (u_c + v_c) > 0.05:
            floor_ok = False
    g_stat = max(0.0, g_stat)
    if df == 0:
        fit_p = 1.0
    elif df == 1:
        fit_p = math.erfc(math.sqrt(g_stat / 2.0))  # chi-square survival, df = 1
    else:
        fit_p = math.exp(-g_stat / 2.0)  # chi-square survival, df = 2
    if not floor_ok:
        fit_p = 0.0
    if best_grp == "P1":
        tri_support = post["2xP1"] / grp["P1"] if grp["P1"] > 0 else 0.0
    elif best_grp == "P2":
        tri_support = post["2xP2"] / grp["P2"] if grp["P2"] > 0 else 0.0
    else:
        tri_support = float("nan")

    tot_reads = u_p1 + s_p1 + u_p2 + s_p2
    if tot_reads < 10:
        call = "AMBIGUOUS_LOW_READS"
    elif best_p < 0.90:
        call = "AMBIGUOUS"
    elif fit_p < 1e-3:
        call = "POOR_FIT"
    elif best_grp == "NONE":
        call = "NO_PATERNAL_SIGNAL"
    elif best_grp == "P1+P2":
        call = "P1+P2"
    else:
        call = "2x" + best_grp if tri_support >= 0.5 else best_grp + "_SINGLE_COPY_LIKE"

    return {
        "genotype": ev["genotype"],
        "chrom": ev["chrom"],
        "start0": s0,
        "end0": e0,
        "used_500kb_core": int(use_core),
        "n_p1_snps_cov": n_snps_p1,
        "p1_u_reads": u_p1,
        "p1_s_reads": s_p1,
        "p1_u_frac": round(u_p1 / (u_p1 + s_p1), 4) if (u_p1 + s_p1) > 0 else "NA",
        "n_p2_snps_cov": n_snps_p2,
        "p2_u_reads": u_p2,
        "p2_s_reads": s_p2,
        "p2_u_frac": round(u_p2 / (u_p2 + s_p2), 4) if (u_p2 + s_p2) > 0 else "NA",
        "post_2xP1": round(p_2p1, 5),
        "post_2xP2": round(p_2p2, 5),
        "post_P1_plus_P2": round(p_p12, 5),
        "post_DIP_P1": round(post["DIP_P1"], 5),
        "post_DIP_P2": round(post["DIP_P2"], 5),
        "post_NONE": round(post["NONE"], 5),
        "fit_G": round(g_stat, 3),
        "fit_p": round(fit_p, 6),
        "trisomy_support": round(tri_support, 4) if tri_support == tri_support else "NA",
        "called_pat_zygosity": call,
    }


def _phase_one_chromosome_worker(task: dict) -> dict:
    """Worker function for parallel per-chromosome phasing across all 19 chromosomes."""
    ch = task["chrom"]
    n_trees = task["n_trees"]
    n_bins = task["n_bins"]
    cn_state = task["cn_state"]
    is_learn = task["is_learn"]
    tree_ploidy = task["tree_ploidy"]
    bin_size_mb = task["bin_size_mb"]
    recomb_rate = task["recomb_rate"]
    eps = task["eps"]
    run_split = task["run_split_half"]

    mat_res = run_single_parent_phasing(
        n_trees, n_bins, "maternal",
        task["mat_bins"], task["mat_obs"], cn_state, is_learn, tree_ploidy=tree_ploidy,
        bin_size_mb=bin_size_mb, recomb_rate_per_mb=recomb_rate, eps=eps,
    )
    pat_res = run_single_parent_phasing(
        n_trees, n_bins, "paternal",
        task["pat_bins"], task["pat_obs"], cn_state, is_learn, tree_ploidy=tree_ploidy,
        bin_size_mb=bin_size_mb, recomb_rate_per_mb=recomb_rate, eps=eps,
    )

    # Independent 50/50 odd-vs-even SNP split-half cross-validation (evaluated strictly on 2n learning trees!)
    mat_split = {}
    pat_split = {}
    if run_split:
        m_odd_b = [task["mat_bins"][i] for i in range(0, len(task["mat_bins"]), 2)]
        m_odd_o = [task["mat_obs"][i] for i in range(0, len(task["mat_obs"]), 2)]
        m_evn_b = [task["mat_bins"][i] for i in range(1, len(task["mat_bins"]), 2)]
        m_evn_o = [task["mat_obs"][i] for i in range(1, len(task["mat_obs"]), 2)]
        rm_o = run_single_parent_phasing(
            n_trees, n_bins, "maternal", m_odd_b, m_odd_o, cn_state, is_learn, tree_ploidy=tree_ploidy,
            bin_size_mb=bin_size_mb, recomb_rate_per_mb=recomb_rate, eps=eps,
        )
        rm_e = run_single_parent_phasing(
            n_trees, n_bins, "maternal", m_evn_b, m_evn_o, cn_state, is_learn, tree_ploidy=tree_ploidy,
            bin_size_mb=bin_size_mb, recomb_rate_per_mb=recomb_rate, eps=eps,
        )
        mat_split = compute_split_half_concordance(rm_o["gamma"], rm_e["gamma"], is_learn, cn_state, "maternal")

        p_odd_b = [task["pat_bins"][i] for i in range(0, len(task["pat_bins"]), 2)]
        p_odd_o = [task["pat_obs"][i] for i in range(0, len(task["pat_obs"]), 2)]
        p_evn_b = [task["pat_bins"][i] for i in range(1, len(task["pat_bins"]), 2)]
        p_evn_o = [task["pat_obs"][i] for i in range(1, len(task["pat_obs"]), 2)]
        rp_o = run_single_parent_phasing(
            n_trees, n_bins, "paternal", p_odd_b, p_odd_o, cn_state, is_learn, tree_ploidy=tree_ploidy,
            bin_size_mb=bin_size_mb, recomb_rate_per_mb=recomb_rate, eps=eps,
        )
        rp_e = run_single_parent_phasing(
            n_trees, n_bins, "paternal", p_evn_b, p_evn_o, cn_state, is_learn, tree_ploidy=tree_ploidy,
            bin_size_mb=bin_size_mb, recomb_rate_per_mb=recomb_rate, eps=eps,
        )
        pat_split = compute_split_half_concordance(rp_o["gamma"], rp_e["gamma"], is_learn, cn_state, "paternal")

    # Paternal CN=1 deletion negative control strictly on 2n learning trees
    pat_del_u = pat_del_s = pat_dip_u = pat_dip_s = 0
    for si, obs in enumerate(task["pat_obs"]):
        if not pat_res["snp_active"][si]:
            continue
        b = task["pat_bins"][si]
        for t, u, v in obs:
            if not is_learn[t]:
                continue
            if cn_state[t][b] == "PAT_DEL":
                pat_del_u += u
                pat_del_s += v
            elif cn_state[t][b] == "DIP":
                pat_dip_u += u
                pat_dip_s += v

    # Paternal CN=3 6-hypothesis zygosity classification for every paternal insertion on this chromosome
    cn3_zyg_rows = []
    for geno_idx, ev in task["pat_ins_events"]:
        zr = classify_cn3_paternal_zygosity(
            geno_idx, ev, task["pat_positions"], task["pat_obs"],
            pat_res["snp_llr"], pat_res["snp_active"], eps=eps,
        )
        zr["tree_wgs_ploidy"] = tree_ploidy[geno_idx]
        cn3_zyg_rows.append(zr)

    # Mendelian 1:1 segregation balance & crossovers across 2n learning trees (plus separate triploid summaries)
    m1_vals = [mat_res["gamma"][t][b] for t in range(n_trees) if is_learn[t] for b in range(n_bins)]
    p1_vals = [
        pat_res["gamma"][t][b]
        for t in range(n_trees) if is_learn[t]
        for b in range(n_bins) if cn_state[t][b] == "DIP"
    ]
    mat_xo_2n = [mat_res["n_crossovers"][t] for t in range(n_trees) if is_learn[t]]
    pat_xo_2n = [pat_res["n_crossovers"][t] for t in range(n_trees) if is_learn[t]]
    mat_xo_3n = [mat_res["n_crossovers"][t] for t in range(n_trees) if tree_ploidy[t] == "3n_1M2P"]
    pat_xo_3n = [pat_res["n_crossovers"][t] for t in range(n_trees) if tree_ploidy[t] == "3n_2M1P"]

    chr_qc = {
        "chrom": ch,
        "n_bins_250k": n_bins,
        "n_mat_snps": len(task["mat_bins"]),
        "n_mat_phased_llr3": mat_res["n_phased_snps_llr3"],
        "n_mat_paralog_rej": mat_res["n_paralog_rejected"],
        "mat_min_adj_win_corr": mat_res["min_adj_window_abs_corr"],
        "mat_mean_m1_frac": round(sum(m1_vals) / len(m1_vals), 4) if m1_vals else None,
        "mat_mean_xo_per_tree": round(sum(mat_xo_2n) / len(mat_xo_2n), 3) if mat_xo_2n else None,
        "mat_3n_1M2P_mean_xo_per_tree": round(sum(mat_xo_3n) / len(mat_xo_3n), 3) if mat_xo_3n else None,
        "mat_split_half": mat_split,
        "n_pat_snps": len(task["pat_bins"]),
        "n_pat_phased_llr3": pat_res["n_phased_snps_llr3"],
        "n_pat_paralog_rej": pat_res["n_paralog_rejected"],
        "pat_min_adj_win_corr": pat_res["min_adj_window_abs_corr"],
        "pat_mean_p1_frac": round(sum(p1_vals) / len(p1_vals), 4) if p1_vals else None,
        "pat_mean_xo_per_tree": round(sum(pat_xo_2n) / len(pat_xo_2n), 3) if pat_xo_2n else None,
        "pat_3n_2M1P_mean_xo_per_tree": round(sum(pat_xo_3n) / len(pat_xo_3n), 3) if pat_xo_3n else None,
        "pat_split_half": pat_split,
        "pat_negctrl_del_u_reads": pat_del_u,
        "pat_negctrl_del_s_reads": pat_del_s,
        "pat_negctrl_del_u_frac": round(pat_del_u / (pat_del_u + pat_del_s), 5) if (pat_del_u + pat_del_s) > 0 else None,
        "pat_dip_u_frac": round(pat_dip_u / (pat_dip_u + pat_dip_s), 5) if (pat_dip_u + pat_dip_s) > 0 else None,
    }

    return {
        "chrom": ch,
        "mat_gamma": mat_res["gamma"],
        "pat_gamma": pat_res["gamma"],
        "cn_state": cn_state,
        "cn3_zyg_rows": cn3_zyg_rows,
        "chr_qc": chr_qc,
    }


def classify_wgs_ploidy(mat_tc_u: float | None, pat_tc_u: float | None) -> str:
    if mat_tc_u is None or pat_tc_u is None:
        return "UNKNOWN"
    if mat_tc_u < 0.21 and pat_tc_u > 0.30:
        return "3n_1M2P"
    if mat_tc_u > 0.30 and pat_tc_u < 0.21:
        return "3n_2M1P"
    if 0.21 <= mat_tc_u <= 0.30 and 0.21 <= pat_tc_u <= 0.30:
        return "2n"
    return "OTHER_PLOIDY"


def load_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-root", type=Path, required=True)
    ap.add_argument("--code-dir", type=Path, required=True)
    ap.add_argument("--code5-run-root", type=Path, required=True)
    ap.add_argument("--ploidy-tsv", type=Path, default=None, help="Optional WGS ploidy table from Stage 2A")
    ap.add_argument(
        "--exclude-learning",
        type=str,
        default="",
        help="Optional comma-separated genotypes or path to newline-delimited file excluded from Phase-1 learning",
    )
    ap.add_argument("--bin-size", type=int, default=250_000)
    ap.add_argument("--recomb-rate-per-mb", type=float, default=0.06)
    ap.add_argument("--error-rate", type=float, default=0.005)
    ap.add_argument("--max-read-cap", type=int, default=10)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--no-split-half", action="store_true")
    args = ap.parse_args()

    out_dir = args.run_root / "aggregated"
    out_dir.mkdir(parents=True, exist_ok=True)
    tc_dir = args.run_root / "testcross_snps"
    wgs_dir = args.run_root / "wgs_f1_nmask"

    # 1. Load genotypes, maternity status, and WGS-derived whole-genome ploidy (2n vs 3n_1M2P vs 3n_2M1P)
    wgs_meta = load_tsv(args.code_dir / "meta" / "f1_wgs100.tsv")
    genos = [r["genotype"] for r in wgs_meta]
    geno_to_idx = {g: i for i, g in enumerate(genos)}
    n_trees = len(genos)

    mat_qc_path = args.code5_run_root / "aggregated" / "poplar100_maternity_qc.tsv"
    mat_map = {r["genotype"]: r["inferred_mother"] for r in load_tsv(mat_qc_path)}
    is_so598 = [mat_map.get(g) == "SO598SL" for g in genos]

    # Load WGS ploidy table from Stage 2A (or compute directly from per-tree WGS QC JSONs if absent)
    ploidy_tsv = args.ploidy_tsv if args.ploidy_tsv is not None else (out_dir / "poplar100_wgs_ploidy.tsv")
    ploidy_map: dict[str, str] = {}
    if ploidy_tsv.exists():
        for r in load_tsv(ploidy_tsv):
            ploidy_map[r["genotype"]] = r["inferred_wgs_ploidy"]
    else:
        for g in genos:
            qcp = wgs_dir / f"{g}_wgs_nmask_qc.json"
            if qcp.exists():
                q = json.loads(qcp.read_text(encoding="utf-8"))
                ploidy_map[g] = classify_wgs_ploidy(q.get("mat_tc_unique_frac"), q.get("pat_tc_unique_frac"))
            else:
                ploidy_map[g] = "2n"
    tree_ploidy = [ploidy_map.get(g, "2n") for g in genos]

    extra_exclude: set[str] = set()
    if args.exclude_learning.strip():
        p_ex = Path(args.exclude_learning.strip())
        if p_ex.is_file():
            for ln in p_ex.read_text(encoding="utf-8").splitlines():
                tok = ln.strip().split()[0] if ln.strip() else ""
                if tok and not tok.startswith("#"):
                    extra_exclude.add(tok)
        else:
            for tok in args.exclude_learning.split(","):
                if tok.strip():
                    extra_exclude.add(tok.strip())

    # Phase-1 learning strictly restricted to confirmed 2n SO598SL full-sib diploids!
    is_learn = [
        is_so598[t] and (tree_ploidy[t] == "2n") and (genos[t] not in extra_exclude)
        for t in range(n_trees)
    ]
    excluded_learning = [
        {"genotype": genos[t], "mother": mat_map.get(genos[t], "NA"), "wgs_ploidy": tree_ploidy[t],
         "explicit_exclude": genos[t] in extra_exclude}
        for t in range(n_trees) if not is_learn[t]
    ]
    if sum(is_learn) < 70:
        sys.exit(f"ERROR: Expected >=70 confirmed 2n SO598SL learning trees, found {sum(is_learn)}")
    print(f"[CODE6 PHASING] Learning trees (2n SO598SL): {sum(is_learn)}/{n_trees} | Excluded from Phase-1: {len(excluded_learning)}")

    # 2. Determine chromosome lengths from CODE5 bins500k.bed
    chr_len: dict[str, int] = defaultdict(int)
    with (args.code5_run_root / "ref" / "pop_tri_v4_bins500k.bed").open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue
            ch, _, e0, _ = line.rstrip("\n").split("\t")
            if ch in set(MAIN_CHRS):
                chr_len[ch] = max(chr_len[ch], int(e0))

    bin_sz = args.bin_size
    n_bins_by_chr = {ch: (chr_len[ch] + bin_sz - 1) // bin_sz for ch in MAIN_CHRS}

    # 3. Build conservative union CN-state map per chromosome from CODE6 N-masked CNVs + CODE5 CNVs
    cn_state_by_chr = {
        ch: [["DIP"] * n_bins_by_chr[ch] for _ in range(n_trees)]
        for ch in MAIN_CHRS
    }
    pat_ins_by_chr: dict[str, list[tuple[int, dict]]] = defaultdict(list)

    c6_cnv_path = out_dir / "poplar100_nmask_cnv_calls.tsv"
    c5_cnv_path = args.code5_run_root / "aggregated" / "poplar100_cnv_calls.tsv"
    c6_calls = load_tsv(c6_cnv_path) if c6_cnv_path.exists() else []
    c5_calls = load_tsv(c5_cnv_path) if c5_cnv_path.exists() else []

    def mark_cnvs(calls: list[dict], primary: bool) -> None:
        for ev in calls:
            g = ev["genotype"]
            ch = ev["chrom"]
            if g not in geno_to_idx or ch not in cn_state_by_chr:
                continue
            ti = geno_to_idx[g]
            nb = n_bins_by_chr[ch]
            b0 = max(0, int(ev["start0"]) // bin_sz)
            b1 = min(nb, (int(ev["end0"]) + bin_sz - 1) // bin_sz)
            orig = ev["parental_origin"]
            if orig == "paternal_nigra_del":
                st = "PAT_DEL"
            elif orig == "paternal_nigra_ins":
                st = "PAT_INS"
            else:
                st = "OTHER_CNV"
            row = cn_state_by_chr[ch][ti]
            for b in range(b0, b1):
                if primary:
                    row[b] = st
                elif row[b] == "DIP":
                    row[b] = st
                elif row[b] == "FLANK":
                    pass  # keep boundary bin as FLANK rather than downgrading to OTHER_CNV
                elif row[b] != st:
                    row[b] = "OTHER_CNV"
            # Mark +/-1 flanking bin (250 kb) as FLANK so CNV breakpoints never leak into M-step!
            for fb in (b0 - 1, b1):
                if 0 <= fb < nb and row[fb] == "DIP":
                    row[fb] = "FLANK"

    mark_cnvs(c6_calls, primary=True)
    mark_cnvs(c5_calls, primary=False)

    # Record every CODE5 paternal_nigra_ins event for 3-state zygosity classification
    for ev in c5_calls:
        if ev["parental_origin"] == "paternal_nigra_ins" and ev["genotype"] in geno_to_idx:
            pat_ins_by_chr[ev["chrom"]].append((geno_to_idx[ev["genotype"]], ev))

    # 4. Load maternal & paternal testcross SNP coordinates grouped by chromosome
    def load_tc_meta(path_gz: Path) -> tuple[dict[str, list[int]], dict[str, list[int]], dict[int, tuple[str, int]]]:
        pos_by_chr: dict[str, list[int]] = defaultdict(list)
        bin_by_chr: dict[str, list[int]] = defaultdict(list)
        g2loc: dict[int, tuple[str, int]] = {}
        with gzip.open(path_gz, "rt", encoding="utf-8") as fh:
            _ = fh.readline()
            for line in fh:
                c = line.rstrip("\n").split("\t")
                gidx = int(c[0])
                ch = c[1]
                pos1 = int(c[2])
                lidx = len(pos_by_chr[ch])
                pos_by_chr[ch].append(pos1)
                bin_by_chr[ch].append((pos1 - 1) // bin_sz)
                g2loc[gidx] = (ch, lidx)
        return pos_by_chr, bin_by_chr, g2loc

    mat_pos_chr, mat_bin_chr, mat_g2l = load_tc_meta(tc_dir / "mat_testcross_snps.tsv.gz")
    pat_pos_chr, pat_bin_chr, pat_g2l = load_tc_meta(tc_dir / "pat_testcross_snps.tsv.gz")

    mat_obs_chr = {ch: [[] for _ in range(len(mat_pos_chr[ch]))] for ch in MAIN_CHRS}
    pat_obs_chr = {ch: [[] for _ in range(len(pat_pos_chr[ch]))] for ch in MAIN_CHRS}

    cap = args.max_read_cap
    for ti, g in enumerate(genos):
        with gzip.open(wgs_dir / f"{g}_mat_tc.tsv.gz", "rt", encoding="utf-8") as fh:
            _ = fh.readline()
            for line in fh:
                si_s, u_s, s_s = line.rstrip("\n").split("\t")
                ch, li = mat_g2l[int(si_s)]
                mat_obs_chr[ch][li].append((ti, min(int(u_s), cap), min(int(s_s), cap)))
        with gzip.open(wgs_dir / f"{g}_pat_tc.tsv.gz", "rt", encoding="utf-8") as fh:
            _ = fh.readline()
            for line in fh:
                si_s, u_s, s_s = line.rstrip("\n").split("\t")
                ch, li = pat_g2l[int(si_s)]
                pat_obs_chr[ch][li].append((ti, min(int(u_s), cap), min(int(s_s), cap)))

    # Free mapping dicts before spawning workers
    del mat_g2l, pat_g2l

    # 5. Phase all 19 chromosomes in parallel
    tasks = []
    for ch in MAIN_CHRS:
        tasks.append({
            "chrom": ch,
            "n_trees": n_trees,
            "n_bins": n_bins_by_chr[ch],
            "cn_state": cn_state_by_chr[ch],
            "is_learn": is_learn,
            "tree_ploidy": tree_ploidy,
            "mat_bins": mat_bin_chr[ch],
            "mat_obs": mat_obs_chr[ch],
            "pat_bins": pat_bin_chr[ch],
            "pat_positions": pat_pos_chr[ch],
            "pat_obs": pat_obs_chr[ch],
            "pat_ins_events": pat_ins_by_chr.get(ch, []),
            "bin_size_mb": bin_sz / 1e6,
            "recomb_rate": args.recomb_rate_per_mb,
            "eps": args.error_rate,
            "run_split_half": not args.no_split_half,
        })

    results_by_chr: dict[str, dict] = {}
    if args.workers > 1:
        with ProcessPoolExecutor(max_workers=min(args.workers, len(tasks))) as ex:
            for res in ex.map(_phase_one_chromosome_worker, tasks):
                results_by_chr[res["chrom"]] = res
    else:
        for t in tasks:
            res = _phase_one_chromosome_worker(t)
            results_by_chr[res["chrom"]] = res

    # 6. Write 250-kb bin-level haplotype posterior matrix (cell = "pM1,pP1")
    bin_out = out_dir / "poplar100_bin250kb_hap_posteriors.tsv.gz"
    bin_tmp = bin_out.with_suffix(".gz.tmp")
    with gzip.open(bin_tmp, "wt", encoding="utf-8", newline="\n") as fh:
        fh.write("bin_id\tchrom\tstart0\tend0\t" + "\t".join(genos) + "\n")
        for ch in MAIN_CHRS:
            res = results_by_chr[ch]
            mg = res["mat_gamma"]
            pg = res["pat_gamma"]
            nb = n_bins_by_chr[ch]
            cl = chr_len[ch]
            for b in range(nb):
                s0 = b * bin_sz
                e0 = min(cl, (b + 1) * bin_sz)
                cells = [f"{mg[t][b]:.3f},{pg[t][b]:.3f}" for t in range(n_trees)]
                fh.write(f"{ch}:{b}\t{ch}\t{s0}\t{e0}\t" + "\t".join(cells) + "\n")
    os.replace(bin_tmp, bin_out)

    # Event-level paternal zygosity lookup for PAT_INS genes: (tree_idx, chrom) -> [(start0, end0, call)]
    zyg_lookup: dict[tuple[int, str], list[tuple[int, int, str]]] = defaultdict(list)
    for ch in MAIN_CHRS:
        for r in results_by_chr[ch]["cn3_zyg_rows"]:
            ti_z = geno_to_idx.get(r["genotype"])
            if ti_z is not None:
                zyg_lookup[(ti_z, r["chrom"])].append((int(r["start0"]), int(r["end0"]), r["called_pat_zygosity"]))

    # 7. Write per-gene discrete + posterior haplotype matrix across all 34,488 chr 1-19 genes
    #    Encoding per tree:
    #      - 2n trees: "M1/P1", "M1/P2", "M2/P1", "M2/P2" (MA/PA if posterior < 0.90);
    #        inside PAT_DEL: "M1/DEL>P1" (bridged lost paternal hap); inside PAT_INS: "M1/INS:<zyg>".
    #      - 3n_1M2P (1M+2P paternal triploids): maternal scored with q=1/3 ("M1/NA", "M2/NA", "MA/NA").
    #      - 3n_2M1P (2M+1P maternal triploid, e.g. GWR_100_53): paternal scored with q=1/3 ("NA/P1", "NA/DEL>P1").
    gene_out = out_dir / "poplar100_gene_haplotypes.tsv.gz"
    gene_tmp = gene_out.with_suffix(".gz.tmp")
    n_genes_written = 0
    with gzip.open(args.code5_run_root / "ref" / "pop_tri_v4_genes.tsv.gz", "rt", encoding="utf-8") as fin, \
         gzip.open(gene_tmp, "wt", encoding="utf-8", newline="\n") as fout:
        _ = fin.readline()
        fout.write("gene_id\tchrom\tmid_pos\tbin250k\t" + "\t".join(genos) + "\n")
        for line in fin:
            if not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            gid, ch, s1, e1 = c[0], c[1], int(c[2]), int(c[3])
            if ch not in results_by_chr:
                continue
            mid = (s1 + e1) // 2
            res = results_by_chr[ch]
            b = min(n_bins_by_chr[ch] - 1, max(0, (mid - 1) // bin_sz))
            mg = res["mat_gamma"]
            pg = res["pat_gamma"]
            cns = res["cn_state"]
            cells = []
            for t in range(n_trees):
                pl = tree_ploidy[t]
                pm = mg[t][b]
                pp = pg[t][b]
                st = cns[t][b]
                if pl == "3n_1M2P":
                    mlab = "M1" if pm >= 0.90 else ("M2" if pm <= 0.10 else "MA")
                    plab = "NA"
                elif pl == "3n_2M1P":
                    mlab = "NA"
                    if st == "PAT_DEL":
                        plab = "DEL>" + ("P1" if pp >= 0.90 else ("P2" if pp <= 0.10 else "PA"))
                    else:
                        plab = "P1" if pp >= 0.90 else ("P2" if pp <= 0.10 else "PA")
                elif pl != "2n":
                    mlab, plab = "NA", "NA"
                else:
                    mlab = "M1" if pm >= 0.90 else ("M2" if pm <= 0.10 else "MA")
                    if st == "PAT_DEL":
                        plab = "DEL>" + ("P1" if pp >= 0.90 else ("P2" if pp <= 0.10 else "PA"))
                    elif st == "PAT_INS":
                        zc = "NA"
                        for zs, ze, zcall in zyg_lookup.get((t, ch), []):
                            if zs <= mid < ze:
                                zc = zcall
                                break
                        plab = "INS:" + zc
                    elif st == "OTHER_CNV":
                        plab = "CNV"
                    else:
                        plab = "P1" if pp >= 0.90 else ("P2" if pp <= 0.10 else "PA")
                cells.append(f"{mlab}/{plab}")
            fout.write(f"{gid}\t{ch}\t{mid}\t{b}\t" + "\t".join(cells) + "\n")
            n_genes_written += 1
    os.replace(gene_tmp, gene_out)

    # 8. Write CN=3 paternal zygosity table (6-hypothesis model + G-test + tree_wgs_ploidy)
    zyg_rows = []
    for ch in MAIN_CHRS:
        zyg_rows.extend(results_by_chr[ch]["cn3_zyg_rows"])
    zyg_cols = [
        "genotype", "tree_wgs_ploidy", "chrom", "start0", "end0", "used_500kb_core",
        "n_p1_snps_cov", "p1_u_reads", "p1_s_reads", "p1_u_frac",
        "n_p2_snps_cov", "p2_u_reads", "p2_s_reads", "p2_u_frac",
        "post_2xP1", "post_2xP2", "post_P1_plus_P2", "post_DIP_P1", "post_DIP_P2", "post_NONE",
        "fit_G", "fit_p", "trisomy_support", "called_pat_zygosity",
    ]
    zyg_tmp = out_dir / "poplar100_cn3_paternal_zygosity.tsv.tmp"
    with zyg_tmp.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(zyg_cols) + "\n")
        for r in zyg_rows:
            fh.write("\t".join(str(r[c]) for c in zyg_cols) + "\n")
    os.replace(zyg_tmp, out_dir / "poplar100_cn3_paternal_zygosity.tsv")

    # 9. Genome-wide phasing QC summary & strict pre-specified pass/fail gate (strictly on 2n learning trees!)
    chr_qcs = [results_by_chr[ch]["chr_qc"] for ch in MAIN_CHRS]

    def wmean_split(key: str, field: str, nfield: str) -> float | None:
        num = den = 0.0
        for cq in chr_qcs:
            sp = cq.get(key, {})
            v = sp.get(field)
            n = sp.get(nfield, 0)
            if v is not None and n > 0:
                num += v * n
                den += n
        return round(num / den, 5) if den > 0 else None

    mat_conc_hc = wmean_split("mat_split_half", "concordance_hc_p90_bins", "n_eval_hc_p90_bins")
    mat_conc_all = wmean_split("mat_split_half", "concordance_all_bins", "n_eval_all_bins")
    mat_conc_del = wmean_split("mat_split_half", "concordance_inside_pat_del", "n_eval_pat_del_bins")
    pat_conc_hc = wmean_split("pat_split_half", "concordance_hc_p90_bins", "n_eval_hc_p90_bins")
    pat_conc_all = wmean_split("pat_split_half", "concordance_all_bins", "n_eval_all_bins")

    tot_del_u = sum(cq["pat_negctrl_del_u_reads"] for cq in chr_qcs)
    tot_del_s = sum(cq["pat_negctrl_del_s_reads"] for cq in chr_qcs)
    del_u_frac = round(tot_del_u / (tot_del_u + tot_del_s), 5) if (tot_del_u + tot_del_s) > 0 else None

    mat_mean_xo_gw = round(sum(cq["mat_mean_xo_per_tree"] for cq in chr_qcs if cq["mat_mean_xo_per_tree"] is not None), 2)
    pat_mean_xo_gw = round(sum(cq["pat_mean_xo_per_tree"] for cq in chr_qcs if cq["pat_mean_xo_per_tree"] is not None), 2)
    mat_3n_xo_gw = round(sum(cq["mat_3n_1M2P_mean_xo_per_tree"] for cq in chr_qcs if cq["mat_3n_1M2P_mean_xo_per_tree"] is not None), 2)
    pat_3n_xo_gw = round(sum(cq["pat_3n_2M1P_mean_xo_per_tree"] for cq in chr_qcs if cq["pat_3n_2M1P_mean_xo_per_tree"] is not None), 2)

    zyg_counts_all: dict[str, int] = defaultdict(int)
    zyg_counts_2n: dict[str, int] = defaultdict(int)
    zyg_counts_3n: dict[str, int] = defaultdict(int)
    for r in zyg_rows:
        zyg_counts_all[r["called_pat_zygosity"]] += 1
        if r["tree_wgs_ploidy"] == "2n":
            zyg_counts_2n[r["called_pat_zygosity"]] += 1
        else:
            zyg_counts_3n[r["called_pat_zygosity"]] += 1

    ploidy_counts: dict[str, int] = defaultdict(int)
    for pl in tree_ploidy:
        ploidy_counts[pl] += 1

    # Pre-specified strict QC criteria (per v1.1.0 triploid-excluded specification):
    #   - both maternal and paternal split-half HC >= 0.98
    #   - genome-wide crossovers per 2n tree within biological Populus range [10, 45]
    #   - paternal deletion negative control unique-allele fraction <= 0.04
    split_ok = True if args.no_split_half else (
        mat_conc_hc is not None and mat_conc_hc >= 0.98
        and pat_conc_hc is not None and pat_conc_hc >= 0.98
    )
    xo_ok = (10.0 <= mat_mean_xo_gw <= 45.0) and (10.0 <= pat_mean_xo_gw <= 45.0)
    negctrl_ok = (del_u_frac is None) or (del_u_frac <= 0.04)
    overall_pass = split_ok and xo_ok and negctrl_ok and (n_genes_written >= 34_000)

    summary = {
        "n_trees_total": n_trees,
        "n_trees_2n_so598_learning": sum(is_learn),
        "wgs_ploidy_counts": dict(ploidy_counts),
        "excluded_from_phase1_learning": excluded_learning,
        "bin_size_bp": bin_sz,
        "recomb_rate_per_mb": args.recomb_rate_per_mb,
        "error_rate": args.error_rate,
        "n_genes_haplotyped": n_genes_written,
        "maternal_split_half_concordance_hc_p90": mat_conc_hc,
        "maternal_split_half_concordance_all_bins": mat_conc_all,
        "maternal_split_half_concordance_inside_pat_del": mat_conc_del,
        "paternal_split_half_concordance_hc_p90": pat_conc_hc,
        "paternal_split_half_concordance_all_bins": pat_conc_all,
        "maternal_mean_crossovers_per_genome": mat_mean_xo_gw,
        "paternal_mean_crossovers_per_genome": pat_mean_xo_gw,
        "triploid_1M2P_maternal_mean_crossovers_per_genome": mat_3n_xo_gw,
        "triploid_2M1P_paternal_mean_crossovers_per_genome": pat_3n_xo_gw,
        "paternal_del_negctrl_unique_frac": del_u_frac,
        "paternal_del_negctrl_reads": [tot_del_u, tot_del_s],
        "cn3_paternal_zygosity_counts": dict(zyg_counts_all),
        "cn3_paternal_zygosity_counts_2n_only": dict(zyg_counts_2n),
        "cn3_paternal_zygosity_counts_3n_only": dict(zyg_counts_3n),
        "per_chromosome_qc": chr_qcs,
        "pass": overall_pass,
    }
    stmp = out_dir / "poplar_code6_phasing_qc.json.tmp"
    stmp.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    os.replace(stmp, out_dir / "poplar_code6_phasing_qc.json")

    compact_print = {k: v for k, v in summary.items() if k != "per_chromosome_qc"}
    print("CODE6_PHASING_QC:", json.dumps(compact_print, indent=2))
    if not overall_pass:
        sys.exit("ERROR: CODE6 full-sib haplotype phasing failed strict QC thresholds!")


if __name__ == "__main__":
    main()
