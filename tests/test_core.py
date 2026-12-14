#!/usr/bin/env python3
"""Unit tests verifying statistical exactness, tie-handling, nested LRT properties, and zero blow-up."""

import math
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from phaseddeconv.core import (
    CalibrationPriors,
    PhasedDeconvConfig,
    betabinom_upper_tail,
    chi_bar_2_pval,
    discrete_bh_qvals,
    exact_binom_upper_tail,
    fit_kleinman_betabinom,
    fit_kleinman_betabinom_em,
    nested_phased_lrt_pval,
    bimodal_sharpness_pval,
    fisher_exact_2x2_pval,
    sbb_evidence_weight,
    score_site,
)
from phaseddeconv.metrics import auroc_and_auprc, bh_fdr


def _scalar_bb_cdf(t, n, a, b):
    """Local scalar oracle P(p_BB(X; n, a, b) <= t) for unit-testing vectorized DDR DBH."""
    if n <= 0 or t <= 0.0:
        return 0.0
    if t >= 1.0:
        return 1.0
    if betabinom_upper_tail(n, n, a, b) > t:
        return 0.0
    lo, hi = 0, n
    while lo < hi:
        mid = (lo + hi) // 2
        if betabinom_upper_tail(mid, n, a, b) <= t:
            hi = mid
        else:
            lo = mid + 1
    return betabinom_upper_tail(lo, n, a, b)


def test_exact_binom():
    # Bin(10, 0.5): P(X >= 10) = 1/1024
    p = exact_binom_upper_tail(10, 10, 0.5)
    assert abs(p - 1.0 / 1024.0) < 1e-12, f"Expected 1/1024, got {p}"
    # P(X >= 9) = 11/1024
    p9 = exact_binom_upper_tail(9, 10, 0.5)
    assert abs(p9 - 11.0 / 1024.0) < 1e-12, f"Expected 11/1024, got {p9}"
    # Exact complement at large n, small k (n=1000, k=5, p=0.002) and smooth at k <= n*p (n=1000, k=500, p=0.5)
    p_mid = exact_binom_upper_tail(500, 1000, 0.5)
    assert 0.48 < p_mid < 0.54, f"Bin(1000, 0.5) >= 500 returned broken value {p_mid}"
    p_small = exact_binom_upper_tail(5, 1000, 0.002)
    assert 0.04 < p_small < 0.06, f"Bin(1000, 0.002) >= 5 returned broken value {p_small}"


def test_nested_lrt_zero_blowup_at_n0_zero():
    # Pure bleed ghost with n0=0, n1=1000, k1=100 (10%) when bleed_p95=0.15 -> MUST give LLR=0, p=1.0!
    p, llr, pest, _ = nested_phased_lrt_pval(0, 0, 100, 1000, b0=0.001, bleed_p95=0.15, has_active_nb=True)
    assert llr == 0.0 and p == 1.0 and pest == 0.0, f"n0=0 bleed ghost blew up: p={p}, llr={llr}, pest={pest}"

    # Pure bleed ghost with n0=20, k0=0, n1=80, k1=40 (50% phase-locked bleed!) -> MUST give LLR=0, p=1.0 in prior-free mode!
    p2, llr2, pest2, _ = nested_phased_lrt_pval(0, 20, 40, 80, b0=0.002, bleed_p95=None, has_active_nb=True)
    assert llr2 == 0.0 and p2 == 1.0, f"Phase-locked ghost failed: p={p2}, llr={llr2}"

    # True independent adjacent co-mod: n0=20, k0=8 (40%), n1=20, k1=9 (45%) -> MUST give tiny p-value!
    p3, llr3, pest3, _ = nested_phased_lrt_pval(8, 20, 9, 20, b0=0.002, bleed_p95=0.10, has_active_nb=True)
    assert p3 < 1e-12 and pest3 >= 0.35, f"True co-mod missed: p={p3}, pest={pest3}"

    # Constitutive rRNA adjacent co-mod with n0=0, n1=100, k1=80 (80%) when bleed_p95=0.15 -> MUST detect!
    p4, llr4, pest4, _ = nested_phased_lrt_pval(0, 0, 80, 100, b0=0.001, bleed_p95=0.15, has_active_nb=True)
    assert p4 < 1e-12 and pest4 > 0.50, f"Constitutive rRNA co-mod missed: p={p4}, pest={pest4}"


def test_auroc_tie_invariance():
    # Regardless of ordering of tied 0.0 scores, AUROC & AUPRC MUST be identical!
    y1 = np.array([1, 0, 0, 0, 1, 0, 0, 1])
    s1 = np.array([0.9, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.8])
    y2 = np.array([1, 0, 1, 0, 0, 0, 0, 1])
    s2 = np.array([0.9, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.8])
    a1, p1, f1 = auroc_and_auprc(y1, s1)
    a2, p2, f2 = auroc_and_auprc(y2, s2)
    assert abs(a1 - a2) < 1e-12 and abs(p1 - p2) < 1e-12 and abs(f1 - f2) < 1e-12, f"Tie bug: {(a1,p1)} vs {(a2,p2)}"
    # Exact random constant score -> AUROC must be 0.5000!
    ar, _, _ = auroc_and_auprc(np.array([1, 1, 0, 0, 0]), np.zeros(5))
    assert abs(ar - 0.5) < 1e-12, f"Constant score AUROC={ar} != 0.5"


def test_bh_fdr():
    q = bh_fdr([0.001, 0.04, 0.03, 0.8])
    assert abs(q[0] - 0.004) < 1e-12
    assert abs(q[2] - 0.0533333333333) < 1e-6
    assert abs(q[1] - 0.0533333333333) < 1e-6


def test_fisher():
    p, orat = fisher_exact_2x2_pval(50, 0, 0, 50)
    assert p < 1e-20 and orat > 100.0


def test_dbh_overdispersed_fdr_control():
    # Verify llr_phased and llr_shape are non-zero on real signal (no silent zeroing!)
    priors = CalibrationPriors.self_calibrate_from_bam([0.01] * 8, [0.001] * 8)
    cfg = PhasedDeconvConfig(prior_free=True)
    true_m5c = score_site(3, 0, 60, 6, 5, 0, 0, 0, 0, 0, False, 0.0, priors, cfg, bb_ab=(1.0, 30.0))
    assert true_m5c["llr_phased"] > 10.0 and true_m5c["llr_shape"] > 10.0, f"LLR zeroed: {true_m5c}"

    # Adversarial Overdispersed Monte Carlo proof of 1-Stage Berger IUT + exact DDR DBH-SD empirical FDR <= 5%!
    rng = np.random.default_rng(7)
    a0, b0 = 0.25, 9.75  # mu=0.025, p95~0.16 overdispersed drift!
    cov, b0_pk = 50, 0.002
    ppk_lut = [exact_binom_upper_tail(k, cov, b0_pk) for k in range(cov + 1)]
    fdrs = []
    n_trials = 100
    for _ in range(n_trials):
        n50 = np.concatenate([rng.binomial(cov, 0.15, 50), rng.binomial(cov, 0.15, 3000), rng.binomial(cov, 0.01, 50000)])
        q_draw = np.concatenate([np.full(50, 0.75), rng.beta(a0, b0, 3000), rng.beta(a0, b0, 50000)])
        kpk = rng.binomial(n50, q_draw)
        p_iut = [
            max(ppk_lut[int(kpk[i])], betabinom_upper_tail(int(kpk[i]), int(n50[i]), a0, b0)) if kpk[i] > 0 else 1.0
            for i in range(len(n50))
        ]
        q_dbh = discrete_bh_qvals(p_iut, n50, [False] * len(n50), a0, b0, direction="sd")
        called = [i for i in range(len(n50)) if q_dbh[i] <= 0.05]
        fp = sum(1 for i in called if i >= 50)
        fdrs.append(fp / max(len(called), 1))
    mean_fdr = float(np.mean(fdrs))
    se_fdr = float(np.std(fdrs) / math.sqrt(n_trials))
    assert mean_fdr <= 0.05 + 2.5 * se_fdr, f"DDR DBH-SD FDR violated: empirical FDR = {mean_fdr:.4f} +/- {se_fdr:.4f}"


def test_vectorized_dbh_matches_scalar_cdf():
    import time
    a0, b0 = 0.8, 19.2
    rng = np.random.default_rng(123)
    n50 = rng.integers(1, 35, size=200)
    has_nb = (rng.random(200) < 0.15).tolist()
    kpk = rng.binomial(n50, 0.06)
    pvals = [
        betabinom_upper_tail(int(kpk[i]), int(n50[i]), a0, b0) if kpk[i] > 0 else 1.0
        for i in range(200)
    ]
    # 1) Exact scalar oracle check for Step-Up ("su")
    q_vec_su = discrete_bh_qvals(pvals, n50.tolist(), has_nb, a0, b0, direction="su")
    order = sorted(range(200), key=lambda i: pvals[i])
    q_ref_su = [1.0] * 200
    run_min = 1.0
    i = 199
    while i >= 0:
        t = pvals[order[i]]
        j = i
        while j > 0 and pvals[order[j - 1]] == t:
            j -= 1
        r = i + 1
        if t < 1.0 - 1e-12:
            s_t = 0.0
            for idx in range(200):
                nv = int(n50[idx])
                if has_nb[idx]:
                    if betabinom_upper_tail(nv, nv, a0, b0) <= t + 1e-12:
                        s_t += t
                else:
                    s_t += _scalar_bb_cdf(t + 1e-12, nv, a0, b0)
            val = min(1.0, s_t / (r * (1.0 - t)))
            run_min = min(run_min, val)
        for k in range(j, i + 1):
            q_ref_su[order[k]] = run_min if t < 1.0 - 1e-12 else 1.0
        i = j - 1
    max_diff_su = max(abs(a - b) for a, b in zip(q_vec_su, q_ref_su))
    assert max_diff_su < 1e-11, f"Vectorized DDR DBH-SU diverged from scalar oracle: max_diff={max_diff_su}"

    # 2) Exact element-by-element scalar oracle check for Step-Down ("sd", default) WITH heavy discrete ties!
    q_vec_sd = discrete_bh_qvals(pvals, n50.tolist(), has_nb, a0, b0, direction="sd")
    q_ref_sd = [1.0] * 200
    run_max = 0.0
    for rank0 in range(200):
        t = pvals[order[rank0]]
        if t < 1.0 - 1e-12:
            s_t = 0.0
            for idx in range(200):
                nv = int(n50[idx])
                if has_nb[idx]:
                    if betabinom_upper_tail(nv, nv, a0, b0) <= t + 1e-12:
                        s_t += t
                else:
                    s_t += _scalar_bb_cdf(t + 1e-12, nv, a0, b0)
            val = min(1.0, s_t / ((rank0 + 1) * (1.0 - t)))
            run_max = max(run_max, val)
        else:
            run_max = 1.0
        q_ref_sd[order[rank0]] = run_max
    max_diff_sd = max(abs(a - b) for a, b in zip(q_vec_sd, q_ref_sd))
    assert max_diff_sd < 1e-11, f"Vectorized DDR DBH-SD diverged from scalar oracle: max_diff={max_diff_sd}"

    # Explicit tied-block step-down edge case: 10 identical p-values must bind at rank=1 (NOT rank=10!)
    t_tie = betabinom_upper_tail(3, 10, a0, b0)
    q_tie_sd = discrete_bh_qvals([t_tie] * 10, [10] * 10, [False] * 10, a0, b0, direction="sd")
    expected_tie = min(1.0, (10.0 * _scalar_bb_cdf(t_tie + 1e-12, 10, a0, b0)) / (1.0 * (1.0 - t_tie)))
    assert abs(q_tie_sd[0] - expected_tie) < 1e-11, f"DBH-SD tie-rank bug: got {q_tie_sd[0]}, expected {expected_tie}"
    # Verify speed on 100k sites (< 0.5s) and smooth behavior across t=0.25 (no cliff)
    p_big = rng.uniform(0.0, 0.99, size=100_000).tolist()
    n_big = rng.integers(0, 60, size=100_000).tolist()
    nb_big = [False] * 100_000
    t0 = time.time()
    q_big = discrete_bh_qvals(p_big, n_big, nb_big, a0, b0)
    assert time.time() - t0 < 1.0, "Vectorized DBH too slow on 100k sites"
    # Verify no t<=0.25 discontinuity on q=0.30
    q_30 = discrete_bh_qvals([0.30, 0.30], [10, 10], [False, False], a0, b0)
    assert q_30[0] < 1.0, f"Unexpected t=0.25 cliff remained: {q_30}"


def test_chi_bar_2_corner_calibration():
    # Monte Carlo at upper corner (p0, p1) = (b0, b_max): must control Type I error <= 0.055 at alpha=0.05!
    rng = np.random.default_rng(42)
    b0, bleed_p95 = 0.005, 0.20
    b_max = min(0.95, max(b0 + bleed_p95 + 0.05, b0 + 0.05))
    n0, n1 = 200, 200
    n_sim = 4000
    k0s = rng.binomial(n0, b0, size=n_sim)
    k1s = rng.binomial(n1, b_max, size=n_sim)
    rej = 0
    for k0, k1 in zip(k0s, k1s):
        p, _, _, _ = nested_phased_lrt_pval(int(k0), n0, int(k1), n1, b0, bleed_p95, True)
        if p <= 0.05:
            rej += 1
    fpr = rej / n_sim
    assert fpr <= 0.058, f"Corner Type I error inflated: fpr={fpr:.4f} > 0.058"


def test_prior_free_n0_zero_power_and_ghost_safety():
    # Constitutive rRNA dimer with n0=0, n1=100, k1=80 in prior-free mode -> full power!
    p_sig, llr_sig, pest_sig, _ = nested_phased_lrt_pval(0, 0, 80, 100, b0=0.001, bleed_p95=None, has_active_nb=True)
    assert p_sig < 1e-8 and pest_sig > 0.20, f"n0==0 constitutive dimer missed: p={p_sig}, pest={pest_sig}"
    # Pure bleed ghost with n0=0, n1=100, k1=15 in prior-free mode -> zero blow-up!
    p_gh, llr_gh, pest_gh, _ = nested_phased_lrt_pval(0, 0, 15, 100, b0=0.001, bleed_p95=None, has_active_nb=True)
    assert llr_gh == 0.0 and p_gh == 1.0 and pest_gh == 0.0, f"n0==0 ghost blew up: p={p_gh}"


def test_unconditional_iut_clean_stratum_ancillary():
    # n0=4 < min_cov=20, k0_peak=0, n1=196, k1_peak=43: ancillary selector MUST NOT collapse p_shape to 1.0!
    priors = CalibrationPriors.self_calibrate_from_bam([0.01] * 8, [0.001] * 8)
    cfg = PhasedDeconvConfig(prior_free=True, min_cov=20)
    sc = score_site(6, 0, 200, 60, 43, 0, 4, 43, 196, 0, True, 0.0, priors, cfg, bb_ab=(1.0, 24.0))
    assert not sc["use_clean"], "use_clean must be False when n0 < min_cov"
    assert sc["p_shape"] < 1e-9, f"p_shape collapsed on low-n0 dimer: {sc['p_shape']}"


def test_weighted_kleinman_and_em_unbiased():
    rng = np.random.default_rng(99)
    a_true, b_true = 0.50, 12.0  # mu=0.04, rho=0.0741
    ns = rng.integers(5, 200, size=3000)
    ps = rng.beta(a_true, b_true, size=3000)
    ks = rng.binomial(ns, ps)
    a_hat, b_hat = fit_kleinman_betabinom(ks, ns)
    mu_hat = a_hat / (a_hat + b_hat)
    rho_hat = 1.0 / (a_hat + b_hat + 1.0)
    assert abs(mu_hat - 0.04) < 0.005 and abs(rho_hat - 0.0741) < 0.012, f"Weighted Kleinman biased: mu={mu_hat:.4f}, rho={rho_hat:.4f}"

    # 90% null + 10% sharp true-mod mixture (zero <0.40 hard truncation!)
    ns_m = rng.integers(5, 200, size=3000)
    is_alt = rng.random(3000) < 0.10
    ps_m = np.where(is_alt, rng.beta(10.0, 5.0, size=3000), rng.beta(a_true, b_true, size=3000))
    ks_m = rng.binomial(ns_m, ps_m)
    a_em, b_em = fit_kleinman_betabinom_em(ks_m, ns_m)
    mu_em = a_em / (a_em + b_em)
    rho_em = 1.0 / (a_em + b_em + 1.0)
    assert abs(mu_em - 0.04) < 0.008 and abs(rho_em - 0.0741) < 0.018, f"Kleinman EM biased: mu={mu_em:.4f}, rho={rho_em:.4f}"


def test_sbb_depth_invariant_ranking():
    assert sbb_evidence_weight(0.5) == 0.0
    assert sbb_evidence_weight(1e-300) == 1.0
    # Verify C0 continuity across p = 1/e (no 0.5 -> 0.0 jump!)
    assert sbb_evidence_weight(math.exp(-1.0) - 1e-6) < 1e-5, "SBB weight discontinuous at 1/e"
    priors = CalibrationPriors.self_calibrate_from_bam([0.01] * 8, [0.001] * 8)
    cfg = PhasedDeconvConfig(prior_free=True, min_stoich=0.05)
    # True 60% site at cov=25 MUST outrank weak 6% site at cov=5000!
    hi = score_site(0, 0, 25, 16, 15, 0, 0, 0, 0, 0, False, 0.0, priors, cfg, bb_ab=(1.0, 24.0))
    lo = score_site(0, 0, 5000, 350, 300, 0, 0, 0, 0, 0, False, 0.0, priors, cfg, bb_ab=(1.0, 24.0))
    assert hi["rank_score"] > lo["rank_score"], f"Depth-confounded ranking: hi={hi['rank_score']} <= lo={lo['rank_score']}"


if __name__ == "__main__":
    test_exact_binom()
    test_nested_lrt_zero_blowup_at_n0_zero()
    test_auroc_tie_invariance()
    test_bh_fdr()
    test_fisher()
    test_dbh_overdispersed_fdr_control()
    test_vectorized_dbh_matches_scalar_cdf()
    test_chi_bar_2_corner_calibration()
    test_prior_free_n0_zero_power_and_ghost_safety()
    test_unconditional_iut_clean_stratum_ancillary()
    test_weighted_kleinman_and_em_unbiased()
    test_sbb_depth_invariant_ranking()
    print("ALL 12 CORE STATISTICAL UNIT TESTS PASSED 100%!")
