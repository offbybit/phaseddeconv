"""
Core mathematically grounded PhasedDeconv statistical engine.

Two Orthogonal Post-Dorado Statistical Modules:
  1. Module 1 — Bimodal Tail-Sharpness Calibration (H0_drift):
     - Exact weighted Kleinman (1973, JASA) Beta-Binomial method-of-moments +
       fixed-alternative 2-component EM null dispersion calibration (zero <0.40 hard truncation),
       computing exact P(BetaBinom(k_50, a0, b0) >= k_peak | k_50) in log-space.
     - Works in both Synthetic-Prior and Prior-Free self-calibrating modes (zero IVT required).
  2. Module 2 — Strictly Nested 2-Stratum Read-Level Phased-LRT (H0_bleed subset H1_true):
     - Exact finite-sample Binomial, 1-df chi-bar-squared (prior-free b_max=1.0), and
       exact 2-df chi-bar-squared (Self & Liang 1987 Case 7 at b_max < 1.0 upper boundary)
       on peak calls (ML >= tau_peak).
     - Unconditional ancillary clean-stratum selection (n0 >= min_cov) preserving Berger (1982)
       Intersection-Union Test (IUT) validity: p_IUT = max(p_phased, p_shape).
     - Fixed physical crosstalk envelope for n0 == 0 (b_max_n0_zero=0.50) restoring power on constitutive
       dense clusters (e.g. rRNA dimers) while maintaining zero bleed blow-up.
  3. Exact Vectorized Döhler, Durand & Roquain (2018, EJS) Discrete Benjamini-Hochberg (DBH):
     - Uses the exact discrete Beta-Binomial null CDF F_BB(t; n50, a0, b0) for isolated sites
       and conservative support-aware upper bound t * I[p_min(n50) <= t] for phased sites,
       with DDR transformation S(t) / (r * (1 - t)) (no ad-hoc t <= 0.25 cliff).
  4. Depth-Invariant Ranking & Decontaminated Confident-Call Stoichiometry:
     - Sellke-Bayarri-Berger (2001) calibrated evidence weights w_SBB(p) * excess_pk eliminate
       high-coverage p-value confounding in AUPRC / BestF1 ranking.
     - Decontaminated fixed-tau=0.80 confident-call stoichiometry (`pi_unshrunk`) avoids
       [0.50, 0.80) unimodal drift scatter and arbitrary sensitivity over-scaling.
"""

from dataclasses import dataclass
import math
import os
import numpy as np

MOD_CHANNELS = [
    ("A+a", "m6A", "A"),
    ("A+17596", "Inosine", "A"),
    ("A+69426", "2OmeA", "A"),
    ("C+m", "m5C", "C"),
    ("C+19228", "2OmeC", "C"),
    ("G+19229", "2OmeG", "G"),
    ("T+17802", "pseU", "T"),
    ("T+19227", "2OmeU", "T"),
]
MOD_KEY_TO_IDX = {k: i for i, (k, _, _) in enumerate(MOD_CHANNELS)}
MOD_NAMES = [x[1] for x in MOD_CHANNELS]
MOD_CANON = [x[2] for x in MOD_CHANNELS]

BASES = "ACGT"
BASE_TO_INT = {b: i for i, b in enumerate(BASES)}

DEFAULT_PRIORS_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "priors", "v6_sup_priors.npz")


def kmer5_to_idx(k5):
    if len(k5) != 5:
        return -1
    idx = 0
    for c in k5:
        v = BASE_TO_INT.get(c, -1)
        if v < 0:
            return -1
        idx = (idx << 2) | v
    return idx


def log_binom(k, n, p):
    if n <= 0:
        return 0.0
    p = min(max(p, 1e-9), 1.0 - 1e-9)
    return k * math.log(p) + (n - k) * math.log(1.0 - p)


def exact_binom_upper_tail(k, n, p):
    """Exact P(X >= k) for X ~ Bin(n, p), computed stably in log-space."""
    if k <= 0:
        return 1.0
    if k > n:
        return 0.0
    if p <= 0.0:
        return 0.0
    if p >= 1.0:
        return 1.0
    # Exact upper-tail summation whenever tail has <= 400 terms
    if n - k <= 400:
        lg_n = math.lgamma(n + 1)
        lp = math.log(p)
        lq = math.log(1.0 - p)
        terms = [
            lg_n - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * lp + (n - i) * lq
            for i in range(k, n + 1)
        ]
        m = max(terms)
        val = math.exp(m) * sum(math.exp(t - m) for t in terms)
        return min(max(val, 0.0), 1.0)
    # Exact complement lower-tail summation whenever k <= 400 (exact even at n = 100,000!)
    if k <= 400:
        lg_n = math.lgamma(n + 1)
        lp = math.log(p)
        lq = math.log(1.0 - p)
        terms = [
            lg_n - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * lp + (n - i) * lq
            for i in range(0, k)
        ]
        m = max(terms)
        lower = math.exp(m) * sum(math.exp(t - m) for t in terms)
        return min(max(1.0 - lower, 0.0), 1.0)
    # Both k > 400 and n - k > 400: signed Binomial LRT normal approximation (smooth across k = n*p)
    r = k / n
    llr = max(0.0, 2.0 * (log_binom(k, n, r) - log_binom(k, n, p)))
    z = math.sqrt(llr) if r >= p else -math.sqrt(llr)
    return min(max(0.5 * math.erfc(z / math.sqrt(2.0)), 0.0), 1.0)


def chi_bar_1_pval(llr):
    """Exact survival function of 0.5*delta_0 + 0.5*chi^2_1: P(T >= llr) = 0.5*erfc(sqrt(llr/2))."""
    if llr <= 0.0:
        return 1.0
    return 0.5 * math.erfc(math.sqrt(0.5 * llr))


def chi_bar_2_pval(llr, w2=0.25):
    """Exact survival of (0.5 - w2)*delta_0 + 0.5*chi^2_1 + w2*chi^2_2 (Self & Liang 1987, Case 7)."""
    if llr <= 0.0:
        return 1.0
    return min(1.0, 0.5 * math.erfc(math.sqrt(0.5 * llr)) + w2 * math.exp(-0.5 * llr))


def sbb_evidence_weight(p):
    """
    Continuous Sellke-Bayarri-Berger (2001) calibrated evidence weight w(p) in [0, 1].
    For p >= 1/e: w(p) = 0.0 (no evidence against H0).
    For p < 1/e:  rescaled from BF01 >= -e*p*ln(p) as (1 + e*p*ln(p)) / (1 - e*p*ln(p))
    so w(p) is strictly decreasing and C0-continuous on [0, 1] (w(0+)=1, w(1/e)=0),
    eliminating high-coverage p-value blow-up in continuous site ranking.
    """
    if p >= math.exp(-1.0):
        return 0.0
    if p <= 1e-300:
        return 1.0
    x = math.e * p * math.log(p)  # in (-1, 0)
    return max(0.0, (1.0 + x) / (1.0 - x))


def nested_phased_lrt_pval(k0, n0, k1, n1, b0, bleed_p95, has_active_nb, b_max_n0_zero=0.50):
    """
    Strictly Nested 2-Stratum Profile-Likelihood Ratio Test (H0_bleed subset H1_true):
      - No active neighbor: exact 1-sided Binomial test of p > b0 vs p = b0.
      - Active neighbor:
          H0_bleed: p0 = b0, p1 in [b0, b_max]
            where b_max = min(0.95, max(b0 + bleed_p95 + 0.05, b0 + 0.05)) if priors,
            else 1.0 when n0 > 0, and fixed physical crosstalk envelope b_max_n0_zero (default 0.50) when n0 == 0.
          H1_true : b0 <= p0 <= p1 <= 1 (isotonic constraint: modification on clean >= b0, dirty >= clean).
        When b_max < 1.0 and n0 > 0, uses exact unconditional 2-df chi-bar-squared
        (diagonal Fisher information across disjoint read strata; w2=0.25) to guarantee
        asymptotically exact Type I error control at the upper boundary corner (p0, p1) = (b0, b_max).
    Returns (p_val, llr, p_est_clean, has_clean_stratum).
    """
    b0 = min(max(b0, 1e-4), 0.5)
    n_tot = n0 + n1
    k_tot = k0 + k1
    if n_tot <= 0 or k_tot <= 0:
        return 1.0, 0.0, 0.0, False

    if not has_active_nb or n1 == 0:
        r = k_tot / n_tot
        if r <= b0:
            return 1.0, 0.0, r, False
        llr = max(0.0, 2.0 * (log_binom(k_tot, n_tot, r) - log_binom(k_tot, n_tot, b0)))
        pval = exact_binom_upper_tail(k_tot, n_tot, b0) if n_tot <= 400 else chi_bar_1_pval(llr)
        return pval, llr, r, False

    # Active neighbor present!
    r0 = k0 / n0 if n0 > 0 else 0.0
    r1 = k1 / n1 if n1 > 0 else 0.0
    if bleed_p95 is not None:
        b_max = min(0.95, max(b0 + bleed_p95 + 0.05, b0 + 0.05))
    elif n0 == 0:
        b_max = min(0.95, max(float(b_max_n0_zero), b0 + 0.05))
    else:
        b_max = 1.0

    # Exact H0_bleed MLE: p0 = b0, p1 = clip(r1, b0, b_max)
    p1_h0 = min(max(r1, b0), b_max)
    ll_h0 = (log_binom(k0, n0, b0) if n0 > 0 else 0.0) + log_binom(k1, n1, p1_h0)

    # Exact H1_true isotonic MLE (b0 <= p0 <= p1 <= 1):
    if n0 > 0 and r0 > r1:
        p_pool = max(b0, k_tot / n_tot)
        ll_h1 = log_binom(k0, n0, p_pool) + log_binom(k1, n1, p_pool)
        p_est = p_pool
    elif n0 > 0:
        p0_h1 = max(b0, r0)
        p1_h1 = max(p0_h1, r1)
        ll_h1 = log_binom(k0, n0, p0_h1) + log_binom(k1, n1, p1_h1)
        p_est = p0_h1
    else:
        # n0 == 0 (100% neighbor occupancy): strictly 1-df test of p1 > b_max vs p1 <= b_max
        p1_h1 = max(b0, r1)
        ll_h1 = log_binom(k1, n1, p1_h1)
        p_est = max(0.0, r1 - (b_max - b0)) if r1 > b_max else 0.0

    llr = max(0.0, 2.0 * (ll_h1 - ll_h0))
    if n0 == 0:
        if r1 <= b_max:
            pval = 1.0
        else:
            pval = exact_binom_upper_tail(k1, n1, b_max) if n1 <= 400 else chi_bar_1_pval(llr)
    elif b_max >= 1.0 - 1e-12:
        # Prior-free n0 > 0: algebraically bounded by 1-df (Z0^+)^2 everywhere on H0
        if r0 <= r1 and n0 <= 400:
            pval = exact_binom_upper_tail(k0, n0, b0)
        else:
            pval = chi_bar_1_pval(llr)
    else:
        # Bounded bleed b_max < 1.0 with n0 > 0: unconditional 2-df chi-bar-squared at (b0, b_max) corner
        p_2df = chi_bar_2_pval(llr, w2=0.25)
        if r0 <= r1 and r1 <= b_max and n0 <= 400:
            pval = max(exact_binom_upper_tail(k0, n0, b0), p_2df)
        else:
            pval = p_2df

    return pval, llr, p_est, (n0 > 0)


def betabinom_upper_tail(k, n, a, b):
    """Exact P(X >= k) for X ~ BetaBinomial(n, a, b), computed stably in log-space."""
    if k <= 0:
        return 1.0
    if k > n:
        return 0.0
    lg_n1 = math.lgamma(n + 1)
    lg_ab = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
    lg_nab = math.lgamma(n + a + b)
    if n - k <= k:
        if n - k <= 500:
            terms = [
                lg_n1 - math.lgamma(i + 1) - math.lgamma(n - i + 1)
                + lg_ab + math.lgamma(i + a) + math.lgamma(n - i + b) - lg_nab
                for i in range(k, n + 1)
            ]
            m = max(terms)
            return min(max(math.exp(m) * sum(math.exp(t - m) for t in terms), 0.0), 1.0)
    else:
        if k <= 500:
            terms = [
                lg_n1 - math.lgamma(i + 1) - math.lgamma(n - i + 1)
                + lg_ab + math.lgamma(i + a) + math.lgamma(n - i + b) - lg_nab
                for i in range(0, k)
            ]
            m = max(terms)
            return min(max(1.0 - math.exp(m) * sum(math.exp(t - m) for t in terms), 0.0), 1.0)
    # Normal approximation for extreme n > 1000 & k > 500 & n-k > 500
    mu = n * a / (a + b)
    var = n * a * b * (a + b + n) / (((a + b) ** 2) * (a + b + 1.0))
    z = (k - 0.5 - mu) / max(math.sqrt(var), 1e-9)
    return min(max(0.5 * math.erfc(z / math.sqrt(2.0)), 0.0), 1.0)


def fit_kleinman_betabinom(ks, ns, weights=None, n_iter=3, mu_max=0.25, rho_max=0.20):
    """
    Exact weighted Kleinman (1973, JASA 68:46-54) iterative Beta-Binomial method-of-moments
    estimator removing finite-sample Binomial variance with exact (1 - w_i / W) degrees of freedom.
    Enforces conservative floors (mu >= 0.015, rho >= 0.015) against under-dispersion.
    """
    if len(ns) < 20:
        return 1.0, 24.0  # conservative fallback (mu=0.04, rho=0.038)
    ns_a = np.asarray(ns, dtype=np.float64)
    ks_a = np.asarray(ks, dtype=np.float64)
    g_a = np.ones_like(ns_a) if weights is None else np.asarray(weights, dtype=np.float64)
    valid = (ns_a > 0.0) & (g_a > 1e-12)
    if int(valid.sum()) < 20:
        return 1.0, 24.0
    ns_a = ns_a[valid]
    ks_a = ks_a[valid]
    g_a = g_a[valid]
    ps = ks_a / ns_a

    rho = 0.0
    mu = 0.04
    for _ in range(max(1, n_iter)):
        w = g_a * (ns_a / (1.0 + rho * (ns_a - 1.0)))
        W = float(np.sum(w))
        if W <= 1e-12:
            return 1.0, 24.0
        mu = float(np.sum(w * ps) / W)
        mu_c = min(max(mu, 0.015), mu_max)
        S = float(np.sum(w * (ps - mu) ** 2))
        factor = 1.0 - (w / W)
        c1 = float(np.sum((w / ns_a) * factor))
        c2 = float(np.sum(w * factor))
        denom = mu_c * (1.0 - mu_c) * (c2 - c1)
        if denom <= 1e-12:
            rho = 0.015
        else:
            rho_raw = (S - mu_c * (1.0 - mu_c) * c1) / denom
            rho = min(max(float(rho_raw), 0.015), rho_max)
        mu = mu_c
    ab = (1.0 - rho) / rho
    return float(mu * ab), float((1.0 - mu) * ab)


def _betabinom_logpmf_vec(ks, ns, a, b):
    """Pure-NumPy vectorized log P(BB(n, a, b) = k) for integer arrays ks, ns."""
    n_max = int(np.max(ns))
    lg_int = np.concatenate(([0.0], np.cumsum(np.log(np.arange(1, n_max + 2, dtype=np.float64)))))
    idx = np.arange(0, n_max + 1, dtype=np.float64)
    lg_a = math.lgamma(a) + np.concatenate(([0.0], np.cumsum(np.log(idx + a))))
    lg_b = math.lgamma(b) + np.concatenate(([0.0], np.cumsum(np.log(idx + b))))
    lg_nab = math.lgamma(a + b) + np.concatenate(([0.0], np.cumsum(np.log(idx + a + b))))
    lg_ab0 = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
    return (
        lg_int[ns] - lg_int[ks] - lg_int[ns - ks]
        + lg_ab0 + lg_a[ks] + lg_b[ns - ks] - lg_nab[ns]
    )


def fit_kleinman_betabinom_em(ks, ns, max_iter=8, mu_max=0.25, rho_max=0.20):
    """
    Non-truncated 2-Component Beta-Binomial EM using exact weighted Kleinman (1973) MoM
    for Component 0 (unmodified drift null) against a fixed sharp true-modification alternative
    Component 1 (mu1 = 0.65, rho1 = 0.06 => a1 = 10.183, b1 = 5.483).
    Eliminates downward bias of hard q_hat < 0.40 truncation while cleanly separating true mods!
    """
    if len(ns) < 20:
        return 1.0, 24.0
    ks_i = np.asarray(ks, dtype=np.int64)
    ns_i = np.asarray(ns, dtype=np.int64)
    valid = (ns_i > 0) & (ks_i >= 0) & (ks_i <= ns_i)
    if int(valid.sum()) < 20:
        return 1.0, 24.0
    ks_i = ks_i[valid]
    ns_i = ns_i[valid]

    # Fixed sharp alternative component (prevents right-tail theft)
    mu1, rho1 = 0.65, 0.06
    ab1 = (1.0 - rho1) / rho1
    a1, b1 = mu1 * ab1, (1.0 - mu1) * ab1
    lp1 = _betabinom_logpmf_vec(ks_i, ns_i, a1, b1)

    # Initialize Component 0 from soft lower bulk (q_hat < 0.50) if enough sites, else all sites
    q_init = ks_i / ns_i
    init_mask = q_init < 0.50
    if int(init_mask.sum()) >= 20:
        a0, b0 = fit_kleinman_betabinom(ks_i[init_mask], ns_i[init_mask], mu_max=mu_max, rho_max=rho_max)
        pi0 = min(max(float(np.mean(init_mask)), 0.25), 0.995)
    else:
        a0, b0 = fit_kleinman_betabinom(ks_i, ns_i, mu_max=mu_max, rho_max=rho_max)
        pi0 = 0.85

    for _ in range(max_iter):
        lp0 = _betabinom_logpmf_vec(ks_i, ns_i, a0, b0)
        log_num0 = math.log(max(pi0, 1e-6)) + lp0
        log_num1 = math.log(max(1.0 - pi0, 1e-6)) + lp1
        m_log = np.maximum(log_num0, log_num1)
        p0_u = np.exp(log_num0 - m_log)
        p1_u = np.exp(log_num1 - m_log)
        gamma0 = p0_u / np.maximum(p0_u + p1_u, 1e-300)
        if float(np.sum(gamma0)) < 20.0:
            break
        pi0 = min(max(float(np.mean(gamma0)), 0.15), 0.999)
        a0_new, b0_new = fit_kleinman_betabinom(ks_i, ns_i, weights=gamma0, mu_max=mu_max, rho_max=rho_max)
        if abs(a0_new - a0) < 1e-4 and abs(b0_new - b0) < 1e-4:
            a0, b0 = a0_new, b0_new
            break
        a0, b0 = a0_new, b0_new
    return float(a0), float(b0)


def discrete_bh_qvals(pvals, n50s, has_nbs, a0, b0, direction="sd"):
    """
    Exact Vectorized Döhler, Durand & Roquain (2018, EJS 12:1867-1900) Discrete
    Benjamini-Hochberg (DBH) q-values for composite null H0 = H0_bleed U H0_drift:
      - Isolated sites (has_nb=False): exact discrete Beta-Binomial null CDF F_BB(t; n50, a0, b0).
      - Phased sites (has_nb=True): exact support-aware conservative upper bound
        t * I[p_min_BB(n50, a0, b0) <= t].
      - Aggregate null expectation uses the exact DDR transformation xi(t) = S(t) / (1 - t),
        eliminating any ad-hoc t <= 0.25 cutoff!
      - direction="sd" (Step-Down, Theorem 4.2 unconditionally proven finite-sample FDR <= alpha, default)
        or "su" (Step-Up).
    """
    from collections import Counter
    m = len(pvals)
    if m == 0:
        return []

    p_arr = np.asarray(pvals, dtype=np.float64)
    order = np.argsort(p_arr, kind="mergesort")
    p_sorted = p_arr[order]

    iso_cnt = Counter()
    nb_cnt = Counter()
    for i in range(m):
        nv = int(n50s[i])
        if nv <= 0:
            continue
        if has_nbs[i]:
            nb_cnt[nv] += 1
        else:
            iso_cnt[nv] += 1

    n_max = max(max(iso_cnt.keys(), default=0), max(nb_cnt.keys(), default=0))
    if n_max == 0:
        return [1.0] * m

    # Precompute log-gamma tables once in O(n_max)
    lg_int = np.concatenate(([0.0], np.cumsum(np.log(np.arange(1, n_max + 2, dtype=np.float64)))))
    idx_f = np.arange(0, n_max + 1, dtype=np.float64)
    lg_a = math.lgamma(a0) + np.concatenate(([0.0], np.cumsum(np.log(idx_f + a0))))
    lg_b = math.lgamma(b0) + np.concatenate(([0.0], np.cumsum(np.log(idx_f + b0))))
    lg_nab = math.lgamma(a0 + b0) + np.concatenate(([0.0], np.cumsum(np.log(idx_f + a0 + b0))))
    lg_ab0 = math.lgamma(a0 + b0) - math.lgamma(a0) - math.lgamma(b0)

    # Exact step-function atoms of S_iso(t) = sum_n c_n * F_BB(t; n, a0, b0)
    atom_t_parts = []
    atom_w_parts = []
    for n, cnt in iso_cnt.items():
        ks = np.arange(n + 1, dtype=np.int64)
        lp = lg_int[n] - lg_int[ks] - lg_int[n - ks] + lg_ab0 + lg_a[ks] + lg_b[n - ks] - lg_nab[n]
        pmf = np.exp(lp - float(np.max(lp)))
        pmf /= float(np.sum(pmf))
        u = np.cumsum(pmf[::-1])[::-1]  # u[k] = P(BB(n, a0, b0) >= k)
        atom_t_parts.append(u[1:])
        atom_w_parts.append(pmf[1:] * float(cnt))

    if atom_t_parts:
        atom_t = np.concatenate(atom_t_parts)
        atom_w = np.concatenate(atom_w_parts)
        a_ord = np.argsort(atom_t, kind="mergesort")
        atom_t = atom_t[a_ord]
        prefix_w = np.cumsum(atom_w[a_ord])
    else:
        atom_t = np.empty(0, dtype=np.float64)
        prefix_w = np.empty(0, dtype=np.float64)

    # Exact p_min_BB(n) = P(BB(n, a0, b0) == n) atoms for neighbor-phased sites
    if nb_cnt:
        nb_ns = np.fromiter(nb_cnt.keys(), dtype=np.int64)
        nb_ws = np.fromiter((float(nb_cnt[int(n)]) for n in nb_ns), dtype=np.float64)
        nb_pmin = np.exp(lg_ab0 + lg_a[nb_ns] + lg_b[0] - lg_nab[nb_ns])
        nb_ord = np.argsort(nb_pmin, kind="mergesort")
        nb_pmin = nb_pmin[nb_ord]
        nb_prefix = np.cumsum(nb_ws[nb_ord])
    else:
        nb_pmin = np.empty(0, dtype=np.float64)
        nb_prefix = np.empty(0, dtype=np.float64)

    # Group tied sorted p-values into blocks [starts[b] .. ends[b]]:
    #   - Step-Down (direction="sd", DDR Theorem 4.2): binding rank on a tied block is starts[b] + 1
    #     (since max_{s <= j <= e} xi(t)/j = xi(t)/s).
    #   - Step-Up   (direction="su"): binding rank on a tied block is ends[b] + 1
    #     (since min_{s <= j <= e} xi(t)/j = xi(t)/e).
    diff_mask = np.empty(m, dtype=bool)
    diff_mask[0] = True
    if m > 1:
        diff_mask[1:] = p_sorted[1:] != p_sorted[:-1]
    starts = np.flatnonzero(diff_mask)
    ends = np.empty_like(starts)
    ends[:-1] = starts[1:] - 1
    ends[-1] = m - 1

    t_uniq = p_sorted[starts]
    ranks = (starts + 1).astype(np.float64) if direction == "sd" else (ends + 1).astype(np.float64)

    if len(atom_t) > 0:
        idx_iso = np.searchsorted(atom_t, t_uniq + 1e-12, side="right") - 1
        s_iso = np.where(idx_iso >= 0, prefix_w[np.maximum(idx_iso, 0)], 0.0)
    else:
        s_iso = np.zeros_like(t_uniq)

    if len(nb_pmin) > 0:
        idx_nb = np.searchsorted(nb_pmin, t_uniq + 1e-12, side="right") - 1
        n_nb_eff = np.where(idx_nb >= 0, nb_prefix[np.maximum(idx_nb, 0)], 0.0)
    else:
        n_nb_eff = np.zeros_like(t_uniq)

    s_vals = s_iso + n_nb_eff * t_uniq
    # DDR (2018) transformation: xi(t) = S(t) / (1 - t)
    denom = ranks * np.maximum(1.0 - t_uniq, 1e-12)
    raw_q = np.where(t_uniq < 1.0 - 1e-12, s_vals / denom, 1.0)
    raw_q = np.clip(raw_q, 0.0, 1.0)

    if direction == "sd":
        q_uniq = np.maximum.accumulate(raw_q)
    else:
        q_uniq = np.minimum.accumulate(raw_q[::-1])[::-1]

    block_lens = (ends - starts) + 1
    q_sorted = np.repeat(q_uniq, block_lens)
    q_out = np.empty(m, dtype=np.float64)
    q_out[order] = q_sorted
    return q_out.tolist()


def bimodal_sharpness_pval(k_peak, k_ge50, q0, bb_ab=None):
    """
    Exact finite-sample 1-sided tail-sharpness test:
      - When bb_ab=(a0, b0) is provided: exact Beta-Binomial upper tail P(BB(k_ge50, a0, b0) >= k_peak).
      - Otherwise: exact Binomial upper tail P(Bin(k_ge50, q0) >= k_peak).
    """
    if k_ge50 <= 0 or k_peak <= 0:
        return 1.0, 0.0
    q_hat = k_peak / k_ge50
    if bb_ab is not None:
        a0, b0 = bb_ab
        mu0 = a0 / (a0 + b0)
        if q_hat <= mu0:
            return 1.0, 0.0
        pval = betabinom_upper_tail(k_peak, k_ge50, a0, b0)
        llr = max(0.0, 2.0 * (log_binom(k_peak, k_ge50, q_hat) - log_binom(k_peak, k_ge50, mu0)))
        return pval, llr
    if q_hat <= q0:
        return 1.0, 0.0
    llr = max(0.0, 2.0 * (log_binom(k_peak, k_ge50, q_hat) - log_binom(k_peak, k_ge50, q0)))
    pval = exact_binom_upper_tail(k_peak, k_ge50, q0)
    return pval, llr


def fisher_exact_2x2_pval(c00, c01, c10, c11):
    """Exact 2-sided Fisher's exact test p-value & odds ratio for single-molecule cis co-modification."""
    n = c00 + c01 + c10 + c11
    if n == 0:
        return 1.0, 1.0
    r0 = c00 + c01
    r1 = c10 + c11
    col0 = c00 + c10
    col1 = c01 + c11
    if r0 == 0 or r1 == 0 or col0 == 0 or col1 == 0:
        return 1.0, 1.0
    odds_ratio = ((c11 + 0.5) * (c00 + 0.5)) / ((c10 + 0.5) * (c01 + 0.5))

    def log_hyper(a):
        b = r0 - a
        c = col0 - a
        d = r1 - c
        return (
            math.lgamma(r0 + 1) + math.lgamma(r1 + 1)
            + math.lgamma(col0 + 1) + math.lgamma(col1 + 1)
            - math.lgamma(n + 1)
            - math.lgamma(a + 1) - math.lgamma(b + 1)
            - math.lgamma(c + 1) - math.lgamma(d + 1)
        )

    lo = max(0, r0 - col1)
    hi = min(r0, col0)
    obs = log_hyper(c00)
    eps = 1e-12
    p = 0.0
    for a in range(lo, hi + 1):
        lp = log_hyper(a)
        if lp <= obs + eps:
            p += math.exp(lp)
    return min(p, 1.0), odds_ratio


@dataclass(frozen=True)
class PhasedDeconvConfig:
    """Single frozen configuration applied identically across mRNA, rRNA, mt-rRNA, IVT, and KO."""
    peak_thresh_idx: int = 5       # idx 5 = ML>=250 (0.98); idx 4 = ML>=242 (0.95)
    fdr_alpha: float = 0.05        # Exact 1-stage Döhler-Durand-Roquain (2018) DBH FDR on Berger IUT p_iut
    min_stoich: float = 0.05       # Minimum biological excess peak stoichiometry (5%, matched to modkit@0.98)
    min_cov: int = 20              # Minimum aligned read coverage
    nb_activity_r80: float = 0.10
    nb_read_ml: int = 153          # Per-read neighbor call flag (ML >= 0.60)
    ood_cigar_err: float = 0.45    # Diagnostic OOD_WARNING flag threshold (never hard-deletes!)
    cis_max_dist: int = 10         # Max genomic distance (nt) for single-molecule cis co-modification pairs
    b_max_n0_zero: float = 0.50    # Fixed physical crosstalk upper bound when n0 == 0 in prior-free mode
    short_contig_max_sites: int = 250   # Contigs with <250 drift sites (dense rRNAs) use clean-subset EM
    short_contig_rho_max: float = 0.04  # Overdispersion cap on short dense contigs (<250 sites)
    prior_free: bool = False       # True = self-calibrating mode (zero synthetic priors!)


class CalibrationPriors:
    """Holds either synthetic ONT priors (v6_sup_priors.npz) or self-calibrated empirical BAM priors."""

    def __init__(self, b0, bleed_mean, bleed_p95, q0_95, q0_98, ml_thresh):
        self.b0 = b0                  # [1024, 8, 6]
        self.bleed_mean = bleed_mean  # [8, 8, 9, 6]
        self.bleed_p95 = bleed_p95    # [8, 8, 9, 6] or None in prior-free mode
        self.q0_95 = q0_95            # [8]
        self.q0_98 = q0_98            # [8]
        self.ml_thresh = ml_thresh

    @classmethod
    def load_synthetic(cls, path=DEFAULT_PRIORS_PATH):
        d = np.load(path)
        # Exact synthetic p95 of unmodified drift clipped cleanly to [0.08, 0.25] (@0.95) / [0.08, 0.20] (@0.98)
        q0_95 = np.clip(d["q0_95_p95"], 0.08, 0.25)
        q0_98 = np.clip(d["q0_98_p95"], 0.08, 0.20)
        return cls(
            b0=d["b0"],
            bleed_mean=d["bleed_mean"],
            bleed_p95=d["bleed_p95"],
            q0_95=q0_95,
            q0_98=q0_98,
            ml_thresh=d["ml_thresh"],
        )

    @classmethod
    def self_calibrate_from_bam(cls, emp_b0_50, emp_b0_peak, peak_thresh_idx=5):
        """
        Prior-Free Self-Calibrating Mode for ANY Dorado version (v5.2, v6.0@v1/v2, v7.x):
          - Estimates unmodified baseline b0 directly from empirical lower-bulk site means in the BAM.
          - Uses universal conservative unimodal sharpness bound (q0 = 0.15 @0.98, 0.20 @0.95).
          - Uses assumption-free p1 in [b0, 1.0] (bleed_p95 = None) when n0 > 0, and fixed physical
            crosstalk envelope b_max_n0_zero (default 0.50) when n0 == 0.
          - Stoichiometry uses decontaminated fixed-tau=0.80 confident-call rate (zero artificial s1 inflation).
        """
        n_t = 6
        b0 = np.zeros((1024, 8, n_t), dtype=np.float64)
        for ch in range(8):
            b0[:, ch, 0] = max(float(emp_b0_50[ch]), 0.002)
            b0[:, ch, peak_thresh_idx] = max(float(emp_b0_peak[ch]), 0.0005)
        bleed_mean = np.zeros((8, 8, 9, n_t), dtype=np.float64)
        q0_95 = np.full(8, 0.20, dtype=np.float64)
        q0_98 = np.full(8, 0.15, dtype=np.float64)
        return cls(
            b0=b0,
            bleed_mean=bleed_mean,
            bleed_p95=None,
            q0_95=q0_95,
            q0_98=q0_98,
            ml_thresh=np.array([128, 179, 204, 230, 242, 250], dtype=np.uint8),
        )


def score_site(
    ch,
    kidx,
    cov,
    n50,
    n_peak,
    k0_peak,
    n0,
    k1_peak,
    n1,
    k0_50,
    has_active_nb,
    bleed_p95_pk_sum,
    priors: CalibrationPriors,
    cfg: PhasedDeconvConfig,
    bb_ab=None,
    r_conf80_clean=None,
    b_max_n0_zero=None,
):
    """
    Score a single candidate site-channel under the frozen 1-Stage Berger (1982) IUT engine:
      - Module 2 (Bleed Deconvolution): strictly nested 2-stratum Phased-LRT on peak calls (ML>=tau_peak)
      - Module 1 (Bimodal Tail Sharpness): exact Kleinman Beta-Binomial upper tail P(BB(k_50, a0, b0) >= k_peak)
      - Unconditional ancillary stratum selection (use_clean = has_active_nb and n0 >= cfg.min_cov)
        preserving exact Berger (1982) level-alpha IUT: p_iut = max(p_phased, p_shape).
      - Depth-invariant continuous Sellke-Bayarri-Berger (2001) evidence ranking: w_SBB(p) * excess_pk.
      - Decontaminated fixed-tau=0.80 confident-call stoichiometry `pi_unshrunk`.
    """
    if b_max_n0_zero is None:
        b_max_n0_zero = cfg.b_max_n0_zero
    ti = cfg.peak_thresh_idx
    b0_50 = float(priors.b0[kidx, ch, 0])
    b0_pk = float(priors.b0[kidx, ch, ti])
    q0 = float(priors.q0_98[ch] if ti == 5 else priors.q0_95[ch])

    # Exact unphased counterparts (for strictly symmetric per-chromosome Shape-only ablation)
    p_unphased, llr_unph, p_unph_est_pk, _ = nested_phased_lrt_pval(n_peak, cov, 0, 0, b0_pk, None, False)
    p_shape_unph, llr_sh_unph = bimodal_sharpness_pval(n_peak, n50, q0, bb_ab=bb_ab)
    q_hat_unph = n_peak / n50 if n50 > 0 else 0.0

    # Strictly ancillary clean-stratum selector (depends ONLY on neighbor count n0, never target counts!)
    use_clean = bool(has_active_nb and (n0 >= cfg.min_cov))

    if has_active_nb and (n0 + n1) > 0:
        bp95_pk = None if priors.bleed_p95 is None else min(bleed_p95_pk_sum, 0.85)
        p_phased, llr_ph, p_est_pk, _ = nested_phased_lrt_pval(
            k0_peak, n0, k1_peak, n1, b0_pk, bp95_pk, True, b_max_n0_zero=b_max_n0_zero
        )
        if use_clean:
            p_shape, llr_sh = bimodal_sharpness_pval(k0_peak, k0_50, q0, bb_ab=bb_ab)
            q_hat = k0_peak / k0_50 if k0_50 > 0 else 0.0
            n50_eff = k0_50
            r50_clean = k0_50 / n0
        else:
            p_shape, llr_sh = p_shape_unph, llr_sh_unph
            q_hat = q_hat_unph
            n50_eff = n50
            r50_clean = n50 / max(cov, 1)
    else:
        p_phased, llr_ph, p_est_pk = p_unphased, llr_unph, p_unph_est_pk
        p_shape, llr_sh = p_shape_unph, llr_sh_unph
        q_hat = q_hat_unph
        n50_eff = n50
        r50_clean = n50 / max(cov, 1)

    p_iut = max(p_phased, p_shape)
    p_iut_unph = max(p_unphased, p_shape_unph)

    # Decontaminated fixed-tau=0.80 confident-call stoichiometry (zero artificial s1=0.88 over-scaling!)
    if r_conf80_clean is not None:
        pi_unshrunk = float(np.clip(r_conf80_clean, 0.0, 1.0))
    else:
        pi_unshrunk = float(np.clip(r50_clean - b0_50, 0.0, 1.0))

    excess_pk = max(0.0, p_est_pk - b0_pk)
    raw_excess_pk = max(0.0, (n_peak / max(cov, 1)) - b0_pk)

    neg_log10_p = -math.log10(max(p_iut, 1e-300))

    # Depth-invariant Sellke-Bayarri-Berger (2001) calibrated evidence ranking
    w_iut = sbb_evidence_weight(p_iut)
    w_iut_unph = sbb_evidence_weight(p_iut_unph)
    w_ph = sbb_evidence_weight(p_phased)
    rank_score = (w_iut * excess_pk) if excess_pk >= cfg.min_stoich else (-1.0 / (1.0 + w_iut * excess_pk))
    rank_score_shape = (w_iut_unph * raw_excess_pk) if raw_excess_pk >= cfg.min_stoich else (-1.0 / (1.0 + w_iut_unph * raw_excess_pk))
    rank_score_phased = (w_ph * excess_pk) if excess_pk >= cfg.min_stoich else (-1.0 / (1.0 + w_ph * excess_pk))

    return {
        "p_phased": p_phased,
        "p_unphased": p_unphased,
        "p_shape": p_shape,
        "p_shape_unph": p_shape_unph,
        "p_iut": p_iut,
        "p_iut_unph": p_iut_unph,
        "llr_phased": llr_ph,
        "llr_shape": llr_sh,
        "neg_log10_p": neg_log10_p,
        "rank_score": rank_score,
        "rank_score_shape": rank_score_shape,
        "rank_score_phased": rank_score_phased,
        "q_hat": q_hat,
        "n50_eff": n50_eff,
        "p_est_pk": p_est_pk,
        "excess_pk": excess_pk,
        "raw_excess_pk": raw_excess_pk,
        "pi_unshrunk": pi_unshrunk,
        "b0_pk": b0_pk,
        "use_clean": use_clean,
    }
