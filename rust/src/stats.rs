//! Exact 100% safe pure-Rust port of phaseddeconv/core.py & phaseddeconv/metrics.py
//! (zero external crates, zero C-library FFI — portable across Linux, macOS, and Windows).

use std::collections::HashMap;

/// High-accuracy pure-Rust Lanczos (g = 7, 9-term) log-Gamma for x > 0 (< 2e-15 relative error).
#[inline]
pub fn c_lgamma(x: f64) -> f64 {
    const COEF: [f64; 9] = [
        0.99999999999980993,
        676.5203681218851,
        -1259.1392167224028,
        771.32342877765313,
        -176.61502916214059,
        12.507343278686905,
        -0.13857109526572012,
        9.9843695780195716e-6,
        1.5056327351493116e-7,
    ];
    const HALF_LN_2PI: f64 = 0.91893853320467274178032973640562;
    if x < 0.5 {
        // Reflection formula (unused in Beta-Binomial/Binomial where x > 0, kept for completeness)
        let pi = std::f64::consts::PI;
        return pi.ln() - (pi * x).sin().abs().ln() - c_lgamma(1.0 - x);
    }
    let z = x - 1.0;
    let mut a = COEF[0];
    for (i, &c) in COEF.iter().enumerate().skip(1) {
        a += c / (z + (i as f64));
    }
    let t = z + 7.5;
    HALF_LN_2PI + (z + 0.5) * t.ln() - t + a.ln()
}

/// High-accuracy pure-Rust Cody (1969) rational Chebyshev erfc(x) (< 1e-15 relative error).
pub fn c_erfc(x: f64) -> f64 {
    if x.is_nan() {
        return f64::NAN;
    }
    let ax = x.abs();
    if ax < 0.46875 {
        // erf(x) = x * P(x^2) / Q(x^2), erfc(x) = 1 - erf(x)
        const A: [f64; 5] = [
            3.16112374387056560e00,
            1.13864154151050156e02,
            3.77485237685302021e02,
            3.20937758913846947e03,
            1.85777706184603153e-1,
        ];
        const B: [f64; 4] = [
            2.36012909523441209e01,
            2.44024637934444173e02,
            1.28261652607737228e03,
            2.84423683343917062e03,
        ];
        let ysq = x * x;
        let mut xnum = A[4] * ysq;
        let mut xden = ysq;
        for i in 0..3 {
            xnum = (xnum + A[i]) * ysq;
            xden = (xden + B[i]) * ysq;
        }
        let erf_x = x * (xnum + A[3]) / (xden + B[3]);
        return 1.0 - erf_x;
    }
    let res = if ax <= 4.0 {
        const C: [f64; 9] = [
            5.64188496988670089e-1,
            8.88314979438837594e00,
            6.61191906371416295e01,
            2.98635138197400131e02,
            8.81952221241769090e02,
            1.71204761263407058e03,
            2.05107837782607147e03,
            1.23033935479799725e03,
            2.15311535474403846e-8,
        ];
        const D: [f64; 8] = [
            1.57449261107098347e01,
            1.17693950891312499e02,
            5.37181101862009858e02,
            1.62138957456669019e03,
            3.29079923573345963e03,
            4.36261909014324716e03,
            3.43936767414372164e03,
            1.23033935480374942e03,
        ];
        let mut xnum = C[8] * ax;
        let mut xden = ax;
        for i in 0..7 {
            xnum = (xnum + C[i]) * ax;
            xden = (xden + D[i]) * ax;
        }
        let r = (xnum + C[7]) / (xden + D[7]);
        let ysq = (ax * 16.0).floor() / 16.0;
        let del = (ax - ysq) * (ax + ysq);
        (-ysq * ysq).exp() * (-del).exp() * r
    } else if ax <= 26.543 {
        const P: [f64; 6] = [
            3.05326634961232344e-1,
            3.60344899949804439e-1,
            1.25781726111229246e-1,
            1.60837851487422766e-2,
            6.58749161529837803e-4,
            1.63153871373020978e-2,
        ];
        const Q: [f64; 5] = [
            2.56852019228982242e00,
            1.87295284992346047e00,
            5.27905102951428412e-1,
            6.05183413124413191e-2,
            2.33520497626869185e-3,
        ];
        const INV_SQRT_PI: f64 = 0.56418958354775628694807945156077;
        let ysq = 1.0 / (ax * ax);
        let mut xnum = P[5] * ysq;
        let mut xden = ysq;
        for i in 0..4 {
            xnum = (xnum + P[i]) * ysq;
            xden = (xden + Q[i]) * ysq;
        }
        let r = ysq * (xnum + P[4]) / (xden + Q[4]);
        let r2 = (INV_SQRT_PI - r) / ax;
        let ysq_f = (ax * 16.0).floor() / 16.0;
        let del = (ax - ysq_f) * (ax + ysq_f);
        (-ysq_f * ysq_f).exp() * (-del).exp() * r2
    } else {
        0.0
    };
    if x < 0.0 {
        2.0 - res
    } else {
        res
    }
}

pub const MOD_NAMES: [&str; 8] = [
    "m6A", "Inosine", "2OmeA", "m5C", "2OmeC", "2OmeG", "pseU", "2OmeU",
];
pub const MOD_CANON: [u8; 8] = [b'A', b'A', b'A', b'C', b'C', b'G', b'T', b'T'];
pub const MOD_CODE_SHORT: [&str; 8] = [
    "a", "17596", "69426", "m", "19228", "19229", "17802", "19227",
];

#[inline]
pub fn mod_key_to_idx(key: &str) -> Option<usize> {
    match key {
        "A+a" => Some(0),
        "A+17596" => Some(1),
        "A+69426" => Some(2),
        "C+m" => Some(3),
        "C+19228" => Some(4),
        "G+19229" => Some(5),
        "T+17802" => Some(6),
        "T+19227" => Some(7),
        _ => None,
    }
}

#[inline]
pub fn kmer5_to_idx(k5: &[u8; 5]) -> i32 {
    let mut idx = 0i32;
    for &c in k5 {
        let v = match c {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => return -1,
        };
        idx = (idx << 2) | v;
    }
    idx
}

#[inline]
pub fn log_binom(k: usize, n: usize, p: f64) -> f64 {
    if n == 0 {
        return 0.0;
    }
    let pc = p.clamp(1e-9, 1.0 - 1e-9);
    (k as f64) * pc.ln() + ((n - k) as f64) * (1.0 - pc).ln()
}

pub fn exact_binom_upper_tail(k: usize, n: usize, p: f64) -> f64 {
    if k == 0 {
        return 1.0;
    }
    if k > n || p <= 0.0 {
        return 0.0;
    }
    if p >= 1.0 {
        return 1.0;
    }
    if n - k <= 400 {
        let lg_n = c_lgamma((n + 1) as f64);
        let lp = p.ln();
        let lq = (1.0 - p).ln();
        let mut terms = Vec::with_capacity(n - k + 1);
        let mut m = f64::NEG_INFINITY;
        for i in k..=n {
            let t = lg_n - c_lgamma((i + 1) as f64) - c_lgamma((n - i + 1) as f64)
                + (i as f64) * lp
                + ((n - i) as f64) * lq;
            if t > m {
                m = t;
            }
            terms.push(t);
        }
        let s: f64 = terms.iter().map(|&t| (t - m).exp()).sum();
        return (m.exp() * s).clamp(0.0, 1.0);
    }
    if k <= 400 {
        let lg_n = c_lgamma((n + 1) as f64);
        let lp = p.ln();
        let lq = (1.0 - p).ln();
        let mut terms = Vec::with_capacity(k);
        let mut m = f64::NEG_INFINITY;
        for i in 0..k {
            let t = lg_n - c_lgamma((i + 1) as f64) - c_lgamma((n - i + 1) as f64)
                + (i as f64) * lp
                + ((n - i) as f64) * lq;
            if t > m {
                m = t;
            }
            terms.push(t);
        }
        let s: f64 = terms.iter().map(|&t| (t - m).exp()).sum();
        let lower = m.exp() * s;
        return (1.0 - lower).clamp(0.0, 1.0);
    }
    let r = (k as f64) / (n as f64);
    let llr = (2.0 * (log_binom(k, n, r) - log_binom(k, n, p))).max(0.0);
    let z = if r >= p { llr.sqrt() } else { -llr.sqrt() };
    (0.5 * c_erfc(z / std::f64::consts::SQRT_2)).clamp(0.0, 1.0)
}

#[inline]
pub fn chi_bar_1_pval(llr: f64) -> f64 {
    if llr <= 0.0 {
        return 1.0;
    }
    0.5 * c_erfc((0.5 * llr).sqrt())
}

#[inline]
pub fn chi_bar_2_pval(llr: f64, w2: f64) -> f64 {
    if llr <= 0.0 {
        return 1.0;
    }
    (0.5 * c_erfc((0.5 * llr).sqrt()) + w2 * (-0.5 * llr).exp()).min(1.0)
}

#[inline]
pub fn sbb_evidence_weight(p: f64) -> f64 {
    let inv_e = (-1.0_f64).exp();
    if p >= inv_e {
        return 0.0;
    }
    if p <= 1e-300 {
        return 1.0;
    }
    let x = std::f64::consts::E * p * p.ln();
    ((1.0 + x) / (1.0 - x)).max(0.0)
}

pub fn nested_phased_lrt_pval(
    k0: usize,
    n0: usize,
    k1: usize,
    n1: usize,
    b0_in: f64,
    bleed_p95: Option<f64>,
    has_active_nb: bool,
    b_max_n0_zero: f64,
) -> (f64, f64, f64, bool) {
    let b0 = b0_in.clamp(1e-4, 0.5);
    let n_tot = n0 + n1;
    let k_tot = k0 + k1;
    if n_tot == 0 || k_tot == 0 {
        return (1.0, 0.0, 0.0, false);
    }
    if !has_active_nb || n1 == 0 {
        let r = (k_tot as f64) / (n_tot as f64);
        if r <= b0 {
            return (1.0, 0.0, r, false);
        }
        let llr = (2.0 * (log_binom(k_tot, n_tot, r) - log_binom(k_tot, n_tot, b0))).max(0.0);
        let pval = if n_tot <= 400 {
            exact_binom_upper_tail(k_tot, n_tot, b0)
        } else {
            chi_bar_1_pval(llr)
        };
        return (pval, llr, r, false);
    }

    let r0 = if n0 > 0 { (k0 as f64) / (n0 as f64) } else { 0.0 };
    let r1 = (k1 as f64) / (n1 as f64);
    let b_max = if let Some(bp) = bleed_p95 {
        (b0 + bp + 0.05).max(b0 + 0.05).min(0.95)
    } else if n0 == 0 {
        b_max_n0_zero.max(b0 + 0.05).min(0.95)
    } else {
        1.0
    };

    let p1_h0 = r1.clamp(b0, b_max);
    let ll_h0 = (if n0 > 0 { log_binom(k0, n0, b0) } else { 0.0 }) + log_binom(k1, n1, p1_h0);

    let (ll_h1, p_est) = if n0 > 0 && r0 > r1 {
        let p_pool = b0.max((k_tot as f64) / (n_tot as f64));
        (log_binom(k0, n0, p_pool) + log_binom(k1, n1, p_pool), p_pool)
    } else if n0 > 0 {
        let p0_h1 = b0.max(r0);
        let p1_h1 = p0_h1.max(r1);
        (log_binom(k0, n0, p0_h1) + log_binom(k1, n1, p1_h1), p0_h1)
    } else {
        let p1_h1 = b0.max(r1);
        let pe = if r1 > b_max { (r1 - (b_max - b0)).max(0.0) } else { 0.0 };
        (log_binom(k1, n1, p1_h1), pe)
    };

    let llr = (2.0 * (ll_h1 - ll_h0)).max(0.0);
    let pval = if n0 == 0 {
        if r1 <= b_max {
            1.0
        } else if n1 <= 400 {
            exact_binom_upper_tail(k1, n1, b_max)
        } else {
            chi_bar_1_pval(llr)
        }
    } else if b_max >= 1.0 - 1e-12 {
        if r0 <= r1 && n0 <= 400 {
            exact_binom_upper_tail(k0, n0, b0)
        } else {
            chi_bar_1_pval(llr)
        }
    } else {
        let p_2df = chi_bar_2_pval(llr, 0.25);
        if r0 <= r1 && r1 <= b_max && n0 <= 400 {
            exact_binom_upper_tail(k0, n0, b0).max(p_2df)
        } else {
            p_2df
        }
    };

    (pval, llr, p_est, n0 > 0)
}

pub fn betabinom_upper_tail(k: usize, n: usize, a: f64, b: f64) -> f64 {
    if k == 0 {
        return 1.0;
    }
    if k > n {
        return 0.0;
    }
    let lg_n1 = c_lgamma((n + 1) as f64);
    let lg_ab = c_lgamma(a + b) - c_lgamma(a) - c_lgamma(b);
    let lg_nab = c_lgamma((n as f64) + a + b);
    if n - k <= k {
        if n - k <= 500 {
            let mut terms = Vec::with_capacity(n - k + 1);
            let mut m = f64::NEG_INFINITY;
            for i in k..=n {
                let t = lg_n1 - c_lgamma((i + 1) as f64) - c_lgamma((n - i + 1) as f64)
                    + lg_ab
                    + c_lgamma((i as f64) + a)
                    + c_lgamma(((n - i) as f64) + b)
                    - lg_nab;
                if t > m {
                    m = t;
                }
                terms.push(t);
            }
            let s: f64 = terms.iter().map(|&t| (t - m).exp()).sum();
            return (m.exp() * s).clamp(0.0, 1.0);
        }
    } else if k <= 500 {
        let mut terms = Vec::with_capacity(k);
        let mut m = f64::NEG_INFINITY;
        for i in 0..k {
            let t = lg_n1 - c_lgamma((i + 1) as f64) - c_lgamma((n - i + 1) as f64)
                + lg_ab
                + c_lgamma((i as f64) + a)
                + c_lgamma(((n - i) as f64) + b)
                - lg_nab;
            if t > m {
                m = t;
            }
            terms.push(t);
        }
        let s: f64 = terms.iter().map(|&t| (t - m).exp()).sum();
        return (1.0 - m.exp() * s).clamp(0.0, 1.0);
    }
    let mu = (n as f64) * a / (a + b);
    let var = (n as f64) * a * b * (a + b + (n as f64)) / ((a + b).powi(2) * (a + b + 1.0));
    let z = ((k as f64) - 0.5 - mu) / var.sqrt().max(1e-9);
    (0.5 * c_erfc(z / std::f64::consts::SQRT_2)).clamp(0.0, 1.0)
}

pub fn fit_kleinman_betabinom(
    ks: &[usize],
    ns: &[usize],
    weights: Option<&[f64]>,
    n_iter: usize,
    mu_max: f64,
    rho_max: f64,
) -> (f64, f64) {
    if ns.len() < 20 {
        return (1.0, 24.0);
    }
    let mut ns_v = Vec::with_capacity(ns.len());
    let mut ps_v = Vec::with_capacity(ns.len());
    let mut g_v = Vec::with_capacity(ns.len());
    for i in 0..ns.len() {
        let g = weights.map(|w| w[i]).unwrap_or(1.0);
        if ns[i] > 0 && g > 1e-12 {
            let nf = ns[i] as f64;
            ns_v.push(nf);
            ps_v.push((ks[i] as f64) / nf);
            g_v.push(g);
        }
    }
    if ns_v.len() < 20 {
        return (1.0, 24.0);
    }
    let mut rho = 0.0_f64;
    let mut mu = 0.04_f64;
    let m = ns_v.len();
    let mut w = vec![0.0_f64; m];
    for _ in 0..n_iter.max(1) {
        let mut w_sum = 0.0;
        let mut wp_sum = 0.0;
        for i in 0..m {
            let wi = g_v[i] * (ns_v[i] / (1.0 + rho * (ns_v[i] - 1.0)));
            w[i] = wi;
            w_sum += wi;
            wp_sum += wi * ps_v[i];
        }
        if w_sum <= 1e-12 {
            return (1.0, 24.0);
        }
        mu = wp_sum / w_sum;
        let mu_c = mu.clamp(0.015, mu_max);
        let mut s_val = 0.0;
        let mut c1 = 0.0;
        let mut c2 = 0.0;
        for i in 0..m {
            let diff = ps_v[i] - mu;
            s_val += w[i] * diff * diff;
            let fac = 1.0 - (w[i] / w_sum);
            c1 += (w[i] / ns_v[i]) * fac;
            c2 += w[i] * fac;
        }
        let denom = mu_c * (1.0 - mu_c) * (c2 - c1);
        if denom <= 1e-12 {
            rho = 0.015;
        } else {
            let rho_raw = (s_val - mu_c * (1.0 - mu_c) * c1) / denom;
            rho = rho_raw.clamp(0.015, rho_max);
        }
        mu = mu_c;
    }
    let ab = (1.0 - rho) / rho;
    (mu * ab, (1.0 - mu) * ab)
}

fn build_lg_tables(n_max: usize, a: f64, b: f64) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, f64) {
    let mut lg_int = vec![0.0_f64; n_max + 2];
    for i in 1..=(n_max + 1) {
        lg_int[i] = lg_int[i - 1] + (i as f64).ln();
    }
    let mut lg_a = vec![0.0_f64; n_max + 2];
    let mut lg_b = vec![0.0_f64; n_max + 2];
    let mut lg_nab = vec![0.0_f64; n_max + 2];
    lg_a[0] = c_lgamma(a);
    lg_b[0] = c_lgamma(b);
    lg_nab[0] = c_lgamma(a + b);
    for i in 0..=n_max {
        let fi = i as f64;
        lg_a[i + 1] = lg_a[i] + (fi + a).ln();
        lg_b[i + 1] = lg_b[i] + (fi + b).ln();
        lg_nab[i + 1] = lg_nab[i] + (fi + a + b).ln();
    }
    let lg_ab0 = lg_nab[0] - lg_a[0] - lg_b[0];
    (lg_int, lg_a, lg_b, lg_nab, lg_ab0)
}

fn betabinom_logpmf_vec(ks: &[usize], ns: &[usize], a: f64, b: f64) -> Vec<f64> {
    let n_max = ns.iter().copied().max().unwrap_or(0);
    let (lg_int, lg_a, lg_b, lg_nab, lg_ab0) = build_lg_tables(n_max, a, b);
    let mut out = Vec::with_capacity(ns.len());
    for i in 0..ns.len() {
        let k = ks[i];
        let n = ns[i];
        out.push(
            lg_int[n] - lg_int[k] - lg_int[n - k] + lg_ab0 + lg_a[k] + lg_b[n - k] - lg_nab[n],
        );
    }
    out
}

pub fn fit_kleinman_betabinom_em(
    ks: &[usize],
    ns: &[usize],
    max_iter: usize,
    mu_max: f64,
    rho_max: f64,
) -> (f64, f64) {
    if ns.len() < 20 {
        return (1.0, 24.0);
    }
    let mut ks_i = Vec::with_capacity(ns.len());
    let mut ns_i = Vec::with_capacity(ns.len());
    for i in 0..ns.len() {
        if ns[i] > 0 && ks[i] <= ns[i] {
            ks_i.push(ks[i]);
            ns_i.push(ns[i]);
        }
    }
    if ns_i.len() < 20 {
        return (1.0, 24.0);
    }

    let mu1 = 0.65_f64;
    let rho1 = 0.06_f64;
    let ab1 = (1.0 - rho1) / rho1;
    let (a1, b1) = (mu1 * ab1, (1.0 - mu1) * ab1);
    let lp1 = betabinom_logpmf_vec(&ks_i, &ns_i, a1, b1);

    let mut ks_init = Vec::new();
    let mut ns_init = Vec::new();
    for i in 0..ns_i.len() {
        if (ks_i[i] as f64) / (ns_i[i] as f64) < 0.50 {
            ks_init.push(ks_i[i]);
            ns_init.push(ns_i[i]);
        }
    }
    let (mut a0, mut b0, mut pi0) = if ns_init.len() >= 20 {
        let (a, b) = fit_kleinman_betabinom(&ks_init, &ns_init, None, 3, mu_max, rho_max);
        let p = ((ns_init.len() as f64) / (ns_i.len() as f64)).clamp(0.25, 0.995);
        (a, b, p)
    } else {
        let (a, b) = fit_kleinman_betabinom(&ks_i, &ns_i, None, 3, mu_max, rho_max);
        (a, b, 0.85)
    };

    let mut gamma0 = vec![0.0_f64; ns_i.len()];
    for _ in 0..max_iter {
        let lp0 = betabinom_logpmf_vec(&ks_i, &ns_i, a0, b0);
        let lpi0 = pi0.max(1e-6).ln();
        let lpi1 = (1.0 - pi0).max(1e-6).ln();
        let mut sum_g = 0.0;
        for i in 0..ns_i.len() {
            let ln0 = lpi0 + lp0[i];
            let ln1 = lpi1 + lp1[i];
            let m = ln0.max(ln1);
            let p0_u = (ln0 - m).exp();
            let p1_u = (ln1 - m).exp();
            let g = p0_u / (p0_u + p1_u).max(1e-300);
            gamma0[i] = g;
            sum_g += g;
        }
        if sum_g < 20.0 {
            break;
        }
        pi0 = (sum_g / (ns_i.len() as f64)).clamp(0.15, 0.999);
        let (a0_new, b0_new) =
            fit_kleinman_betabinom(&ks_i, &ns_i, Some(&gamma0), 3, mu_max, rho_max);
        if (a0_new - a0).abs() < 1e-4 && (b0_new - b0).abs() < 1e-4 {
            a0 = a0_new;
            b0 = b0_new;
            break;
        }
        a0 = a0_new;
        b0 = b0_new;
    }
    (a0, b0)
}

pub fn discrete_bh_qvals(
    pvals: &[f64],
    n50s: &[usize],
    has_nbs: &[bool],
    a0: f64,
    b0: f64,
    step_down: bool,
) -> Vec<f64> {
    let m = pvals.len();
    if m == 0 {
        return Vec::new();
    }
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&i, &j| pvals[i].total_cmp(&pvals[j]));
    let p_sorted: Vec<f64> = order.iter().map(|&i| pvals[i]).collect();

    let mut iso_cnt: HashMap<usize, usize> = HashMap::new();
    let mut nb_cnt: HashMap<usize, usize> = HashMap::new();
    let mut n_max = 0usize;
    for i in 0..m {
        let nv = n50s[i];
        if nv == 0 {
            continue;
        }
        if nv > n_max {
            n_max = nv;
        }
        if has_nbs[i] {
            *nb_cnt.entry(nv).or_insert(0) += 1;
        } else {
            *iso_cnt.entry(nv).or_insert(0) += 1;
        }
    }
    if n_max == 0 {
        return vec![1.0; m];
    }

    let (lg_int, lg_a, lg_b, lg_nab, lg_ab0) = build_lg_tables(n_max, a0, b0);

    let mut atoms: Vec<(f64, f64)> = Vec::new();
    for (&n, &cnt) in &iso_cnt {
        let mut lp = vec![0.0_f64; n + 1];
        let mut max_lp = f64::NEG_INFINITY;
        for k in 0..=n {
            let v =
                lg_int[n] - lg_int[k] - lg_int[n - k] + lg_ab0 + lg_a[k] + lg_b[n - k] - lg_nab[n];
            lp[k] = v;
            if v > max_lp {
                max_lp = v;
            }
        }
        let mut pmf = vec![0.0_f64; n + 1];
        let mut s_pmf = 0.0;
        for k in 0..=n {
            let v = (lp[k] - max_lp).exp();
            pmf[k] = v;
            s_pmf += v;
        }
        for k in 0..=n {
            pmf[k] /= s_pmf;
        }
        let mut acc = 0.0;
        let cnt_f = cnt as f64;
        for k in (1..=n).rev() {
            acc += pmf[k];
            atoms.push((acc, pmf[k] * cnt_f));
        }
    }
    atoms.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut atom_t = Vec::with_capacity(atoms.len());
    let mut prefix_w = Vec::with_capacity(atoms.len());
    let mut run_w = 0.0;
    for (t, w) in atoms {
        run_w += w;
        atom_t.push(t);
        prefix_w.push(run_w);
    }

    let mut nb_atoms: Vec<(f64, f64)> = Vec::with_capacity(nb_cnt.len());
    for (&n, &cnt) in &nb_cnt {
        let pmin = (lg_ab0 + lg_a[n] + lg_b[0] - lg_nab[n]).exp();
        nb_atoms.push((pmin, cnt as f64));
    }
    nb_atoms.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut nb_pmin = Vec::with_capacity(nb_atoms.len());
    let mut nb_prefix = Vec::with_capacity(nb_atoms.len());
    let mut run_nb = 0.0;
    for (t, w) in nb_atoms {
        run_nb += w;
        nb_pmin.push(t);
        nb_prefix.push(run_nb);
    }

    // Group tied sorted p-values into blocks [starts[b]..=ends[b]]
    let mut starts = Vec::new();
    starts.push(0usize);
    for i in 1..m {
        if p_sorted[i] != p_sorted[i - 1] {
            starts.push(i);
        }
    }
    let nb_blocks = starts.len();
    let mut ends = vec![0usize; nb_blocks];
    for b in 0..(nb_blocks - 1) {
        ends[b] = starts[b + 1] - 1;
    }
    ends[nb_blocks - 1] = m - 1;

    let mut raw_q = vec![0.0_f64; nb_blocks];
    for b in 0..nb_blocks {
        let t = p_sorted[starts[b]];
        let rank = if step_down {
            (starts[b] + 1) as f64
        } else {
            (ends[b] + 1) as f64
        };
        let key = t + 1e-12;
        let s_iso = if atom_t.is_empty() {
            0.0
        } else {
            let pos = atom_t.partition_point(|&v| v <= key);
            if pos == 0 { 0.0 } else { prefix_w[pos - 1] }
        };
        let n_nb_eff = if nb_pmin.is_empty() {
            0.0
        } else {
            let pos = nb_pmin.partition_point(|&v| v <= key);
            if pos == 0 { 0.0 } else { nb_prefix[pos - 1] }
        };
        let s_val = s_iso + n_nb_eff * t;
        let rq = if t < 1.0 - 1e-12 {
            s_val / (rank * (1.0 - t).max(1e-12))
        } else {
            1.0
        };
        raw_q[b] = rq.clamp(0.0, 1.0);
    }

    let mut q_uniq = vec![0.0_f64; nb_blocks];
    if step_down {
        let mut cur = 0.0_f64;
        for b in 0..nb_blocks {
            if raw_q[b] > cur {
                cur = raw_q[b];
            }
            q_uniq[b] = cur;
        }
    } else {
        let mut cur = 1.0_f64;
        for b in (0..nb_blocks).rev() {
            if raw_q[b] < cur {
                cur = raw_q[b];
            }
            q_uniq[b] = cur;
        }
    }

    let mut q_out = vec![1.0_f64; m];
    for b in 0..nb_blocks {
        let qv = q_uniq[b];
        for idx in starts[b]..=ends[b] {
            q_out[order[idx]] = qv;
        }
    }
    q_out
}

pub fn bimodal_sharpness_pval(
    k_peak: usize,
    k_ge50: usize,
    q0: f64,
    bb_ab: Option<(f64, f64)>,
) -> (f64, f64) {
    if k_ge50 == 0 || k_peak == 0 {
        return (1.0, 0.0);
    }
    let q_hat = (k_peak as f64) / (k_ge50 as f64);
    if let Some((a0, b0)) = bb_ab {
        let mu0 = a0 / (a0 + b0);
        if q_hat <= mu0 {
            return (1.0, 0.0);
        }
        let pval = betabinom_upper_tail(k_peak, k_ge50, a0, b0);
        let llr = (2.0 * (log_binom(k_peak, k_ge50, q_hat) - log_binom(k_peak, k_ge50, mu0))).max(0.0);
        return (pval, llr);
    }
    if q_hat <= q0 {
        return (1.0, 0.0);
    }
    let llr = (2.0 * (log_binom(k_peak, k_ge50, q_hat) - log_binom(k_peak, k_ge50, q0))).max(0.0);
    let pval = exact_binom_upper_tail(k_peak, k_ge50, q0);
    (pval, llr)
}

pub fn fisher_exact_2x2_pval(c00: usize, c01: usize, c10: usize, c11: usize) -> (f64, f64) {
    let n = c00 + c01 + c10 + c11;
    if n == 0 {
        return (1.0, 1.0);
    }
    let r0 = c00 + c01;
    let r1 = c10 + c11;
    let col0 = c00 + c10;
    let col1 = c01 + c11;
    if r0 == 0 || r1 == 0 || col0 == 0 || col1 == 0 {
        return (1.0, 1.0);
    }
    let odds_ratio =
        ((c11 as f64 + 0.5) * (c00 as f64 + 0.5)) / ((c10 as f64 + 0.5) * (c01 as f64 + 0.5));
    let lg_num = c_lgamma((r0 + 1) as f64)
        + c_lgamma((r1 + 1) as f64)
        + c_lgamma((col0 + 1) as f64)
        + c_lgamma((col1 + 1) as f64)
        - c_lgamma((n + 1) as f64);

    let log_hyper = |a: usize| -> f64 {
        let b = r0 - a;
        let c = col0 - a;
        let d = r1 - c;
        lg_num
            - c_lgamma((a + 1) as f64)
            - c_lgamma((b + 1) as f64)
            - c_lgamma((c + 1) as f64)
            - c_lgamma((d + 1) as f64)
    };

    let lo = r0.saturating_sub(col1);
    let hi = r0.min(col0);
    let obs = log_hyper(c00);
    let mut p = 0.0;
    for a in lo..=hi {
        let lp = log_hyper(a);
        if lp <= obs + 1e-12 {
            p += lp.exp();
        }
    }
    (p.min(1.0), odds_ratio)
}

pub fn bh_fdr(pvals: &[f64]) -> Vec<f64> {
    let n = pvals.len();
    if n == 0 {
        return Vec::new();
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| pvals[i].total_cmp(&pvals[j]));
    let mut q = vec![0.0_f64; n];
    for rank_i in 0..n {
        q[rank_i] = pvals[order[rank_i]] * (n as f64) / ((rank_i + 1) as f64);
    }
    let mut cur = 1.0_f64;
    for rank_i in (0..n).rev() {
        let v = q[rank_i].clamp(0.0, 1.0);
        if v < cur {
            cur = v;
        }
        q[rank_i] = cur;
    }
    let mut out = vec![0.0_f64; n];
    for rank_i in 0..n {
        out[order[rank_i]] = q[rank_i];
    }
    out
}

#[derive(Clone, Debug)]
pub struct PhasedDeconvConfig {
    pub peak_thresh_idx: usize,
    pub fdr_alpha: f64,
    pub min_stoich: f64,
    pub min_cov: usize,
    pub nb_activity_r80: f64,
    pub nb_read_ml: u8,
    pub ood_cigar_err: f64,
    pub cis_max_dist: i32,
    pub b_max_n0_zero: f64,
    pub short_contig_max_sites: usize,
    pub short_contig_rho_max: f64,
    pub prior_free: bool,
}

impl Default for PhasedDeconvConfig {
    fn default() -> Self {
        Self {
            peak_thresh_idx: 5,
            fdr_alpha: 0.05,
            min_stoich: 0.05,
            min_cov: 20,
            nb_activity_r80: 0.10,
            nb_read_ml: 153,
            ood_cigar_err: 0.45,
            cis_max_dist: 10,
            b_max_n0_zero: 0.50,
            short_contig_max_sites: 250,
            short_contig_rho_max: 0.04,
            prior_free: true,
        }
    }
}

#[derive(Clone)]
pub struct CalibrationPriors {
    /// Flattened [1024 * 8 * 6]
    pub b0: Vec<f64>,
    /// Optional flattened [8 * 8 * 9 * 6]
    pub bleed_p95: Option<Vec<f64>>,
    pub q0_95: [f64; 8],
    pub q0_98: [f64; 8],
    pub ml_thresh: [u8; 6],
}

impl CalibrationPriors {
    #[inline]
    pub fn get_b0(&self, kidx: usize, ch: usize, ti: usize) -> f64 {
        self.b0[(kidx * 8 + ch) * 6 + ti]
    }

    #[inline]
    pub fn get_bleed_p95(&self, ch_nb: usize, ch: usize, d_idx: usize, ti: usize) -> f64 {
        match &self.bleed_p95 {
            None => 0.0,
            Some(v) => v[((ch_nb * 8 + ch) * 9 + d_idx) * 6 + ti],
        }
    }

    pub fn self_calibrate_from_bam(
        emp_b0_50: &[f64; 8],
        emp_b0_peak: &[f64; 8],
        peak_thresh_idx: usize,
    ) -> Self {
        let mut b0 = vec![0.0_f64; 1024 * 8 * 6];
        for ch in 0..8 {
            let v50 = emp_b0_50[ch].max(0.002);
            let vpk = emp_b0_peak[ch].max(0.0005);
            for k in 0..1024 {
                b0[(k * 8 + ch) * 6] = v50;
                b0[(k * 8 + ch) * 6 + peak_thresh_idx] = vpk;
            }
        }
        Self {
            b0,
            bleed_p95: None,
            q0_95: [0.20; 8],
            q0_98: [0.15; 8],
            ml_thresh: [128, 179, 204, 230, 242, 250],
        }
    }
}

pub struct SiteScore {
    pub p_phased: f64,
    pub p_shape: f64,
    pub p_iut: f64,
    pub rank_score: f64,
    pub n50_eff: usize,
    pub excess_pk: f64,
    pub pi_unshrunk: f64,
}

#[allow(clippy::too_many_arguments)]
pub fn score_site(
    ch: usize,
    kidx: usize,
    cov: usize,
    n50: usize,
    n_peak: usize,
    k0_peak: usize,
    n0: usize,
    k1_peak: usize,
    n1: usize,
    k0_50: usize,
    has_active_nb: bool,
    bleed_p95_pk_sum: f64,
    priors: &CalibrationPriors,
    cfg: &PhasedDeconvConfig,
    bb_ab: Option<(f64, f64)>,
    r_conf80_clean: Option<f64>,
) -> SiteScore {
    let ti = cfg.peak_thresh_idx;
    let b0_50 = priors.get_b0(kidx, ch, 0);
    let b0_pk = priors.get_b0(kidx, ch, ti);
    let q0 = if ti == 5 { priors.q0_98[ch] } else { priors.q0_95[ch] };

    let (p_unphased, _llr_unph, p_unph_est_pk, _) =
        nested_phased_lrt_pval(n_peak, cov, 0, 0, b0_pk, None, false, cfg.b_max_n0_zero);
    let (p_shape_unph, _) = bimodal_sharpness_pval(n_peak, n50, q0, bb_ab);

    let use_clean = has_active_nb && n0 >= cfg.min_cov;

    let (p_phased, p_est_pk, p_shape, n50_eff, r50_clean) = if has_active_nb && (n0 + n1) > 0 {
        let bp95_pk = priors.bleed_p95.as_ref().map(|_| bleed_p95_pk_sum.min(0.85));
        let (p_ph, _, p_est, _) = nested_phased_lrt_pval(
            k0_peak,
            n0,
            k1_peak,
            n1,
            b0_pk,
            bp95_pk,
            true,
            cfg.b_max_n0_zero,
        );
        if use_clean {
            let (p_sh, _) = bimodal_sharpness_pval(k0_peak, k0_50, q0, bb_ab);
            (p_ph, p_est, p_sh, k0_50, (k0_50 as f64) / (n0 as f64))
        } else {
            (p_ph, p_est, p_shape_unph, n50, (n50 as f64) / (cov.max(1) as f64))
        }
    } else {
        (
            p_unphased,
            p_unph_est_pk,
            p_shape_unph,
            n50,
            (n50 as f64) / (cov.max(1) as f64),
        )
    };

    let p_iut = p_phased.max(p_shape);
    let pi_unshrunk = match r_conf80_clean {
        Some(v) => v.clamp(0.0, 1.0),
        None => (r50_clean - b0_50).clamp(0.0, 1.0),
    };
    let excess_pk = (p_est_pk - b0_pk).max(0.0);
    let w_iut = sbb_evidence_weight(p_iut);
    let rank_score = if excess_pk >= cfg.min_stoich {
        w_iut * excess_pk
    } else {
        -1.0 / (1.0 + w_iut * excess_pk)
    };

    SiteScore {
        p_phased,
        p_shape,
        p_iut,
        rank_score,
        n50_eff,
        excess_pk,
        pi_unshrunk,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_sbb_continuity() {
        let inv_e = (-1.0_f64).exp();
        assert_eq!(sbb_evidence_weight(inv_e), 0.0);
        assert!(sbb_evidence_weight(inv_e - 1e-6) < 1e-4);
        assert!((sbb_evidence_weight(1e-300) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn test_dbh_sd_tied_block_rank() {
        let pvals = vec![0.002; 10];
        let n50s = vec![20; 10];
        let has_nbs = vec![false; 10];
        let q_sd = discrete_bh_qvals(&pvals, &n50s, &has_nbs, 1.0, 24.0, true);
        let q_su = discrete_bh_qvals(&pvals, &n50s, &has_nbs, 1.0, 24.0, false);
        // Step-down uses rank=1 (strictly >= step-up rank=10)
        assert!(q_sd[0] > q_su[0] * 5.0);
    }

    #[test]
    fn test_fisher_exact() {
        let (p, orat) = fisher_exact_2x2_pval(100, 5, 5, 100);
        assert!(p < 1e-30);
        assert!(orat > 300.0);
    }
}
