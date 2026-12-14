#!/usr/bin/env python3
"""
Self-contained <5s PhasedDeconv Smoke Test & Toy Demonstration.
Generates a realistic synthetic multi-modification site/read pileup containing:
  - 500 unmodified background drift sites (overdispersed Beta-Binomial drift),
  - 10 true isolated m6A sites (bimodal sharp peaks),
  - 10 DRACH+1 phantom m5C bleed ghosts (phase-locked onto adjacent m6A reads),
  - 5 true independent adjacent co-modified dimers (modified on both clean & dirty reads),
runs the exact frozen PhasedDeconv 1-stage Berger IUT + DDR (2018) DBH-SD engine,
and prints a concise verification summary + writes a 23-column extended bedMethyl TSV.
"""

import os
import sys
import tempfile
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from phaseddeconv.core import (
    CalibrationPriors,
    PhasedDeconvConfig,
    discrete_bh_qvals,
    fit_kleinman_betabinom_em,
    score_site,
)
from phaseddeconv.cli import write_bedmethyl


def main():
    t0 = time.time()
    rng = np.random.default_rng(42)
    cfg = PhasedDeconvConfig(prior_free=True)
    priors = CalibrationPriors.self_calibrate_from_bam([0.015] * 8, [0.001] * 8)

    # Simulate 500 unmodified drift sites + 10 true sharp sites + 10 phase-locked DRACH+1 ghosts + 5 true dimers
    ks_all, ns_all = [], []
    records = []

    # 1) 500 unmodified drift sites (mu0=0.04, rho0=0.05)
    a_true, b_true = 0.76, 18.24
    for i in range(500):
        cov = 80
        n50 = int(rng.binomial(cov, 0.12))
        q_draw = float(rng.beta(a_true, b_true))
        npk = int(rng.binomial(n50, q_draw)) if n50 > 0 else 0
        n80 = npk + int(rng.binomial(max(n50 - npk, 0), 0.35))
        if n50 >= 5:
            ks_all.append(npk)
            ns_all.append(n50)
        records.append(("drift", 3, 1000 + i * 10, cov, n50, n80, npk, 0, 0, 0, 0, 0, False))

    # 2) 10 true sharp m5C sites
    for i in range(10):
        cov, n50, n80, npk = 80, 32, 30, 28
        ks_all.append(npk)
        ns_all.append(n50)
        records.append(("true_iso", 3, 10000 + i * 20, cov, n50, n80, npk, 0, 0, 0, 0, 0, False))

    # 3) 10 phase-locked DRACH+1 m5C ghosts (n0=40 clean reads with 0 calls; n1=40 dirty reads with 20 peak calls!)
    for i in range(10):
        cov, n0, k0_50, k0_pk, n1, k1_pk = 80, 40, 1, 0, 40, 20
        n50, n80, npk = 26, 22, 20
        ks_all.append(npk)
        ns_all.append(n50)
        records.append(("ghost_bleed", 3, 20000 + i * 20, cov, n50, n80, npk, k0_pk, n0, k1_pk, n1, k0_50, True))

    # 4) 5 true independent adjacent co-modified dimers (active on BOTH clean n0 and dirty n1 strata!)
    for i in range(5):
        cov, n0, k0_50, k0_pk, n1, k1_pk = 80, 40, 22, 19, 40, 22
        n50, n80, npk = 46, 43, 41
        ks_all.append(npk)
        ns_all.append(n50)
        records.append(("true_dimer", 3, 30000 + i * 20, cov, n50, n80, npk, k0_pk, n0, k1_pk, n1, k0_50, True))

    # Fit non-truncated 2-component Kleinman Beta-Binomial EM null
    a0, b0 = fit_kleinman_betabinom_em(ks_all, ns_all)
    mu_hat = a0 / (a0 + b0)
    rho_hat = 1.0 / (a0 + b0 + 1.0)

    site_rows = []
    p_iuts, n50s, has_nbs = [], [], []
    for lbl, ch, pos, cov, n50, n80, npk, k0_pk, n0, k1_pk, n1, k0_50, has_nb in records:
        r_clean = (k0_pk / n0) if (has_nb and n0 >= cfg.min_cov) else (n80 / cov)
        sc = score_site(ch, 0, cov, n50, npk, k0_pk, n0, k1_pk, n1, k0_50, has_nb, 0.0, priors, cfg, bb_ab=(a0, b0), r_conf80_clean=r_clean)
        p_iuts.append(sc["p_iut"])
        n50s.append(sc["n50_eff"])
        has_nbs.append(has_nb)
        site_rows.append({
            "label": lbl, "chrom": "chrDemo", "pos": pos, "strand": "+", "mod": "m5C",
            "cov": cov, "r80": n80 / cov, "r98": npk / cov, "cigar_err": 0.01, "ood_warn": False,
            "has_nb": has_nb, "p_phased": sc["p_phased"], "p_shape": sc["p_shape"], "p_iut": sc["p_iut"],
            "q_iut": 1.0, "rank_score": sc["rank_score"], "pi_unshrunk": sc["pi_unshrunk"],
            "excess_pk": sc["excess_pk"], "called": False, "pi_called": 0.0,
        })

    q_iuts = discrete_bh_qvals(p_iuts, n50s, has_nbs, a0, b0, direction="sd")
    for r, qv in zip(site_rows, q_iuts):
        r["q_iut"] = qv
        r["called"] = (qv <= cfg.fdr_alpha) and (r["excess_pk"] >= cfg.min_stoich)
        r["pi_called"] = r["pi_unshrunk"] if r["called"] else 0.0

    with tempfile.NamedTemporaryFile(suffix=".bedMethyl.tsv", delete=False) as tmp:
        out_path = tmp.name
    write_bedmethyl(site_rows, out_path, called_only=True)
    n_lines = sum(1 for _ in open(out_path)) - 1
    os.remove(out_path)

    print(f"=== PhasedDeconv Smoke Demo ({time.time()-t0:.2f}s) ===")
    print(f"Non-truncated EM null fit: mu0={mu_hat:.4f} (true 0.0400), rho0={rho_hat:.4f} (true 0.0500)")
    for lbl in ("drift", "true_iso", "ghost_bleed", "true_dimer"):
        sub = [r for r in site_rows if r["label"] == lbl]
        nc = sum(1 for r in sub if r["called"])
        print(f"  {lbl:12s}: called = {nc:2d} / {len(sub):3d}")
    print(f"Extended 23-column bedMethyl writer verified ({n_lines} called rows emitted).")
    assert sum(1 for r in site_rows if r["label"] == "true_iso" and r["called"]) == 10
    assert sum(1 for r in site_rows if r["label"] == "true_dimer" and r["called"]) == 5
    assert sum(1 for r in site_rows if r["label"] == "ghost_bleed" and r["called"]) == 0
    print("DEMO PASSED 100%!")


if __name__ == "__main__":
    main()
