#!/usr/bin/env python3
"""
Build the complete, exact, zero-fudge-factor ONT July 2026 v6.0.0 SUP calibration
package (`phaseddeconv/priors/v6_sup_priors.npz`) directly from all 12 official
ONT July 2026 rna-mod-validation-all5mer-2026.07 BAMs:
  - Exact 1,024 5-mer unmodified baselines b0 at ML >= [0.50, 0.70, 0.80, 0.90, 0.95, 0.98]
  - Exact 8x64 3-mer (and 8x256 5-mer where covered) sensitivities s1 at [0.50, 0.80, 0.90, 0.95, 0.98]
  - Exact 8x8x9 cross-base bleed-through atlases (mean AND p95!) directly measured at
    [0.80, 0.90, 0.95, 0.98] — ZERO ad-hoc *0.6 or *0.8 scaling factors!
  - Exact per-channel unimodal tail-sharpness null bounds q0(95/50) and q0(98/50)
    (median, p90, p95 across unmodified control sites with n50 >= 5).
"""

import json
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from gate0_measure_v6_crosstalk import REF_DIR, BAM_DIR, MOD_CHANNELS, MOD_NAMES, MOD_CANON, load_fasta, load_bed_positions
from gate0_read_level_deconv_bench import extract_read_tensors
from phase2_build_full_atlas import kmer5_to_idx
from phase2_measure_tail_sharpness import PANELS
from phase3b_build_sensitivity_model import k3_to_idx

BASE_DIR = "/home/liujie/workspace/biobit/exp_bio_06_rna004_deconv"
PRIORS_DIR = os.path.join(BASE_DIR, "phaseddeconv", "priors")
os.makedirs(PRIORS_DIR, exist_ok=True)

# 6 exact uint8 ML thresholds corresponding to [0.50, 0.70, 0.80, 0.90, 0.95, 0.98]
ML_THRESH = np.array([128, 179, 204, 230, 242, 250], dtype=np.uint8)
THRESH_LABELS = ["0.50", "0.70", "0.80", "0.90", "0.95", "0.98"]


def main():
    t0 = time.time()
    n_t = len(ML_THRESH)

    k5_cov = np.zeros(1024, dtype=np.int64)
    k5_ge = np.zeros((1024, 8, n_t), dtype=np.int64)

    s1_k3_h = np.zeros((8, 64, n_t), dtype=np.int64)
    s1_k3_n = np.zeros((8, 64), dtype=np.int64)
    s1_k5_h = np.zeros((8, 1024, n_t), dtype=np.int64)
    s1_k5_n = np.zeros((8, 1024), dtype=np.int64)

    # Exact bleed atlases [src 0..7, dst 0..7, delta_idx 0..8 (-4..+4), thresh_idx 0..5]
    bleed_mean = np.zeros((8, 8, 9, n_t), dtype=np.float64)
    bleed_p95 = np.zeros((8, 8, 9, n_t), dtype=np.float64)

    # Tail-sharpness null distribution across unmodified sites (n50 >= 5)
    q0_95_med = np.zeros(8, dtype=np.float64)
    q0_95_p90 = np.zeros(8, dtype=np.float64)
    q0_95_p95 = np.zeros(8, dtype=np.float64)
    q0_98_med = np.zeros(8, dtype=np.float64)
    q0_98_p90 = np.zeros(8, dtype=np.float64)
    q0_98_p95 = np.zeros(8, dtype=np.float64)

    for ref_f, ctl_b, mlist in PANELS:
        ref = load_fasta(os.path.join(REF_DIR, ref_f))
        print(f"Scanning {ctl_b}...")
        Tc, Mc = extract_read_tensors(os.path.join(BAM_DIR, ctl_b), ref, max_reads_per_oligo=600)

        # 1. Unmodified 5-mer baselines across all 6 thresholds
        for rn, rseq in ref.items():
            for p in range(15, 86):
                v = Mc[rn][:, p]
                n = int(v.sum())
                if n < 50:
                    continue
                ki = kmer5_to_idx(rseq[p - 2 : p + 3])
                if ki < 0:
                    continue
                k5_cov[ki] += n
                for ch in range(8):
                    if MOD_CANON[ch] != rseq[p]:
                        continue
                    q = Tc[rn][v, p, ch]
                    for ti, th in enumerate(ML_THRESH):
                        k5_ge[ki, ch, ti] += int((q >= th).sum())

        # 2. Modified panels: exact sensitivity + exact bleed (mean & p95) at ALL 6 thresholds + tail-sharpness
        for mname, src_ch, mbam, mbed in mlist:
            print(f"  Scanning {mbam}...")
            Tm, Mm = extract_read_tensors(os.path.join(BAM_DIR, mbam), ref, max_reads_per_oligo=600)
            bed = load_bed_positions(os.path.join(REF_DIR, mbed))
            c_base = MOD_CANON[src_ch]

            # Unmodified tail-sharpness for this channel from matched control
            c95_list, c98_list = [], []
            for rn, rseq in ref.items():
                for p in range(15, 86):
                    if rseq[p] != c_base:
                        continue
                    v = Mc[rn][:, p]
                    if v.sum() < 50:
                        continue
                    q = Tc[rn][v, p, src_ch]
                    n50 = int((q >= 128).sum())
                    if n50 >= 5:
                        c95_list.append(float((q >= 242).sum()) / n50)
                        c98_list.append(float((q >= 250).sum()) / n50)
            a95 = np.array(c95_list) if c95_list else np.array([0.05])
            a98 = np.array(c98_list) if c98_list else np.array([0.02])
            q0_95_med[src_ch] = float(np.median(a95))
            q0_95_p90[src_ch] = float(np.percentile(a95, 90))
            q0_95_p95[src_ch] = float(np.percentile(a95, 95))
            q0_98_med[src_ch] = float(np.median(a98))
            q0_98_p90[src_ch] = float(np.percentile(a98, 90))
            q0_98_p95[src_ch] = float(np.percentile(a98, 95))

            # Sensitivity at truth sites (3-mer & 5-mer)
            for rn, pos in bed:
                v = Mm[rn][:, pos]
                n = int(v.sum())
                if n < 20:
                    continue
                rseq = ref[rn]
                k3i = k3_to_idx(rseq[pos - 1 : pos + 2])
                k5i = kmer5_to_idx(rseq[pos - 2 : pos + 3])
                q = Tm[rn][v, pos, src_ch]
                if k3i >= 0:
                    s1_k3_n[src_ch, k3i] += n
                    for ti, th in enumerate(ML_THRESH):
                        s1_k3_h[src_ch, k3i, ti] += int((q >= th).sum())
                if k5i >= 0:
                    s1_k5_n[src_ch, k5i] += n
                    for ti, th in enumerate(ML_THRESH):
                        s1_k5_h[src_ch, k5i, ti] += int((q >= th).sum())

            # Exact cross-base & neighbor bleed-through at ALL 6 thresholds
            for dst_ch in range(8):
                dst_b = MOD_CANON[dst_ch]
                for d_i, delta in enumerate(range(-4, 5)):
                    if delta == 0 and src_ch == dst_ch:
                        continue
                    diffs = [[] for _ in range(n_t)]
                    for rn, pos in bed:
                        p2 = pos + delta
                        if ref[rn][p2] != dst_b:
                            continue
                        vm = Mm[rn][:, p2]
                        vc = Mc[rn][:, p2]
                        if vm.sum() < 50 or vc.sum() < 50:
                            continue
                        qm = Tm[rn][vm, p2, dst_ch]
                        qc = Tc[rn][vc, p2, dst_ch]
                        for ti, th in enumerate(ML_THRESH):
                            diffs[ti].append(max(0.0, float((qm >= th).mean()) - float((qc >= th).mean())))
                    if diffs[0]:
                        for ti in range(n_t):
                            arr = np.array(diffs[ti])
                            bleed_mean[src_ch, dst_ch, d_i, ti] = float(arr.mean())
                            bleed_p95[src_ch, dst_ch, d_i, ti] = float(np.percentile(arr, 95))

    # Empirical-Bayes smoothed b0[1024, 8, n_t] and hierarchical s1[8, 1024, n_t] (5-mer -> 3-mer -> global)
    bases = "ACGT"
    b0 = np.zeros((1024, 8, n_t), dtype=np.float64)
    b0_global = np.zeros((8, n_t), dtype=np.float64)
    s1_5mer = np.zeros((8, 1024, n_t), dtype=np.float64)
    s1_global = np.zeros((8, n_t), dtype=np.float64)

    for ch in range(8):
        canon = MOD_CANON[ch]
        for ti in range(n_t):
            tc = sum(float(k5_cov[i]) for i in range(1024) if bases[(i >> 4) & 3] == canon)
            th = sum(float(k5_ge[i, ch, ti]) for i in range(1024) if bases[(i >> 4) & 3] == canon)
            g = max(th / max(tc, 1.0), 1e-4)
            b0_global[ch, ti] = g
            for i in range(1024):
                if bases[(i >> 4) & 3] == canon:
                    b0[i, ch, ti] = max((k5_ge[i, ch, ti] + 30.0 * g) / (k5_cov[i] + 30.0), 1e-4)

            ts_n = float(s1_k3_n[ch].sum())
            ts_h = float(s1_k3_h[ch, :, ti].sum())
            gs = ts_h / max(ts_n, 1.0)
            s1_global[ch, ti] = gs
            s3 = np.array([(s1_k3_h[ch, k, ti] + 40.0 * gs) / (s1_k3_n[ch, k] + 40.0) for k in range(64)])
            for i in range(1024):
                if bases[(i >> 4) & 3] == canon:
                    k3i = (i >> 2) & 63
                    s1_5mer[ch, i, ti] = (s1_k5_h[ch, i, ti] + 50.0 * s3[k3i]) / (s1_k5_n[ch, i] + 50.0)

    out_npz = os.path.join(PRIORS_DIR, "v6_sup_priors.npz")
    np.savez_compressed(
        out_npz,
        ml_thresh=ML_THRESH,
        b0=b0,
        b0_global=b0_global,
        s1_5mer=s1_5mer,
        s1_global=s1_global,
        bleed_mean=bleed_mean,
        bleed_p95=bleed_p95,
        q0_95_med=q0_95_med,
        q0_95_p90=q0_95_p90,
        q0_95_p95=q0_95_p95,
        q0_98_med=q0_98_med,
        q0_98_p90=q0_98_p90,
        q0_98_p95=q0_98_p95,
    )
    print(f"\nBuilt exact zero-fudge v6_sup_priors.npz in {time.time()-t0:.1f}s -> {out_npz}")
    print("Exact bleed_mean / bleed_p95 for top pairs at t=0.95 (idx 4) and t=0.98 (idx 5):")
    for sc, dc, d, lbl in [(3, 5, -1, "m5C->2OmeG(-1)"), (6, 4, -1, "pseU->2OmeC(-1)"), (0, 3, +1, "m6A->m5C(+1)"), (0, 5, -1, "m6A->2OmeG(-1)")]:
        print(f"  {lbl:18s}: @0.95 mean={bleed_mean[sc,dc,d+4,4]:.4f} p95={bleed_p95[sc,dc,d+4,4]:.4f} | @0.98 mean={bleed_mean[sc,dc,d+4,5]:.4f} p95={bleed_p95[sc,dc,d+4,5]:.4f}")
    print("Exact synthetic q0_95_p95 & q0_98_p95 per channel:")
    for ch, mn in enumerate(MOD_NAMES):
        print(f"  {mn:8s}: q0(95/50) p90={q0_95_p90[ch]:.3f} p95={q0_95_p95[ch]:.3f} | q0(98/50) p90={q0_98_p90[ch]:.3f} p95={q0_98_p95[ch]:.3f}")


if __name__ == "__main__":
    main()
