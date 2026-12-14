#!/usr/bin/env python3
"""
Phase-5 High-Density 6-Chromosome Scale-Up Benchmark (chr9, chr16, chr19, chr20, chr21, chr22)
  Scale: 6.5x larger than chr21+22 (~29% of ALL human UBS-seq m5C & BID-seq pseU truth:
         991 m5C truth sites, 408 pseU truth sites, >500,000 primary reads per library!).
  Includes:
    - Exact Tier-0 frozen 1-stage Berger IUT + Kleinman Beta-Binomial + Tarone-Gilbert DBH engine
    - Both Synthetic-Prior AND Prior-Free modes
    - Strictly symmetric per-chromosome Shape-only & Phased-only ablations
    - Exact 2-sided Fisher's exact test for PhasedDeconv vs Shape-only m5C precision
    - 60-grid ModkitOpt 2D Oracle Pareto Sweep
    - Real Human 643 GB GM12878 9-mer gIVT Subtraction baseline (genometechlab/gIVT, GigaScience 2026)
    - Full DRACH+1 Phantom m5C Ghost Audit (comparing modkit, 9-mer gIVT subtraction, Shape-only, PhasedDeconv)

Usage: python3 phase5_multichrom_scale_runner.py [HG002|UHRR] [--prior-free]
"""

import gzip
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from phaseddeconv.core import CalibrationPriors, PhasedDeconvConfig, fisher_exact_2x2_pval
from phaseddeconv.bam_engine import COMP_TABLE, load_fasta_dict, read_bam_header_and_records, run_chrom_pileup
from phaseddeconv.metrics import auroc_and_auprc, pearson_spearman_mae_bias
from phase3b_quant_stoich_benchmark import load_glori, load_bidseq, load_ubsseq

DATA_DIR = os.path.join(HERE, "data")
HG_DIR = os.path.join(DATA_DIR, "hg002_chr22")
OUT_DIR = os.path.join(HERE, "results")
GIVT_TSV = os.path.join(DATA_DIR, "cellular_truth", "GM12878_gIVT_9mer_dorado1.0.tsv.gz")

CH_TRUTH = {0: "GLORI m6A", 3: "UBS-seq m5C", 6: "BID-seq pseU"}
MOD_CODE_TO_CH = {"a": 0, "m": 3, "17802": 6}

# Exact (chrom_ucsc, chrom_ens, ref_id, start_uoffset, bgzf_path, fa_path) verified from .bai!
SIX_CHROM_DATASETS = {
    "HG002": [
        ("chr9",  "9",  8,  0,     os.path.join(HG_DIR, "hg002_chr9_bgzf.bin"),  os.path.join(HG_DIR, "chr9.fa.gz")),
        ("chr16", "16", 15, 2827,  os.path.join(HG_DIR, "hg002_chr16_bgzf.bin"), os.path.join(HG_DIR, "chr16.fa.gz")),
        ("chr19", "19", 18, 9767,  os.path.join(HG_DIR, "hg002_chr19_bgzf.bin"), os.path.join(HG_DIR, "chr19.fa.gz")),
        ("chr20", "20", 19, 0,     os.path.join(HG_DIR, "hg002_chr20_bgzf.bin"), os.path.join(HG_DIR, "chr20.fa.gz")),
        ("chr21", "21", 20, 12275, os.path.join(HG_DIR, "hg002_chr21_bgzf.bin"), os.path.join(HG_DIR, "chr21.fa.gz")),
        ("chr22", "22", 21, 6587,  os.path.join(HG_DIR, "hg002_chr22_bgzf.bin"), os.path.join(HG_DIR, "chr22.fa.gz")),
    ],
    "UHRR": [
        ("chr9",  "9",  8,  0,     os.path.join(HG_DIR, "uhrr_chr9_bgzf.bin"),   os.path.join(HG_DIR, "chr9.fa.gz")),
        ("chr16", "16", 15, 0,     os.path.join(HG_DIR, "uhrr_chr16_bgzf.bin"),  os.path.join(HG_DIR, "chr16.fa.gz")),
        ("chr19", "19", 18, 40482, os.path.join(HG_DIR, "uhrr_chr19_bgzf.bin"),  os.path.join(HG_DIR, "chr19.fa.gz")),
        ("chr20", "20", 19, 0,     os.path.join(HG_DIR, "uhrr_chr20_bgzf.bin"),  os.path.join(HG_DIR, "chr20.fa.gz")),
        ("chr21", "21", 20, 51138, os.path.join(HG_DIR, "uhrr_chr21_bgzf.bin"),  os.path.join(HG_DIR, "chr21.fa.gz")),
        ("chr22", "22", 21, 46240, os.path.join(HG_DIR, "uhrr_chr22_bgzf.bin"),  os.path.join(HG_DIR, "chr22.fa.gz")),
    ],
}


def load_givt_9mer_table():
    lut = {0: {}, 3: {}, 6: {}}
    with gzip.open(GIVT_TSV, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        i80 = hdr.index("false_positive_0.8_threshold")
        i90 = hdr.index("false_positive_0.9_threshold")
        i98 = hdr.index("false_positive_0.98_threshold")
        isup = hdr.index("support")
        for line in f:
            cols = line.rstrip("\n").split("\t")
            ch = MOD_CODE_TO_CH.get(cols[1])
            if ch is None or int(cols[isup]) < 50:
                continue
            lut[ch][cols[0]] = (float(cols[i80]), float(cols[i90]), float(cols[i98]))
    return lut


def get_tx_9mer(ref_seq, pos0, is_rev):
    if pos0 < 4 or pos0 + 5 > len(ref_seq):
        return None
    sub = ref_seq[pos0 - 4 : pos0 + 5]
    return sub.translate(COMP_TABLE)[::-1] if is_rev else sub


GLOBAL_IVT_LUT = None


def worker_one_chrom(args):
    chrom_ucsc, chrom_ens, ref_id, uoff, bgzf_p, fa_p, prior_free = args
    ivt_lut = GLOBAL_IVT_LUT
    t0 = time.time()
    ref_seq = next(iter(load_fasta_dict(fa_p).values()))
    cfg = PhasedDeconvConfig(prior_free=prior_free)
    priors = None if prior_free else CalibrationPriors.load_synthetic()
    _names, gen = read_bam_header_and_records(bgzf_p, target_ref_id=ref_id, start_uoffset=uoff, min_mapq=10)
    sr, cis, nr = run_chrom_pileup(gen, ref_seq, chrom_ucsc, priors, cfg, channels_to_eval=[0, 3, 6])
    assert nr > 0, f"Silent 0-read BGZF slice detected for {chrom_ucsc} ({bgzf_p}, uoff={uoff})!"

    tr = {0: load_glori(chrom_ucsc), 3: load_ubsseq(chrom_ens), 6: load_bidseq(chrom_ucsc)}
    ch_compact = {}
    for ch in (0, 3, 6):
        sub = [s for s in sr if s["ch"] == ch]
        if not sub:
            ch_compact[ch] = None
            continue
        y = np.array([1 if (s["pos"], s["strand"]) in tr[ch] else 0 for s in sub], dtype=np.int8)
        r80_ivts = np.empty(len(sub), dtype=np.float32)
        r98_ivts = np.empty(len(sub), dtype=np.float32)
        lut_c = ivt_lut[ch]
        for idx, s in enumerate(sub):
            k9 = get_tx_9mer(ref_seq, s["pos"], s["strand"] == "-")
            fp80, _fp90, fp98 = lut_c.get(k9, (0.0, 0.0, 0.0))
            r80_ivts[idx] = max(0.0, s["r80"] - fp80)
            r98_ivts[idx] = max(0.0, s["r98"] - fp98)
        arr = {
            "y": y,
            "r_adapt": np.array([s["r_adapt"] for s in sub], dtype=np.float32),
            "r50": np.array([s["r50"] for s in sub], dtype=np.float32),
            "r80": np.array([s["r80"] for s in sub], dtype=np.float32),
            "r90": np.array([s["r90"] for s in sub], dtype=np.float32),
            "r95": np.array([s["r95"] for s in sub], dtype=np.float32),
            "r98": np.array([s["r98"] for s in sub], dtype=np.float32),
            "r80_ivtsub": r80_ivts,
            "r98_ivtsub": r98_ivts,
            "rank_score": np.array([s["rank_score"] for s in sub], dtype=np.float32),
            "rank_score_shape": np.array([s["rank_score_shape"] for s in sub], dtype=np.float32),
            "rank_score_phased": np.array([s["rank_score_phased"] for s in sub], dtype=np.float32),
            "called": np.array([1 if s["called"] else 0 for s in sub], dtype=np.int8),
            "called_shape": np.array([1 if s["called_shape_only"] else 0 for s in sub], dtype=np.int8),
            "stage1": np.array([1 if s["stage1_pass"] else 0 for s in sub], dtype=np.int8),
            "tau": float(sub[0].get("modkit_adapt_tau", 0.0)),
            "quant": [(tr[ch][(s["pos"], s["strand"])], s["r_adapt"], s["r80"], s["r90"], s["pi_unshrunk"])
                      for s in sub if (s["pos"], s["strand"]) in tr[ch] and tr[ch][(s["pos"], s["strand"])] >= 0.10 and s["cov"] >= 30],
        }
        ch_compact[ch] = arr

    # DRACH+1 ghost audit (including 9-mer gIVT subtraction!)
    m6a_drach = set()
    for s in sr:
        if s["ch"] == 0 and s["r80"] >= 0.25:
            k5 = s["k5"]
            if len(k5) == 5 and k5[0] in "AGT" and k5[1] in "AG" and k5[2] == "A" and k5[3] == "C" and k5[4] in "ACT":
                m6a_drach.add((s["pos"], s["strand"]))
    g_cnt = {k: 0 for k in ("n", "adapt", "r80", "r80_ivt", "r90", "r98", "r98_ivt", "shape", "phased", "pd")}
    lut_m5c = ivt_lut[3]
    for s in sr:
        if s["ch"] != 3 or (s["pos"], s["strand"]) in tr[3]:
            continue
        step = -1 if s["strand"] == "-" else 1
        if (s["pos"] - step, s["strand"]) in m6a_drach:
            k9 = get_tx_9mer(ref_seq, s["pos"], s["strand"] == "-")
            fp80, _fp90, fp98 = lut_m5c.get(k9, (0.0, 0.0, 0.0))
            g_cnt["n"] += 1
            if s["r_adapt"] >= 0.10: g_cnt["adapt"] += 1
            if s["r80"] >= 0.10: g_cnt["r80"] += 1
            if max(0.0, s["r80"] - fp80) >= 0.10: g_cnt["r80_ivt"] += 1
            if s["r90"] >= 0.10: g_cnt["r90"] += 1
            if s["r98"] >= 0.05: g_cnt["r98"] += 1
            if max(0.0, s["r98"] - fp98) >= 0.05: g_cnt["r98_ivt"] += 1
            if s["called_shape_only"]: g_cnt["shape"] += 1
            if s["stage1_pass"]: g_cnt["phased"] += 1
            if s["called"]: g_cnt["pd"] += 1

    return chrom_ucsc, nr, len(cis), time.time() - t0, ch_compact, g_cnt


def main():
    global GLOBAL_IVT_LUT
    ds = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("--") else "HG002"
    prior_free = "--prior-free" in sys.argv
    workers = 3
    for i, a in enumerate(sys.argv):
        if a == "--workers" and i + 1 < len(sys.argv):
            workers = int(sys.argv[i + 1])
    t0 = time.time()
    GLOBAL_IVT_LUT = load_givt_9mer_table()
    tasks = [(*row, prior_free) for row in SIX_CHROM_DATASETS[ds] if os.path.exists(row[4])]
    print(f"=== Launching 6-CHROM HIGH-DENSITY {ds} ({'PRIOR-FREE' if prior_free else 'SYNTHETIC-PRIORS'}) | {len(tasks)} chroms ({workers} workers) ===")

    agg_ch = {ch: [] for ch in (0, 3, 6)}
    agg_g = {k: 0 for k in ("n", "adapt", "r80", "r80_ivt", "r90", "r98", "r98_ivt", "shape", "phased", "pd")}
    tot_reads = tot_cis = 0
    chroms_done = []

    per_chrom_reads = {}
    with ProcessPoolExecutor(max_workers=min(workers, len(tasks))) as ex:
        for chrom, nr, ncis, dt, ch_c, g_c in ex.map(worker_one_chrom, tasks):
            assert nr > 0, f"Zero reads returned for {ds} {chrom}!"
            chroms_done.append(chrom)
            per_chrom_reads[chrom] = nr
            tot_reads += nr
            tot_cis += ncis
            for ch in (0, 3, 6):
                if ch_c[ch] is not None:
                    agg_ch[ch].append(ch_c[ch])
            for k, v in g_c.items():
                agg_g[k] += v
            m5c_c = int(ch_c[3]["called"].sum()) if ch_c[3] is not None else 0
            m5c_tp = int((ch_c[3]["called"] & ch_c[3]["y"]).sum()) if ch_c[3] is not None else 0
            print(f"  [{ds} {chrom:5s}] {nr:7,d} reads ({dt:5.1f}s) | m5C calls={m5c_c:3d} TP={m5c_tp:3d} | DRACH+1 PD={g_c['pd']}/{g_c['n']} (gIVT98={g_c['r98_ivt']})", flush=True)

    res = {
        "dataset": f"{ds}_6CHROM",
        "chroms": chroms_done,
        "per_chrom_reads": per_chrom_reads,
        "prior_free": prior_free,
        "reads": tot_reads,
        "cis_pairs": tot_cis,
        "channels": {},
        "modkit_2d_pareto": {},
        "drach_p1_ghost_audit": agg_g,
        "precision_fisher_pd_vs_shape": {},
    }

    print(f"\n================ 6-CHROM HIGH-DENSITY {ds} ({'PRIOR-FREE' if prior_free else 'SYNTHETIC-PRIORS'}) | {tot_reads:,} reads | {tot_cis:,} cis pairs ================")
    for ch, tname in CH_TRUTH.items():
        parts = agg_ch[ch]
        y = np.concatenate([p["y"] for p in parts]).astype(np.int64)
        n_truth = int(y.sum())
        cols = {k: np.concatenate([p[k] for p in parts]) for k in ("r_adapt", "r50", "r80", "r90", "r95", "r98", "r80_ivtsub", "r98_ivtsub", "rank_score", "rank_score_shape", "rank_score_phased", "called", "called_shape", "stage1")}
        tau_med = float(np.median([p["tau"] for p in parts]))
        methods = {
            f"modkit adapt (med p10={tau_med:.2f})": (cols["r_adapt"] >= 0.10, cols["r_adapt"]),
            "modkit@0.80 (r>=10%)": (cols["r80"] >= 0.10, cols["r80"]),
            "modkit@0.98 (r>=5%)": (cols["r98"] >= 0.05, cols["r98"]),
            "modkit@0.98 + 9mer gIVT sub": (cols["r98_ivtsub"] >= 0.05, cols["r98_ivtsub"]),
            "Shape-only (unph DBH)": (cols["called_shape"] == 1, cols["rank_score_shape"]),
            "Phased-only (Stage-1)": (cols["stage1"] == 1, cols["rank_score_phased"]),
            "PhasedDeconv (1-stage DBH)": (cols["called"] == 1, cols["rank_score"]),
        }
        print(f"\n--- {tname}: universe={len(y):,} site-channels, covered truth={n_truth:,} ---")
        ch_out = {}
        for mname, (cmask, sc) in methods.items():
            auroc, auprc, bf1 = auroc_and_auprc(y, sc.astype(np.float64))
            nc = int(cmask.sum()); tp = int(y[cmask].sum())
            pr = tp / max(nc, 1); rc = tp / max(n_truth, 1)
            f1 = 2 * pr * rc / max(pr + rc, 1e-12)
            print(f"  {mname:30s} calls={nc:6d} TP={tp:5d} prec={pr:6.1%} rec={rc:6.1%} F1={f1:.3f} | AUROC={auroc:.4f} AUPRC={auprc:.4f} BestF1={bf1:.4f}")
            ch_out[mname] = {"calls": nc, "tp": tp, "prec": round(pr, 4), "rec": round(rc, 4), "f1": round(f1, 4), "auroc": round(auroc, 4), "auprc": round(auprc, 4), "best_f1": round(bf1, 4)}

        # Exact 2-sided Fisher's exact test: PhasedDeconv precision vs Shape-only precision!
        pd_tp = ch_out["PhasedDeconv (1-stage DBH)"]["tp"]
        pd_fp = ch_out["PhasedDeconv (1-stage DBH)"]["calls"] - pd_tp
        sh_tp = ch_out["Shape-only (unph DBH)"]["tp"]
        sh_fp = ch_out["Shape-only (unph DBH)"]["calls"] - sh_tp
        fp_val, or_val = fisher_exact_2x2_pval(sh_fp, sh_tp, pd_fp, pd_tp)
        res["precision_fisher_pd_vs_shape"][tname] = {"pd_tp": pd_tp, "pd_fp": pd_fp, "sh_tp": sh_tp, "sh_fp": sh_fp, "fisher_p": fp_val, "odds_ratio": round(or_val, 3)}
        print(f"  [Precision Fisher PD vs Shape] PD={pd_tp}/{pd_tp+pd_fp} ({pd_tp/max(pd_tp+pd_fp,1):.1%}) vs Shape={sh_tp}/{sh_tp+sh_fp} ({sh_tp/max(sh_tp+sh_fp,1):.1%}) -> OR={or_val:.2f}, Fisher p={fp_val:.3e}")

        # ModkitOpt 2D Oracle 60-grid sweep
        best_grid = {"f1": 0.0}
        best_prec_rec = {"prec": 0.0, "rec": 0.0}
        pd_rec = ch_out["PhasedDeconv (1-stage DBH)"]["rec"]
        for ml_key in ("r_adapt", "r50", "r80", "r90", "r95", "r98"):
            vals = cols[ml_key]
            for st_cut in (0.01, 0.02, 0.03, 0.05, 0.08, 0.10, 0.15, 0.20, 0.30, 0.50):
                mask = vals >= st_cut
                nc = int(mask.sum())
                if nc == 0: continue
                tp = int(y[mask].sum()); pr = tp / nc; rc = tp / max(n_truth, 1)
                f1v = 2 * pr * rc / max(pr + rc, 1e-12)
                if f1v > best_grid["f1"]:
                    best_grid = {"ml": ml_key, "stoich": st_cut, "calls": nc, "tp": tp, "prec": round(pr, 4), "rec": round(rc, 4), "f1": round(f1v, 4)}
                if rc >= pd_rec * 0.95 and pr > best_prec_rec["prec"]:
                    best_prec_rec = {"ml": ml_key, "stoich": st_cut, "calls": nc, "tp": tp, "prec": round(pr, 4), "rec": round(rc, 4), "f1": round(f1v, 4)}
        res["modkit_2d_pareto"][tname] = {"oracle_best_f1": best_grid, "oracle_best_prec_at_pd_rec": best_prec_rec}
        print(f"  [ModkitOpt 2D Oracle Sweep]    bestF1={best_grid.get('f1',0):.3f} ({best_grid.get('ml')}>={best_grid.get('stoich')}, prec={best_grid.get('prec',0):.1%}, rec={best_grid.get('rec',0):.1%}) | prec@PD_rec={best_prec_rec.get('prec',0):.1%}")

        q_all = [row for p in parts for row in p["quant"]]
        if len(q_all) >= 5:
            tv = [r[0] for r in q_all]
            print(f"  [Quantification, n={len(q_all):,} covered truth sites, cov>=30, truth>=10%]")
            for idx_q, lbl in [(1, "modkit adapt raw"), (2, "modkit r80 raw"), (3, "modkit r90 raw"), (4, "PhasedDeconv pi_unshrunk")]:
                r, rho, mae, bias = pearson_spearman_mae_bias([row[idx_q] for row in q_all], tv)
                print(f"    {lbl:28s} r={r:.4f} rho={rho:.4f} MAE={mae:.4f} bias={bias:+.4f}")
                ch_out.setdefault("quant", {})[lbl] = {"r": round(r, 4), "rho": round(rho, 4), "mae": round(mae, 4), "bias": round(bias, 4), "n": len(q_all)}
        res["channels"][tname] = ch_out

    ng = max(agg_g["n"], 1)
    print(f"\n--- 6-CHROM DRACH+1 Phantom m5C Ghost Audit (n={agg_g['n']:,} non-UBS-seq C sites) ---")
    for k, lbl in [("adapt", "modkit_adapt"), ("r80", "modkit_80_raw"), ("r80_ivt", "modkit_80_plus_gIVT"),
                   ("r98", "modkit_98_raw"), ("r98_ivt", "modkit_98_plus_gIVT"),
                   ("shape", "shape_only_unph"), ("phased", "phased_only"), ("pd", "phaseddeconv_zero_ivt")]:
        print(f"  {lbl:24s}: {agg_g[k]:6,d} / {agg_g['n']:,} ({agg_g[k]/ng:.3%})")

    tag = f"{ds.lower()}_6chrom_{'pf' if prior_free else 'syn'}"
    out_p = os.path.join(OUT_DIR, f"phase5_{tag}.json")
    with open(out_p, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nTotal wall time {time.time()-t0:.1f}s | Saved {out_p}")


if __name__ == "__main__":
    main()
