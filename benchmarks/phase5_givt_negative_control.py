#!/usr/bin/env python3
"""
Phase-5 Human Unmodified Negative Control: GM12878 Whole-Transcriptome gIVT (RNA004)
  Data: ENA PRJEB102644 (ERR15839422, Dorado 0.8.1 / rna004_130bps_sup@v5.1.0, 4mods: m6A, I, m5C, pseU)
  Method: Stream unaligned 2GB head slice -> minimap2 -ax splice -uf -k14 -y -> GRCh38 (hg38.fa.gz)
          -> run EXACT SAME frozen `phaseddeconv` (`prior_free=True`) across ALL covered human sites (cov >= 20)!
  Goal: Measure exact empirical False Positive Rate (FPR) on real unmodified human 9-mer transcriptomes!
"""

import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from phaseddeconv.core import PhasedDeconvConfig, MOD_NAMES
from phaseddeconv.bam_engine import load_fasta_dict, run_chrom_pileup
from phase5_v52_rrna_benchmark import align_unmapped_bam_to_records

DATA_DIR = os.path.join(HERE, "data")
OUT_DIR = os.path.join(HERE, "results")
GIVT_BAM = os.path.join(DATA_DIR, "cellular_truth", "gm12878_givt_pass_200mb.bam")
if not os.path.exists(GIVT_BAM):
    GIVT_BAM = os.path.join(DATA_DIR, "cellular_truth", "gm12878_givt_2gb.bam")
HG38_FA = os.path.join(DATA_DIR, "hg002_chr22", "hg38_8chroms.fa")

STD_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}


def process_one_chrom(args):
    chrom, recs, ref_seq = args
    cfg = PhasedDeconvConfig(prior_free=True)
    # 4mods in GM12878 gIVT: m6A (0), Inosine (1), m5C (3), pseU (6)
    sr, _cis, nr = run_chrom_pileup(recs, ref_seq, chrom, None, cfg, channels_to_eval=[0, 1, 3, 6])
    # Return compact summary counts per channel to minimize IPC
    counts = {}
    for ch in (0, 1, 3, 6):
        sub = [s for s in sr if s["ch"] == ch]
        counts[ch] = {
            "n_sites": len(sub),
            "modkit_adapt": sum(1 for s in sub if s["r_adapt"] >= 0.10),
            "modkit_80": sum(1 for s in sub if s["r80"] >= 0.10),
            "modkit_90": sum(1 for s in sub if s["r90"] >= 0.10),
            "modkit_98": sum(1 for s in sub if s["r98"] >= 0.05),
            "shape_only": sum(1 for s in sub if s["called_shape_only"]),
            "phased_only": sum(1 for s in sub if s["stage1_pass"]),
            "phaseddeconv": sum(1 for s in sub if s["called"]),
        }
    return chrom, nr, counts


def main():
    t0 = time.time()
    givt_bam = sys.argv[1] if len(sys.argv) > 1 else GIVT_BAM
    hg38_fa = sys.argv[2] if len(sys.argv) > 2 else HG38_FA
    out_p = sys.argv[3] if len(sys.argv) > 3 else os.path.join(OUT_DIR, "phase5_gm12878_givt_negative_control.json")
    os.makedirs(os.path.dirname(os.path.abspath(out_p)), exist_ok=True)
    print(f"[gIVT] Aligning {givt_bam} to {hg38_fa} via minimap2 -ax splice -uf -k14 -y ...")
    by_chrom, n_aln = align_unmapped_bam_to_records(givt_bam, hg38_fa, preset="splice", max_reads=250000, threads=14)
    # Filter to standard chromosomes & MAPQ >= 10
    filt = {}
    tot_kept = 0
    for c, recs in by_chrom.items():
        if c not in STD_CHROMS:
            continue
        k = [r for r in recs if r[3] >= 10]
        if k:
            filt[c] = k
            tot_kept += len(k)
    print(f"[gIVT] Aligned {n_aln:,} primary reads -> kept {tot_kept:,} MAPQ>=10 reads across {len(filt)} standard chroms in {time.time()-t0:.1f}s")

    print(f"[gIVT] Loading {hg38_fa} for {len(filt)} chromosomes ...")
    refs = load_fasta_dict(hg38_fa)
    tasks = [(c, filt[c], refs[c]) for c in sorted(filt) if c in refs]
    del refs, filt, by_chrom

    agg = {ch: {k: 0 for k in ("n_sites", "modkit_adapt", "modkit_80", "modkit_90", "modkit_98", "shape_only", "phased_only", "phaseddeconv")} for ch in (0, 1, 3, 6)}
    tot_proc = 0
    with ProcessPoolExecutor(max_workers=12) as ex:
        for chrom, nr, counts in ex.map(process_one_chrom, tasks):
            tot_proc += nr
            for ch in (0, 1, 3, 6):
                for k, v in counts[ch].items():
                    agg[ch][k] += v
            print(f"  [{chrom}] {nr:,} reads | m5C sites={counts[3]['n_sites']:,} mk98={counts[3]['modkit_98']} PD={counts[3]['phaseddeconv']}")

    print(f"\n=== HUMAN UNMODIFIED GM12878 gIVT (Dorado v5.1.0, PRIOR-FREE) | {tot_proc:,} reads | {time.time()-t0:.1f}s ===")
    res = {"dataset": "GM12878_gIVT_PRJEB102644", "dorado": "0.8.1_v5.1.0", "reads": tot_proc, "channels": {}}
    for ch in (0, 1, 3, 6):
        m = MOD_NAMES[ch]
        d = agg[ch]
        ns = max(d["n_sites"], 1)
        print(f"\n--- {m}: {d['n_sites']:,} covered unmodified human sites (cov>=20) ---")
        ch_out = {"n_sites": d["n_sites"]}
        for lbl, key in [
            ("modkit adapt (r>=10%)", "modkit_adapt"),
            ("modkit@0.80 (r>=10%)", "modkit_80"),
            ("modkit@0.90 (r>=10%)", "modkit_90"),
            ("modkit@0.98 (r>=5%)", "modkit_98"),
            ("Shape-only (DBH)", "shape_only"),
            ("Phased-only", "phased_only"),
            ("PhasedDeconv (prior-free)", "phaseddeconv"),
        ]:
            fp = d[key]
            fpr = fp / ns
            print(f"  {lbl:28s}: FP={fp:6d} / {d['n_sites']:,}  (empirical FPR = {fpr:.5%})")
            ch_out[lbl] = {"fp": fp, "fpr": round(fpr, 7)}
        res["channels"][m] = ch_out

    with open(out_p, "w") as f:
        json.dump(res, f, indent=2)
    print("\nSaved", out_p)


if __name__ == "__main__":
    main()
