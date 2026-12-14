#!/usr/bin/env python3
"""
Drop-in CLI: `phaseddeconv pileup`
Streams any Dorado MM/ML BAM + Reference FASTA -> extended bedMethyl TSV
with PhasedDeconv IUT calibration, DDR (2018) DBH-SD FDR q-values, unshrunk & called stoichiometry,
OOD CIGAR-error warnings, and validated single-molecule cis co-modification pairs.
"""

import argparse
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
import json
import os
import sys
import time

from .core import CalibrationPriors, PhasedDeconvConfig, MOD_CHANNELS, MOD_NAMES
from .bam_engine import load_fasta_dict, read_bam_header_and_records, run_chrom_pileup


def _pileup_chrom_worker(task):
    """Top-level pickle-safe chromosome worker for --threads > 1."""
    idx, cname, buf, ref_seq, priors_path, cfg = task
    priors = None if cfg.prior_free else CalibrationPriors.load_synthetic(priors_path)
    sr, cp, nr = run_chrom_pileup(buf, ref_seq, cname, priors, cfg)
    return idx, sr, cp, nr

MOD_CODE_SHORT = {
    "m6A": "a", "Inosine": "17596", "2OmeA": "69426",
    "m5C": "m", "2OmeC": "19228", "2OmeG": "19229",
    "pseU": "17802", "2OmeU": "19227",
}


def write_bedmethyl(site_results, out_path, called_only=False):
    """Write 23-column extended bedMethyl TSV (cols 1-10 standard bedMethyl + PhasedDeconv cols 11-23)."""
    with open(out_path, "w") as f:
        f.write(
            "#chrom\tstart\tend\tmod_code\tscore\tstrand\tthickStart\tthickEnd\tcolor\t"
            "N_valid_cov\tpct_mod_called\tpct_mod_unshrunk\traw_r80\traw_r98\t"
            "p_phased\tp_shape\tp_iut\tq_iut_dbh\trank_score\thas_active_nb\tcigar_err\tood_warning\tcalled\n"
        )
        for r in site_results:
            if called_only and not r["called"]:
                continue
            p = r["pos"]
            code = MOD_CODE_SHORT.get(r["mod"], r["mod"])
            f.write(
                f"{r['chrom']}\t{p}\t{p+1}\t{code}\t{r['cov']}\t{r['strand']}\t{p}\t{p+1}\t255,0,0\t"
                f"{r['cov']}\t{r['pi_called']*100:.2f}\t{r['pi_unshrunk']*100:.2f}\t"
                f"{r['r80']:.4f}\t{r['r98']:.4f}\t"
                f"{r['p_phased']:.3e}\t{r['p_shape']:.3e}\t{r['p_iut']:.3e}\t{r['q_iut']:.3e}\t"
                f"{r['rank_score']:.5f}\t{int(r['has_nb'])}\t{r['cigar_err']:.4f}\t{int(r['ood_warn'])}\t{int(r['called'])}\n"
            )


def cmd_pileup(args):
    t0 = time.time()
    refs = load_fasta_dict(args.ref)
    cfg = PhasedDeconvConfig(
        peak_thresh_idx=5 if args.peak_threshold >= 0.97 else 4,
        fdr_alpha=args.fdr,
        min_stoich=args.min_stoich,
        min_cov=args.min_cov,
        ood_cigar_err=args.ood_err,
        prior_free=args.prior_free,
    )
    priors = None if args.prior_free else CalibrationPriors.load_synthetic(args.priors)

    ref_names, rec_gen = read_bam_header_and_records(
        args.bam, min_mapq=args.min_mapq, allow_secondary=False
    )
    if not ref_names:
        sys.stderr.write("ERROR: Input BAM has no standard BAM header.\n")
        sys.exit(1)

    # Group streaming records by ref_id (assumes coordinate-sorted BAM!)
    all_sites = []
    all_cis = []
    tot_reads = 0
    cur_rid = None
    cur_buf = []
    n_threads = max(1, int(args.threads))

    if n_threads == 1:
        def flush(rid, buf):
            nonlocal tot_reads
            if rid is None or not buf:
                return
            cname = ref_names[rid]
            if args.chrom and cname != args.chrom:
                return
            if cname not in refs:
                return
            sr, cp, nr = run_chrom_pileup(buf, refs[cname], cname, priors, cfg)
            all_sites.extend(sr)
            all_cis.extend(cp)
            tot_reads += nr

        for rec in rec_gen:
            rid = rec[0]
            if cur_rid is None:
                cur_rid = rid
            elif rid != cur_rid:
                flush(cur_rid, cur_buf)
                cur_buf = []
                cur_rid = rid
            cur_buf.append(rec)
        flush(cur_rid, cur_buf)
    else:
        # Bounded chromosome-level multiprocessing: preserves deterministic order & caps RAM
        completed = {}
        pending = set()
        sub_idx = 0

        def drain_one(ex_pending):
            done, still = wait(ex_pending, return_when=FIRST_COMPLETED)
            for fut in done:
                idx_r, sr, cp, nr = fut.result()
                completed[idx_r] = (sr, cp, nr)
            return still

        with ProcessPoolExecutor(max_workers=n_threads) as ex:
            def submit_chrom(rid, buf):
                nonlocal sub_idx, pending
                if rid is None or not buf:
                    return
                cname = ref_names[rid]
                if args.chrom and cname != args.chrom:
                    return
                if cname not in refs:
                    return
                while len(pending) >= n_threads:
                    pending = drain_one(pending)
                pending.add(ex.submit(_pileup_chrom_worker, (sub_idx, cname, buf, refs[cname], args.priors, cfg)))
                sub_idx += 1

            for rec in rec_gen:
                rid = rec[0]
                if cur_rid is None:
                    cur_rid = rid
                elif rid != cur_rid:
                    submit_chrom(cur_rid, cur_buf)
                    cur_buf = []
                    cur_rid = rid
                cur_buf.append(rec)
            submit_chrom(cur_rid, cur_buf)
            while pending:
                pending = drain_one(pending)

        for idx_r in sorted(completed):
            sr, cp, nr = completed[idx_r]
            all_sites.extend(sr)
            all_cis.extend(cp)
            tot_reads += nr

    write_bedmethyl(all_sites, args.out, called_only=args.called_only)
    if args.cis_out:
        with open(args.cis_out, "w") as f:
            f.write("chrom\tstrand\tpos1\tmod1\tpos2\tmod2\tdist\tn_shared\tc00\tc01\tc10\tc11\todds_ratio\tfisher_p\tq_fisher\n")
            for p in all_cis:
                f.write(
                    f"{p['chrom']}\t{p['strand']}\t{p['pos1']}\t{p['mod1']}\t{p['pos2']}\t{p['mod2']}\t"
                    f"{p['dist']}\t{p['n_shared']}\t{p['c00']}\t{p['c01']}\t{p['c10']}\t{p['c11']}\t"
                    f"{p['odds_ratio']}\t{p['fisher_p']:.3e}\t{p.get('q_fisher', 1.0):.3e}\n"
                )
    n_called = sum(1 for r in all_sites if r["called"])
    sys.stderr.write(
        f"[phaseddeconv pileup] Processed {tot_reads:,} reads | {len(all_sites):,} covered sites | "
        f"{n_called:,} called (1-stage DBH-FDR<={cfg.fdr_alpha}) | "
        f"{len(all_cis):,} cis co-mod pairs in {time.time()-t0:.1f}s -> {args.out}\n"
    )


def main():
    ap = argparse.ArgumentParser(prog="phaseddeconv", description="Post-Dorado RNA004 Multi-Modification Deconvolution & Calibration")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("pileup", help="Deconvolve and calibrate a coordinate-sorted Dorado MM/ML BAM")
    p.add_argument("bam", help="Coordinate-sorted Dorado BAM with MM/ML tags")
    p.add_argument("-r", "--ref", required=True, help="Reference FASTA (.fa or .fa.gz)")
    p.add_argument("-o", "--out", required=True, help="Output extended bedMethyl TSV")
    p.add_argument("--cis-out", default=None, help="Optional output TSV for validated cis co-modification pairs")
    p.add_argument("--chrom", default=None, help="Optional single chromosome filter")
    p.add_argument("--priors", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "priors", "v6_sup_priors.npz"))
    p.add_argument("--prior-free", action="store_true", help="Self-calibrating mode (zero synthetic priors; works on any Dorado version)")
    p.add_argument("--peak-threshold", type=float, default=0.98, choices=[0.95, 0.98], help="Bimodal peak ML cutoff (default: 0.98)")
    p.add_argument("--fdr", type=float, default=0.05, help="Exact 1-stage DBH-FDR alpha on Berger IUT p-values (default: 0.05)")
    p.add_argument("--min-stoich", type=float, default=0.05, help="Minimum excess peak stoichiometry (default: 0.05)")
    p.add_argument("--min-cov", type=int, default=20, help="Minimum aligned coverage (default: 20)")
    p.add_argument("--min-mapq", type=int, default=10, help="Minimum MAPQ (default: 10)")
    p.add_argument("--ood-err", type=float, default=0.45, help="CIGAR error threshold for OOD_WARNING flag")
    p.add_argument("-t", "--threads", type=int, default=1, help="Number of parallel chromosome worker processes (default: 1)")
    p.add_argument("--called-only", action="store_true", help="Write only FDR-called sites")
    p.set_defaults(func=cmd_pileup)
    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
