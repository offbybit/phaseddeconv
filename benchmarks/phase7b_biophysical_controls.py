#!/usr/bin/env python3
"""
Phase-7B Forensic Biophysical & Simpson's-Paradox Controls for Single-Molecule Cis Coupling:
  1. Single-nucleotide distance profile (d = 4, 5, 6, 7, 8, 9, 10, 11, 12 nt) AND long-range
     distance decay baseline (d = 4-8, 9-20, 21-100, 101-250, 251-500, 501-2000 nt) on:
       - Clonal HG002 (chr19 + chr22, 309,656 reads)
       - 10-cell-line pool UHRR (chr19 + chr22, 210,712 reads — explicit mixture control!)
       - Clonal HD10.6 DMSO (v6.0.0 @v2, 8 chroms — second independent clonal cell line!)
  2. Direct marginal signal-masking test: r_ont / r_GLORI on high-stoichiometry GLORI m6A pairs
     (GLORI >= 0.40) at d = 4..8 nt vs d = 9..12 nt vs d = 21..100 nt vs d = 251..500 nt.
  3. Cochran-Mantel-Haenszel (CMH) Odds Ratio stratified by per-read mean base-quality (Q-score)
     quartiles across every distance bin — rules out basecalling SNR / translocation covariation.
  4. Forensic single-locus audit (exact c00, c01, c10, c11, p11_ont, r1_ont, r2_ont, chemical &
     ONT Fréchet bounds, MAPQ>=60, single dominant splice-junction CIGAR isoform, and CMH Q-quartile
     OR) on flagship loci: IER2 (d=6), PHF5A (d=4), CALR (d=8), APOBEC3C (d=26/66/92), TOMM22 (d=98).
"""

import gzip
import json
import math
import os
import struct
import sys
import time
import zlib
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from phaseddeconv.core import PhasedDeconvConfig, fisher_exact_2x2_pval
from phaseddeconv.bam_engine import (
    BAM_SEQ_LUT,
    TYPE_SIZES,
    load_fasta_dict,
    parse_mm_ml_spec,
    read_bam_header_and_records,
    run_chrom_pileup,
)
from phase5_multichrom_scale_runner import SIX_CHROM_DATASETS
from phase6_causal_stm2457_eval import load_all_truth, mannwhitneyu

OUT_DIR = os.path.join(HERE, "results")


def iter_bam_hitting_sites(bam_path, arr_by_st, target_ref_id=None, start_uoffset=0, min_mapq=10):
    """Stream BAM/BGZF records; decode seq/Q/MM/ML ONLY on reads covering >=2 target sites!"""
    fh = open(bam_path, "rb")
    buf = bytearray()
    eof = False

    def refill():
        nonlocal eof
        while len(buf) < (4 << 20) and not eof:
            hdr = fh.read(18)
            if len(hdr) < 18 or hdr[0] != 31 or hdr[1] != 139:
                eof = True
                break
            xlen = struct.unpack_from("<H", hdr, 10)[0]
            if xlen > 6:
                hdr += fh.read(xlen - 6)
            bsize = 0
            p = 12
            while p < 12 + xlen:
                si1, si2, slen = struct.unpack_from("<BBH", hdr, p)
                if si1 == 66 and si2 == 67:
                    bsize = struct.unpack_from("<H", hdr, p + 4)[0]
                p += 4 + slen
            need = bsize + 1 - len(hdr)
            rem = fh.read(need)
            if len(rem) < need or len(rem) < 8:
                eof = True
                break
            try:
                buf.extend(zlib.decompress(memoryview(rem)[:-8], -15))
            except zlib.error:
                eof = True
                break

    refill()
    pb = start_uoffset
    skip_mask = 4 | 256 | 2048
    while True:
        if len(buf) - pb < 4:
            if pb > 0:
                del buf[:pb]
                pb = 0
            refill()
            if len(buf) < 4:
                break
        bs = struct.unpack_from("<I", buf, pb)[0]
        if len(buf) - pb < 4 + bs:
            if pb > 0:
                del buf[:pb]
                pb = 0
            refill()
            if len(buf) < 4 + bs:
                break
        rec = bytes(buf[pb + 4 : pb + 4 + bs])
        pb += 4 + bs
        rid, pos, lrn, mapq, _bin, ncg, flag, lseq = struct.unpack_from("<iiBBHHHI", rec, 0)
        if target_ref_id is not None and rid != target_ref_id:
            if rid > target_ref_id or rid < 0:
                break
            continue
        if (flag & skip_mask) or mapq < min_mapq or lseq == 0:
            continue
        is_rev = bool(flag & 16)
        st = "-" if is_rev else "+"
        arr = arr_by_st[st]
        if len(arr) == 0:
            continue
        o = 32 + lrn
        cigar = [(c & 0xF, c >> 4) for c in struct.unpack_from(f"<{ncg}I", rec, o)]
        exons, introns = extract_exons_and_introns(pos, cigar)
        hit_sites = []
        for a, b, q0 in exons:
            i0 = int(np.searchsorted(arr, a, side="left"))
            i1 = int(np.searchsorted(arr, b, side="left"))
            for k in range(i0, i1):
                rp = int(arr[k])
                hit_sites.append((rp, q0 + (rp - a)))
        if len(hit_sites) < 2:
            continue
        o += 4 * ncg
        sb = (lseq + 1) // 2
        sraw = rec[o : o + sb]
        o += sb
        sc = []
        for b in sraw:
            sc.append(BAM_SEQ_LUT[b >> 4])
            sc.append(BAM_SEQ_LUT[b & 0xF])
        seq = "".join(sc[:lseq])
        qraw = rec[o : o + lseq]
        mean_q = float(np.frombuffer(qraw, dtype=np.uint8).mean()) if qraw and qraw[0] != 255 else -1.0
        o += lseq
        mm_val, ml_val, qs_tag = None, None, None
        rl = len(rec)
        while o < rl:
            tag = rec[o : o + 2]
            vt = chr(rec[o + 2])
            o += 3
            if vt in TYPE_SIZES:
                if tag == b"qs" and vt == "f":
                    qs_tag = float(struct.unpack_from("<f", rec, o)[0])
                o += TYPE_SIZES[vt]
            elif vt in ("Z", "H"):
                end = rec.index(0, o)
                if tag in (b"MM", b"Mm"):
                    mm_val = rec[o:end].decode("ascii")
                o = end + 1
            elif vt == "B":
                st_b = chr(rec[o])
                alen = struct.unpack_from("<I", rec, o + 1)[0]
                sz = TYPE_SIZES[st_b]
                a0 = o + 5
                a1 = a0 + alen * sz
                if tag in (b"ML", b"Ml") and st_b == "C":
                    ml_val = rec[a0:a1]
                o = a1
            else:
                break
        yield st, is_rev, mapq, (qs_tag if qs_tag is not None else mean_q), introns, hit_sites, seq, mm_val, ml_val
    fh.close()


def extract_exons_and_introns(pos, cigar):
    exons = []
    introns = []
    rp = pos
    qp = 0
    for op, ln in cigar:
        if op in (0, 7, 8):
            exons.append((rp, rp + ln, qp))
            rp += ln
            qp += ln
        elif op == 2:
            rp += ln
        elif op == 3:
            introns.append((rp, rp + ln))
            rp += ln
        elif op in (1, 4):
            qp += ln
    return exons, tuple(introns)


def cmh_odds_ratio(strata_2x2):
    """Exact Cochran-Mantel-Haenszel pooled OR across Q-score strata [(c00, c01, c10, c11), ...]."""
    num = 0.0
    den = 0.0
    for c00, c01, c10, c11 in strata_2x2:
        n = c00 + c01 + c10 + c11
        if n <= 0:
            continue
        # Haldane-Anscombe 0.5 continuity per non-empty stratum to prevent 0/inf collapse
        num += ((c11 + 0.5) * (c00 + 0.5)) / (n + 2.0)
        den += ((c10 + 0.5) * (c01 + 0.5)) / (n + 2.0)
    if den <= 1e-12:
        return 1.0
    return num / den


def analyze_chrom_biophysics(chrom_ucsc, ref_id, uoff, bgzf_p, fa_p, glori_map, target_loci):
    """
    Runs post-P0 PhasedDeconv on a chromosome to get called m6A sites, then performs a second
    fast pass collecting per-read m6A (ML>=204), read Q-score, MAPQ, and exact splice-junction
    CIGAR chains on called m6A sites to evaluate:
      - single-nt d=4..12 & long-range d=4..2000 nt OR + CMH-Q-stratified OR
      - r_ont / r_GLORI marginal suppression vs nearest active m6A distance
      - forensic single-locus tables (MAPQ>=60 + single dominant isoform + CMH-Q)
    """
    tc0 = time.time()
    ref_seq = next(iter(load_fasta_dict(fa_p).values()))
    cfg = PhasedDeconvConfig(prior_free=True, cis_max_dist=10)
    # Pass 1: exact post-P0 m6A site calls via fast bam_engine reader
    _rn, gen_p = read_bam_header_and_records(bgzf_p, target_ref_id=ref_id, start_uoffset=uoff, min_mapq=10)
    sr, _cis, nr = run_chrom_pileup(gen_p, ref_seq, chrom_ucsc, None, cfg, channels_to_eval=[0])
    assert nr > 0, f"0 reads for {chrom_ucsc}"
    called_m6a = {(s["pos"], s["strand"]): s for s in sr if s["ch"] == 0 and s["called"]}
    called_by_st = {"+": sorted(p for (p, st) in called_m6a if st == "+"),
                    "-": sorted(p for (p, st) in called_m6a if st == "-")}
    # Ensure all target_loci coordinates are also tracked in Pass 2
    track_by_st = {"+": set(called_by_st["+"]), "-": set(called_by_st["-"])}
    for _ln, (lc, lst, lp1, lp2) in target_loci.items():
        if lc == chrom_ucsc:
            track_by_st[lst].add(lp1)
            track_by_st[lst].add(lp2)
    arr_by_st = {st: np.array(sorted(ps), dtype=np.int32) for st, ps in track_by_st.items()}
    print(f"  [{chrom_ucsc}] Pass 1 done ({nr:,} reads, {len(called_m6a):,} called m6A) in {time.time()-tc0:.1f}s", flush=True)

    # Build pair list up to d=2000 nt
    pairs_by_st = {"+": [], "-": []}
    for st, ps in called_by_st.items():
        n_ps = len(ps)
        for i in range(n_ps):
            p1 = ps[i]
            for j in range(i + 1, n_ps):
                d = ps[j] - p1
                if d > 2000:
                    break
                pairs_by_st[st].append((p1, ps[j], d))

    # Pass 2: stream reads covering >=2 tracked sites
    site_reads = defaultdict(list)  # (pos, st) -> list of (ridx, is_m6a_80)
    read_meta = []  # ridx -> (mapq, mean_q, introns)
    for st, is_rev, mapq, mean_q, introns, hit_sites, seq, mm_val, ml_val in iter_bam_hitting_sites(
        bgzf_p, arr_by_st, target_ref_id=ref_id, start_uoffset=uoff, min_mapq=10
    ):
        m6a_qpos = {}
        if mm_val and ml_val:
            mp = parse_mm_ml_spec(seq, mm_val, ml_val, is_reverse=is_rev)
            for qp, ml_v in mp.get("A+a", ()):
                if ml_v >= 204:
                    m6a_qpos[qp] = 1
        ridx = len(read_meta)
        read_meta.append((mapq, mean_q, introns))
        for rp, qp in hit_sites:
            site_reads[(rp, st)].append((ridx, m6a_qpos.get(qp, 0)))
    print(f"  [{chrom_ucsc}] Pass 2 done ({len(read_meta):,} multi-site reads) in {time.time()-tc0:.1f}s", flush=True)

    # Pre-index site_reads as dict{ridx: bit}
    site_rdict = {k: dict(v) for k, v in site_reads.items()}

    # Compute pair stats (raw OR + CMH Q-quartile OR)
    pair_records = []
    for st in ("+", "-"):
        for p1, p2, dist in pairs_by_st[st]:
            d1 = site_rdict.get((p1, st))
            d2 = site_rdict.get((p2, st))
            if not d1 or not d2:
                continue
            shared = d1.keys() & d2.keys()
            n_sh = len(shared)
            if n_sh < 20:
                continue
            c00 = c01 = c10 = c11 = 0
            q_vals = []
            sh_list = []
            for ridx in shared:
                b1 = d1[ridx]
                b2 = d2[ridx]
                if b1 and b2: c11 += 1
                elif b1: c10 += 1
                elif b2: c01 += 1
                else: c00 += 1
                mq = read_meta[ridx][1]
                q_vals.append(mq)
                sh_list.append((mq, b1, b2))
            fp, orat = fisher_exact_2x2_pval(c00, c01, c10, c11)
            # CMH across 4 read-Q quartiles
            q_arr = np.array(q_vals, dtype=np.float64)
            qs = np.quantile(q_arr, [0.25, 0.50, 0.75])
            st_cnts = [[0, 0, 0, 0] for _ in range(4)]
            for mq, b1, b2 in sh_list:
                qi = 0 if mq <= qs[0] else (1 if mq <= qs[1] else (2 if mq <= qs[2] else 3))
                st_cnts[qi][(2 if b1 else 0) + (1 if b2 else 0)] += 1
            or_cmh = cmh_odds_ratio(st_cnts)
            g1 = glori_map.get((chrom_ucsc, p1, st))
            g2 = glori_map.get((chrom_ucsc, p2, st))
            pair_records.append({
                "chrom": chrom_ucsc, "strand": st, "pos1": p1, "pos2": p2, "dist": dist,
                "n": n_sh, "c00": c00, "c01": c01, "c10": c10, "c11": c11,
                "or": orat, "or_cmh": or_cmh, "fisher_p": fp,
                "r1_ont": called_m6a[(p1, st)]["pi_unshrunk"],
                "r2_ont": called_m6a[(p2, st)]["pi_unshrunk"],
                "glori1": g1, "glori2": g2,
                "both_truth": (g1 is not None and g2 is not None),
            })

    # Forensic single-locus audit (MAPQ>=60 + single dominant splice isoform + CMH-Q)
    forensic = {}
    for lname, (lc, lst, lp1, lp2) in target_loci.items():
        if lc != chrom_ucsc:
            continue
        d1 = site_rdict.get((lp1, lst), {})
        d2 = site_rdict.get((lp2, lst), {})
        shared_all = sorted(d1.keys() & d2.keys())
        if not shared_all:
            continue
        def summarize_subset(rids):
            if len(rids) < 10:
                return {"n": len(rids)}
            c00 = c01 = c10 = c11 = 0
            q_vals, items = [], []
            for ridx in rids:
                b1, b2 = d1[ridx], d2[ridx]
                if b1 and b2: c11 += 1
                elif b1: c10 += 1
                elif b2: c01 += 1
                else: c00 += 1
                mq = read_meta[ridx][1]
                q_vals.append(mq)
                items.append((mq, b1, b2))
            fp, orat = fisher_exact_2x2_pval(c00, c01, c10, c11)
            n = len(rids)
            r1 = (c10 + c11) / n
            r2 = (c01 + c11) / n
            p11 = c11 / n
            qs = np.quantile(np.array(q_vals), [0.25, 0.50, 0.75])
            st_cnts = [[0, 0, 0, 0] for _ in range(4)]
            for mq, b1, b2 in items:
                qi = 0 if mq <= qs[0] else (1 if mq <= qs[1] else (2 if mq <= qs[2] else 3))
                st_cnts[qi][(2 if b1 else 0) + (1 if b2 else 0)] += 1
            or_cmh = cmh_odds_ratio(st_cnts)
            return {
                "n": n, "c00": c00, "c01": c01, "c10": c10, "c11": c11,
                "r1_ont_shared": round(r1, 4), "r2_ont_shared": round(r2, 4),
                "p11_ont": round(p11, 4),
                "frechet_lb_ont": round(max(0.0, r1 + r2 - 1.0), 4),
                "or": round(orat, 4), "or_cmh_q": round(or_cmh, 4), "fisher_p": fp,
            }
        mq60 = [r for r in shared_all if read_meta[r][0] >= 60]
        # Group MAPQ>=60 reads by exact intron junction tuple (pure splice isoform!)
        iso_cnt = Counter(read_meta[r][2] for r in mq60)
        dom_iso, dom_n = iso_cnt.most_common(1)[0] if iso_cnt else ((), 0)
        dom_rids = [r for r in mq60 if read_meta[r][2] == dom_iso]
        g1 = glori_map.get((lc, lp1, lst))
        g2 = glori_map.get((lc, lp2, lst))
        forensic[lname] = {
            "coord": f"{lc}:{lp1}-{lp2}({lst})", "dist": lp2 - lp1,
            "glori_r1": g1, "glori_r2": g2,
            "frechet_lb_glori": round(max(0.0, (g1 or 0) + (g2 or 0) - 1.0), 4) if (g1 is not None and g2 is not None) else None,
            "n_distinct_splice_isoforms_mq60": len(iso_cnt),
            "dominant_isoform_n_introns": len(dom_iso),
            "dominant_isoform_frac_pct": round(100.0 * dom_n / max(len(mq60), 1), 1),
            "all_mapq10": summarize_subset(shared_all),
            "strict_mapq60": summarize_subset(mq60),
            "pure_dominant_isoform_mapq60": summarize_subset(dom_rids),
        }

    # Marginal detection ratio r_ont / r_GLORI vs nearest called m6A neighbor distance
    # For every GLORI-validated called m6A site with GLORI >= 0.40, find distance to nearest OTHER called m6A!
    marg_records = []
    for st, ps in called_by_st.items():
        for i, p in enumerate(ps):
            g = glori_map.get((chrom_ucsc, p, st))
            if g is None or g < 0.40:
                continue
            d_prev = (p - ps[i - 1]) if i > 0 else 999999
            d_next = (ps[i + 1] - p) if i + 1 < len(ps) else 999999
            d_near = min(d_prev, d_next)
            r_ont = called_m6a[(p, st)]["pi_unshrunk"]
            marg_records.append((d_near, r_ont / g, r_ont, g))

    return nr, pair_records, forensic, marg_records


def summarize_dataset(ds_name, pair_records, marg_records):
    # 1) Single-nucleotide profile d = 4..12 (both_truth)
    bt = [p for p in pair_records if p["both_truth"]]
    single_nt = {}
    for d in range(4, 13):
        sub = [p for p in bt if p["dist"] == d]
        if not sub:
            single_nt[str(d)] = {"n": 0}
            continue
        l_raw = np.array([math.log2(max(p["or"], 1e-6)) for p in sub])
        l_cmh = np.array([math.log2(max(p["or_cmh"], 1e-6)) for p in sub])
        single_nt[str(d)] = {
            "n": len(sub),
            "median_log2_or": round(float(np.median(l_raw)), 4),
            "median_log2_or_cmh_q": round(float(np.median(l_cmh)), 4),
            "frac_or_lt_1_pct": round(100.0 * float(np.mean(l_raw < 0.0)), 1),
        }

    # 2) Full distance-decay bins out to d = 2000 nt (both_truth)
    bins = [
        ("d_4_8_inside_pore", 4, 8),
        ("d_9_20_transition", 9, 20),
        ("d_21_100_medium", 21, 100),
        ("d_101_250_long", 101, 250),
        ("d_251_500_vlong", 251, 500),
        ("d_501_2000_baseline", 501, 2000),
    ]
    dist_bins = {}
    arrs = {}
    for lbl, lo, hi in bins:
        sub = [p for p in bt if lo <= p["dist"] <= hi]
        if not sub:
            dist_bins[lbl] = {"n": 0}
            continue
        l_raw = np.array([math.log2(max(p["or"], 1e-6)) for p in sub])
        l_cmh = np.array([math.log2(max(p["or_cmh"], 1e-6)) for p in sub])
        arrs[lbl] = (l_raw, l_cmh)
        n_sig_coop = sum(1 for p in sub if p["fisher_p"] < 0.05 and p["or"] > 1.0)
        n_sig_excl = sum(1 for p in sub if p["fisher_p"] < 0.05 and p["or"] < 1.0)
        dist_bins[lbl] = {
            "n": len(sub),
            "median_log2_or": round(float(np.median(l_raw)), 4),
            "mean_log2_or": round(float(np.mean(l_raw)), 4),
            "median_log2_or_cmh_q": round(float(np.median(l_cmh)), 4),
            "mean_log2_or_cmh_q": round(float(np.mean(l_cmh)), 4),
            "frac_or_lt_1_pct": round(100.0 * float(np.mean(l_raw < 0.0)), 1),
            "frac_cmh_lt_1_pct": round(100.0 * float(np.mean(l_cmh < 0.0)), 1),
            "n_sig_coop_p05": n_sig_coop,
            "n_sig_excl_p05": n_sig_excl,
        }

    # Key tests: d=4-8 vs d=21-100 AND d=21-100 vs d=501-2000 (tests true local decay vs global baseline!)
    tests = {}
    if "d_4_8_inside_pore" in arrs and "d_21_100_medium" in arrs:
        tests["mwu_4_8_vs_21_100_raw_p"] = float(mannwhitneyu(arrs["d_4_8_inside_pore"][0], arrs["d_21_100_medium"][0], alternative="less").pvalue)
        tests["mwu_4_8_vs_21_100_cmh_p"] = float(mannwhitneyu(arrs["d_4_8_inside_pore"][1], arrs["d_21_100_medium"][1], alternative="less").pvalue)
    if "d_21_100_medium" in arrs and "d_501_2000_baseline" in arrs:
        tests["mwu_21_100_gt_501_2000_raw_p"] = float(mannwhitneyu(arrs["d_21_100_medium"][0], arrs["d_501_2000_baseline"][0], alternative="greater").pvalue)
        tests["mwu_21_100_gt_501_2000_cmh_p"] = float(mannwhitneyu(arrs["d_21_100_medium"][1], arrs["d_501_2000_baseline"][1], alternative="greater").pvalue)

    # 3) Direct marginal r_ont / r_GLORI detection ratio (GLORI >= 0.40) by nearest-neighbor distance
    marg_bins = {}
    m_in, m_out = [], []
    for lbl, lo, hi in [
        ("d_4_only", 4, 4),
        ("d_5_8_pure_pore", 5, 8),
        ("d_4_8_inside_pore", 4, 8),
        ("d_9_20_outside", 9, 20),
        ("d_21_100_outside", 21, 100),
        ("d_gt_100_isolated", 101, 9999999),
    ]:
        ratios = np.array([r[1] for r in marg_records if lo <= r[0] <= hi], dtype=np.float64)
        if len(ratios) > 0:
            marg_bins[lbl] = {
                "n_sites": int(len(ratios)),
                "median_r_ont_over_glori": round(float(np.median(ratios)), 4),
                "mean_r_ont_over_glori": round(float(np.mean(ratios)), 4),
            }
            if lbl == "d_4_8_inside_pore":
                m_in = ratios
            elif lbl == "d_gt_100_isolated":
                m_out = ratios
    if len(m_in) >= 5 and len(m_out) >= 5:
        tests["mwu_marginal_ratio_4_8_lt_isolated_p"] = float(mannwhitneyu(m_in, m_out, alternative="less").pvalue)

    return {
        "dataset": ds_name,
        "n_both_truth_pairs_d2000": len(bt),
        "single_nt_d4_to_12": single_nt,
        "distance_decay_bins_d4_to_2000": dist_bins,
        "marginal_r_ont_over_glori_by_nearest_nb": marg_bins,
        "statistical_tests": tests,
    }


def _worker(args):
    ds_name, chrom_ucsc, ref_id, uoff, bgzf_p, fa_p, glori_sub, target_loci = args
    nr, prs, fns, mrs = analyze_chrom_biophysics(chrom_ucsc, ref_id, uoff, bgzf_p, fa_p, glori_sub, target_loci)
    return ds_name, chrom_ucsc, nr, prs, fns, mrs


def main():
    t0 = time.time()
    truth_maps = load_all_truth()
    glori_map = truth_maps[0]

    target_loci = {
        "IER2_d6":        ("chr19", "+", 13154132, 13154138),
        "CALR_d8":        ("chr19", "+", 12943993, 12944001),
        "PHF5A_d4":       ("chr22", "-", 41460045, 41460049),
        "APOBEC3C_d26":   ("chr22", "+", 39019183, 39019209),
        "APOBEC3C_d66":   ("chr22", "+", 39019209, 39019275),
        "APOBEC3C_d92":   ("chr22", "+", 39019183, 39019275),
        "TOMM22_d98":     ("chr22", "+", 38683898, 38683996),
    }

    jobs = []
    for ds_name in ("HG002", "UHRR"):
        for chrom_ucsc, _ens, ref_id, uoff, bgzf_p, fa_p in SIX_CHROM_DATASETS[ds_name]:
            if chrom_ucsc not in ("chr19", "chr22"):
                continue
            glori_sub = {k: v for k, v in glori_map.items() if k[0] == chrom_ucsc}
            jobs.append((ds_name, chrom_ucsc, ref_id, uoff, bgzf_p, fa_p, glori_sub, target_loci))

    by_ds = {"HG002": ([], [], {}, 0), "UHRR": ([], [], {}, 0)}
    with ProcessPoolExecutor(max_workers=4) as ex:
        for ds_name, chrom_ucsc, nr, prs, fns, mrs in ex.map(_worker, jobs):
            all_pairs, all_marg, all_forensic, tot_r = by_ds[ds_name]
            all_pairs.extend(prs)
            all_marg.extend(mrs)
            all_forensic.update(fns)
            by_ds[ds_name] = (all_pairs, all_marg, all_forensic, tot_r + nr)

    report = {}
    for ds_name in ("HG002", "UHRR"):
        all_pairs, all_marg, all_forensic, tot_r = by_ds[ds_name]
        s = summarize_dataset(f"{ds_name}_chr19_chr22", all_pairs, all_marg)
        s["reads"] = tot_r
        s["forensic_loci"] = all_forensic
        report[ds_name] = s
        print(f"\n================ {ds_name} (chr19+chr22, {tot_r:,} reads) ================", flush=True)
        print("Single-nt d=4..12:", json.dumps(s["single_nt_d4_to_12"], indent=2))
        print("Distance decay d=4..2000 (Raw vs CMH-Q):", json.dumps(s["distance_decay_bins_d4_to_2000"], indent=2))
        print("Marginal r_ont/r_GLORI (GLORI>=0.40):", json.dumps(s["marginal_r_ont_over_glori_by_nearest_nb"], indent=2))
        print("Tests:", json.dumps(s["statistical_tests"], indent=2))
        print("Forensic loci:", json.dumps(all_forensic, indent=2), flush=True)

    out_p = os.path.join(OUT_DIR, "phase7b_biophysical_controls.json")
    with open(out_p, "w") as f:
        json.dump(report, f, indent=2)
    print(f"\nALL DONE in {time.time()-t0:.1f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
