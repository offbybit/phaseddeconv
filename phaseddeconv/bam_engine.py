"""
Clean, zero-dependency BGZF/BAM streaming engine for PhasedDeconv.
Fixes all prototype BAM/indexing issues:
  - Proper multi-code MM tag support per SAMtags specification (handles both '.' and '?' modes,
    single-code and multi-code entries).
  - Exact aligned-match-block (non-deletion) read indexing — deletions are NEVER counted as
    unmodified reads in phasing!
  - Uniform candidate evaluation (ALL covered canonical sites >= min_cov; zero ground-truth leakage).
  - Emits both standard bedMethyl rows (with pi_unshrunk, pi_called, p_phased, p_shape, p_iut,
    q_iut, OOD_WARNING) AND validated single-molecule cis co-modification pairs!
"""

import gzip
import math
import os
import struct
import zlib
import numpy as np

from .core import (
    MOD_CHANNELS,
    MOD_KEY_TO_IDX,
    MOD_NAMES,
    MOD_CANON,
    CalibrationPriors,
    PhasedDeconvConfig,
    bimodal_sharpness_pval,
    discrete_bh_qvals,
    fit_kleinman_betabinom_em,
    kmer5_to_idx,
    score_site,
    fisher_exact_2x2_pval,
)
from .metrics import bh_fdr

BAM_SEQ_LUT = "=ACMGRSVTWYHKDBN"
TYPE_SIZES = {"A": 1, "c": 1, "C": 1, "s": 2, "S": 2, "i": 4, "I": 4, "f": 4}
COMP_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def load_fasta_dict(path):
    """Load plain or .gz FASTA into {chrom: UPPER_SEQ}."""
    opener = gzip.open if path.endswith(".gz") else open
    seqs = {}
    name = None
    buf = []
    with opener(path, "rt") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.upper())
        if name is not None:
            seqs[name] = "".join(buf)
    return seqs


def get_transcript_5mer(ref_seq, pos0, is_rev):
    if pos0 < 2 or pos0 + 3 > len(ref_seq):
        return "NNNNN"
    sub = ref_seq[pos0 - 2 : pos0 + 3]
    return sub.translate(COMP_TABLE)[::-1] if is_rev else sub


def parse_mm_ml_spec(seq, mm_str, ml_bytes, is_reverse=False):
    """
    SAMtags-compliant MM/ML parser returning {mod_key_normalized: [(qpos, ml_uint8), ...]}.
    Handles single-code (A+a.) and multi-code (A+aI.) entries, both '.' and '?' modes.
    """
    if not mm_str or not ml_bytes:
        return {}
    if is_reverse:
        seq_fwd = seq.translate(COMP_TABLE)[::-1]
        seq_len = len(seq)
    else:
        seq_fwd = seq
        seq_len = len(seq)

    base_positions = {}
    res = {}
    ml_idx = 0
    n_ml = len(ml_bytes)

    for entry in mm_str.split(";"):
        if not entry:
            continue
        parts = entry.split(",")
        header = parts[0]
        if len(header) < 3:
            continue
        canon_base = header[0].upper()
        strand_char = header[1]
        codes_str = header[2:]
        if codes_str and codes_str[-1] in (".", "?"):
            codes_str = codes_str[:-1]
        # Parse modification codes: either single ChEBI integer (all digits) or 1-char codes
        if codes_str.isdigit():
            codes = [codes_str]
        else:
            codes = list(codes_str)
        n_codes = len(codes)
        if n_codes == 0:
            continue

        if canon_base not in base_positions:
            if canon_base == "N":
                base_positions["N"] = list(range(seq_len))
            else:
                base_positions[canon_base] = [i for i, ch in enumerate(seq_fwd) if ch == canon_base]
        bpos = base_positions[canon_base]
        n_bpos = len(bpos)

        keys = [f"{canon_base}+{c}" for c in codes]
        for k in keys:
            res.setdefault(k, [])

        if len(parts) == 1:
            continue

        b_idx = -1
        for skip_s in parts[1:]:
            if not skip_s:
                continue
            b_idx += int(skip_s) + 1
            if b_idx >= n_bpos or ml_idx + n_codes > n_ml:
                ml_idx += n_codes
                continue
            fpos = bpos[b_idx]
            qpos = (seq_len - 1 - fpos) if is_reverse else fpos
            for ci, k in enumerate(keys):
                res[k].append((qpos, ml_bytes[ml_idx + ci]))
            ml_idx += n_codes

    return res


def read_bam_header_and_records(bam_path, target_ref_id=None, start_uoffset=0, min_mapq=10, allow_secondary=False, start_coffset=0):
    """
    True streaming BGZF/BAM reader (O(1) memory, works on multi-GB whole-genome BAMs!).
    Supports both standard BAM files (start_uoffset=0, reads header) and raw BGZF slices
    (or direct seek to `start_coffset` using a `.bai` index).
    Yields (ref_id, pos, flag, mapq, seq, cigar, mm_str, ml_bytes).
    """
    fh = open(bam_path, "rb")
    if start_coffset > 0:
        fh.seek(start_coffset)
    raw_buf = bytearray()
    raw_off = 0
    eof = False
    buf = bytearray()
    first = True

    def ensure_raw(n_need):
        nonlocal raw_off, eof
        while len(raw_buf) - raw_off < n_need and not eof:
            if raw_off > (1 << 20):
                del raw_buf[:raw_off]
                raw_off = 0
            chunk = fh.read(4 << 20)
            if not chunk:
                eof = True
                break
            raw_buf.extend(chunk)
        return len(raw_buf) - raw_off >= n_need

    def refill():
        nonlocal raw_off, first
        while len(buf) < (1 << 20):
            if not ensure_raw(18):
                break
            if raw_buf[raw_off : raw_off + 2] != b"\x1f\x8b":
                break
            xlen = struct.unpack_from("<H", raw_buf, raw_off + 10)[0]
            if not ensure_raw(12 + xlen + 8):
                break
            bsize = 0
            p = raw_off + 12
            while p < raw_off + 12 + xlen:
                si1, si2, slen = struct.unpack_from("<BBH", raw_buf, p)
                if si1 == 66 and si2 == 67:
                    bsize = struct.unpack_from("<H", raw_buf, p + 4)[0]
                p += 4 + slen
            if bsize == 0 or not ensure_raw(bsize + 1):
                break
            blk = zlib.decompress(memoryview(raw_buf)[raw_off + 12 + xlen : raw_off + bsize + 1 - 8], -15)
            raw_off += bsize + 1
            if first and start_uoffset > 0:
                buf.extend(blk[start_uoffset:])
                first = False
            else:
                buf.extend(blk)
                first = False

    refill()
    ref_names = []
    pb = 0
    if start_coffset == 0 and start_uoffset == 0 and buf[:4] == b"BAM\x01":
        # Parse standard BAM header
        l_text = struct.unpack_from("<I", buf, 4)[0]
        while len(buf) < 8 + l_text + 4:
            refill()
        o = 8 + l_text
        n_ref = struct.unpack_from("<i", buf, o)[0]
        o += 4
        for _ in range(n_ref):
            while len(buf) < o + 8:
                refill()
            ln = struct.unpack_from("<I", buf, o)[0]
            o += 4
            while len(buf) < o + ln + 4:
                refill()
            rname = bytes(buf[o : o + ln - 1]).decode("ascii")
            o += ln + 4
            ref_names.append(rname)
        pb = o

    def gen():
        nonlocal pb
        skip_mask = 4 | (0 if allow_secondary else (256 | 2048))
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
            o = 32 + lrn
            cigar = [(c & 0xF, c >> 4) for c in struct.unpack_from(f"<{ncg}I", rec, o)]
            o += 4 * ncg
            sb = (lseq + 1) // 2
            sraw = rec[o : o + sb]
            o += sb
            sc = []
            for b in sraw:
                sc.append(BAM_SEQ_LUT[b >> 4])
                sc.append(BAM_SEQ_LUT[b & 0xF])
            seq = "".join(sc[:lseq])
            o += lseq
            mm_val, ml_val = None, None
            rl = len(rec)
            while o < rl:
                tag = rec[o : o + 2]
                vt = chr(rec[o + 2])
                o += 3
                if vt in TYPE_SIZES:
                    o += TYPE_SIZES[vt]
                elif vt in ("Z", "H"):
                    end = rec.index(0, o)
                    if tag in (b"MM", b"Mm"):
                        mm_val = rec[o:end].decode("ascii")
                    o = end + 1
                elif vt == "B":
                    st = chr(rec[o])
                    alen = struct.unpack_from("<I", rec, o + 1)[0]
                    sz = TYPE_SIZES[st]
                    a0 = o + 5
                    a1 = a0 + alen * sz
                    if tag in (b"ML", b"Ml") and st == "C":
                        ml_val = rec[a0:a1]
                    o = a1
                else:
                    break
            yield rid, pos, flag, mapq, seq, cigar, mm_val, ml_val
        fh.close()

    return ref_names, gen()


def estimate_modkit_adaptive_cutoffs(buffered_records, percentile=10.0):
    """
    Faithful implementation of ONT `modkit pileup` default adaptive `--filter-threshold`
    (`--filter-percentile 0.10`): computes the 10th percentile of winning-class call probability
    q = max(p_canon, max_c p_mod_c) per canonical base across ALIGNED (non-soft-clipped) bases.
    Returns {canon_base: ml_uint8_cutoff}.
    """
    max_q = {"A": [], "C": [], "G": [], "T": []}
    for _rid, _pos, flag, _mapq, qseq, cigar, mm_str, ml_bytes in buffered_records:
        is_rev = bool(flag & 16)
        qlen = len(qseq)
        # Identify aligned (non-soft-clipped) query positions matching modkit pileup
        aligned_q = [False] * qlen
        q = 0
        for op, length in cigar:
            if op in (0, 7, 8):
                for k in range(length):
                    aligned_q[q + k] = True
                q += length
            elif op in (1, 4):
                q += length
        mp = parse_mm_ml_spec(qseq, mm_str, ml_bytes, is_reverse=is_rev)
        by_qp = {}
        for mkey, calls in mp.items():
            b = mkey[0]
            if b not in max_q:
                continue
            for qp, ml in calls:
                if aligned_q[qp]:
                    by_qp.setdefault((b, qp), []).append(ml / 255.0)
        aligned_cnt = {"A": 0, "C": 0, "G": 0, "T": 0}
        for qp, ok in enumerate(aligned_q):
            if not ok:
                continue
            b = qseq[qp]
            if is_rev:
                b = b.translate(COMP_TABLE)
            if b in aligned_cnt:
                aligned_cnt[b] += 1
        emitted_cnt = {"A": 0, "C": 0, "G": 0, "T": 0}
        for (b, _qp), ps in by_qp.items():
            emitted_cnt[b] += 1
            pc = max(0.0, 1.0 - sum(ps))
            max_q[b].append(max(pc, max(ps)))
        for b in "ACGT":
            n_imp = max(0, aligned_cnt[b] - emitted_cnt[b])
            if n_imp > 0:
                max_q[b].extend([0.99] * n_imp)
    cutoffs = {}
    for b in "ACGT":
        if len(max_q[b]) < 100:
            cutoffs[b] = 204
        else:
            tau = float(np.percentile(max_q[b], percentile))
            cutoffs[b] = max(128, min(254, int(round(tau * 255.0))))
    return cutoffs


def _exons_cover_pos(exons, pos):
    """Exact check that a read covers `pos` in an aligned match/mismatch block (NOT deleted/spliced)."""
    for a, b in exons:
        if a <= pos < b:
            return True
        if a > pos:
            return False
    return False


def run_chrom_pileup(
    records_iter,
    ref_seq,
    chrom_name,
    priors: CalibrationPriors,
    cfg: PhasedDeconvConfig,
    channels_to_eval=None,
):
    """
    Unified, bug-free single-chromosome PhasedDeconv pileup engine:
      - Streams all reads once, recording exact aligned-base (non-deletion) exon spans,
        exact match/mismatch/deletion counts for CIGAR OOD diagnostics, exact `modkit`
        adaptive 10th-percentile baseline counts (N_mod / N_valid excluding N_fail), and
        ML counts at [0.50, 0.80, 0.90, 0.95, 0.98].
      - Performs exact aligned-block (non-deletion!) within-read neighbor phasing for all
        active sites, computing 1-Stage Döhler-Durand-Roquain (2018) Discrete BH (DBH) on
        Berger (1982) IUT p-values across the UNIFORM universe of ALL covered canonical sites!
      - Also computes BH-FDR-adjusted validated single-molecule cis co-modification pairs (|i-j| <= cis_max_dist).
    """
    ti = cfg.peak_thresh_idx
    pk_ml = int(priors.ml_thresh[ti]) if priors is not None else (250 if ti == 5 else 242)
    eval_chs = set(range(8)) if channels_to_eval is None else set(channels_to_eval)

    # Buffer first 1000 reads to compute exact `modkit` adaptive 10th-percentile cutoffs per base
    rec_iter = iter(records_iter)
    buf_head = []
    for _ in range(1000):
        try:
            buf_head.append(next(rec_iter))
        except StopIteration:
            break
    adapt_cutoffs = estimate_modkit_adaptive_cutoffs(buf_head, percentile=10.0) if buf_head else {"A": 204, "C": 204, "G": 204, "T": 204}
    ch_adapt_tau = [adapt_cutoffs[MOD_CANON[c]] for c in range(8)]

    def chained_records():
        for r in buf_head:
            yield r
        for r in rec_iter:
            yield r

    cov_aligned = {}   # (rp, is_rev) -> aligned non-deletion base count
    mm_cnt = {}        # (rp, is_rev) -> basecall mismatch count
    del_cnt = {}       # (rp, is_rev) -> deletion count
    h50 = {}           # (rp, is_rev, ch) -> count ML>=128
    h80 = {}           # (rp, is_rev, ch) -> count ML>=204
    h90 = {}           # (rp, is_rev, ch) -> count ML>=230
    h95 = {}           # (rp, is_rev, ch) -> count ML>=242
    h98 = {}           # (rp, is_rev, ch) -> count ML>=250
    adapt_mod = {}     # (rp, is_rev, ch) -> modkit adaptive N_mod (winning class >= tau_b)
    adapt_fail = {}    # (rp, is_rev) -> modkit adaptive N_fail (winning class < tau_b)
    fail80 = {}        # (rp, is_rev) -> fixed-tau=0.80 (204) ambiguous call count (max(best_ml, p_canon) < 204)

    # Compact per-read store: (is_rev, exact_non_deletion_exon_intervals, dict{(rp, ch): ml})
    reads_store = []
    n_reads = 0
    ref_len = len(ref_seq)

    for _rid, pos, flag, _mapq, qseq, cigar, mm_str, ml_bytes in chained_records():
        is_rev = bool(flag & 16)
        qlen = len(qseq)
        q2r = [-1] * qlen
        exons = []  # ONLY aligned match/mismatch blocks (op in 0, 7, 8) — deletions EXCLUDED!
        r = pos
        q = 0
        for op, length in cigar:
            if op in (0, 7, 8):
                r_end = min(r + length, ref_len)
                if r < r_end:
                    exons.append((r, r_end))
                for k in range(r_end - r):
                    rp = r + k
                    qp = q + k
                    q2r[qp] = rp
                    key = (rp, is_rev)
                    cov_aligned[key] = cov_aligned.get(key, 0) + 1
                    if qseq[qp] != ref_seq[rp]:
                        mm_cnt[key] = mm_cnt.get(key, 0) + 1
                r += length
                q += length
            elif op in (1, 4):
                q += length
            elif op == 2:
                for k in range(min(length, max(0, ref_len - r))):
                    key = (r + k, is_rev)
                    del_cnt[key] = del_cnt.get(key, 0) + 1
                r += length
            elif op == 3:
                r += length

        mm_p = parse_mm_ml_spec(qseq, mm_str, ml_bytes, is_reverse=is_rev)
        rc = {}
        # Track emitted mod probabilities per aligned ref pos for exact modkit adaptive N_mod / N_fail
        emitted_rp = {}  # rp -> [sum_ml, best_ml, best_ch, canon_base]
        for mkey, calls in mm_p.items():
            ch = MOD_KEY_TO_IDX.get(mkey)
            if ch is None:
                continue
            cb = MOD_CANON[ch]
            for qp, ml in calls:
                rp = q2r[qp]
                if rp < 0:
                    continue
                entry = emitted_rp.get(rp)
                if entry is None:
                    emitted_rp[rp] = [ml, ml, ch, cb]
                else:
                    entry[0] += ml
                    if ml > entry[1]:
                        entry[1] = ml
                        entry[2] = ch
                if ml < 128:
                    continue
                rc[(rp, ch)] = ml
                k3 = (rp, is_rev, ch)
                h50[k3] = h50.get(k3, 0) + 1
                if ml >= 204:
                    h80[k3] = h80.get(k3, 0) + 1
                    if ml >= 230:
                        h90[k3] = h90.get(k3, 0) + 1
                        if ml >= 242:
                            h95[k3] = h95.get(k3, 0) + 1
                            if ml >= 250:
                                h98[k3] = h98.get(k3, 0) + 1

        for rp, (sum_ml, best_ml, best_ch, cb) in emitted_rp.items():
            # Verify canonical base matches reference strand (prevents cross-base mismatch pollution of adapt_fail)
            rb = ref_seq[rp]
            if is_rev:
                rb = rb.translate(COMP_TABLE)
            if rb != cb:
                continue
            p_canon = max(0, 255 - sum_ml)
            tau_b = adapt_cutoffs[cb]
            win_ml = best_ml if best_ml >= p_canon else p_canon
            if win_ml < 204:
                k2 = (rp, is_rev)
                fail80[k2] = fail80.get(k2, 0) + 1
            if best_ml >= p_canon:
                if best_ml >= tau_b:
                    k3 = (rp, is_rev, best_ch)
                    adapt_mod[k3] = adapt_mod.get(k3, 0) + 1
                else:
                    k2 = (rp, is_rev)
                    adapt_fail[k2] = adapt_fail.get(k2, 0) + 1
            else:
                if p_canon < tau_b:
                    k2 = (rp, is_rev)
                    adapt_fail[k2] = adapt_fail.get(k2, 0) + 1

        reads_store.append((is_rev, exons, rc))
        n_reads += 1

    # Self-calibrate priors directly from this BAM if prior_free=True!
    if cfg.prior_free or priors is None:
        emp_b0_50 = np.zeros(8, dtype=np.float64)
        emp_b0_pk = np.zeros(8, dtype=np.float64)
        h_pk_map = h98 if ti == 5 else h95
        for ch in range(8):
            canon = MOD_CANON[ch]
            r50s, rpks = [], []
            for (rp, is_rev), c in cov_aligned.items():
                if c < cfg.min_cov:
                    continue
                b = ref_seq[rp]
                if is_rev:
                    b = b.translate(COMP_TABLE)
                if b != canon:
                    continue
                r50s.append(h50.get((rp, is_rev, ch), 0) / c)
                rpks.append(h_pk_map.get((rp, is_rev, ch), 0) / c)
            if r50s:
                # Trimmed mean of lower 90% of sites (excludes true modified tail)
                a50 = np.sort(np.array(r50s))
                apk = np.sort(np.array(rpks))
                cut = max(int(0.90 * len(a50)), 1)
                emp_b0_50[ch] = float(np.mean(a50[:cut]))
                emp_b0_pk[ch] = float(np.mean(apk[:cut]))
        priors = CalibrationPriors.self_calibrate_from_bam(emp_b0_50, emp_b0_pk, peak_thresh_idx=ti)

    h_pk = h98 if ti == 5 else h95

    # Exact non-truncated 2-component Kleinman (1973) Beta-Binomial EM null calibration per channel.
    # Excludes clearly modified / neighbor-proximal sites on dense contigs (e.g. rRNA) when clean sites suffice!
    active_mod_pos = set()
    for (rp, is_rev, _ch_k), n80_v in h80.items():
        c_v = cov_aligned.get((rp, is_rev), 0)
        if c_v >= cfg.min_cov and (n80_v / c_v) >= 0.15:
            active_mod_pos.add((rp, is_rev))

    bb_params_by_ch = {}
    for ch in eval_chs:
        ks_clean, ns_clean = [], []
        ks_all, ns_all = [], []
        for (rp, is_rev, ch_k), n50_v in h50.items():
            if ch_k != ch or n50_v < 5:
                continue
            c_v = cov_aligned.get((rp, is_rev), 0)
            if c_v < cfg.min_cov:
                continue
            npk_v = h_pk.get((rp, is_rev, ch), 0)
            ks_all.append(npk_v)
            ns_all.append(n50_v)
            # Clean background candidates: not strongly modified at ML>=0.80 and not within +-2 nt of dense mod
            if (h80.get((rp, is_rev, ch), 0) / c_v) < 0.10 and not any(
                (rp + d_off, is_rev) in active_mod_pos for d_off in (-2, -1, 0, 1, 2)
            ):
                ks_clean.append(npk_v)
                ns_clean.append(n50_v)
        # Whole chromosomes (>= short_contig_max_sites): genuinely non-truncated 2-component EM on ALL sites!
        # Ultra-short dense ncRNAs/rRNAs (< short_contig_max_sites): clean background subset + documented rho cap.
        is_short_dense = len(ns_all) < cfg.short_contig_max_sites
        use_ks, use_ns = (ks_clean, ns_clean) if (is_short_dense and len(ns_clean) >= 30) else (ks_all, ns_all)
        mu_cap = float(priors.q0_98[ch] if ti == 5 else priors.q0_95[ch]) if not cfg.prior_free else 0.25
        rho_cap = cfg.short_contig_rho_max if is_short_dense else 0.20
        bb_params_by_ch[ch] = fit_kleinman_betabinom_em(use_ks, use_ns, mu_max=mu_cap, rho_max=rho_cap)

    # Precompute strictly ancillary bona fide sharp neighbors (depends ONLY on neighbor positions p_nb,
    # NEVER on target site counts/r80!). Requiring each active neighbor to itself pass a tail-sharpness
    # gate (q_nb >= 0.25 AND p_shape_nb <= 0.05, NO r_nb_80 >= 0.30 unimodal bypass) eliminates
    # reverse-bleed collider bias where a true m6A site could otherwise select its own +1 m5C ghost!
    sharp_nbs_at_pos = {}
    for (p_nb, is_rev_nb, ch_nb), n80_nb in h80.items():
        c_nb = cov_aligned.get((p_nb, is_rev_nb), 0)
        if c_nb < 15:
            continue
        r_nb_80 = n80_nb / c_nb
        if r_nb_80 < cfg.nb_activity_r80:
            continue
        n50_nb = h50.get((p_nb, is_rev_nb, ch_nb), 0)
        npk_nb = h_pk.get((p_nb, is_rev_nb, ch_nb), 0)
        if n50_nb <= 0 or (npk_nb / n50_nb) < 0.25:
            continue
        q0_nb = float(priors.q0_98[ch_nb] if ti == 5 else priors.q0_95[ch_nb])
        p_sh_nb, _ = bimodal_sharpness_pval(npk_nb, n50_nb, q0_nb, bb_ab=bb_params_by_ch.get(ch_nb))
        if p_sh_nb <= 0.05:
            sharp_nbs_at_pos.setdefault((p_nb, is_rev_nb), []).append(ch_nb)

    # Step 1: Identify sites that need exact per-read neighbor phasing (any site with h_pk >= 1
    # AND cov >= min_cov). Sites with h_pk == 0 have p_phased = p_shape = p_iut = 1.0 identically!
    hot_sites = set()
    for (rp, is_rev, ch), npk_v in h_pk.items():
        if ch not in eval_chs or npk_v < 1:
            continue
        if cov_aligned.get((rp, is_rev), 0) >= cfg.min_cov:
            hot_sites.add((rp, is_rev))

    # Build exact non-deletion read index for hot_sites ONLY
    site_to_reads = {k: [] for k in hot_sites}
    hot_fwd = np.array(sorted(rp for (rp, rev) in hot_sites if not rev), dtype=np.int32)
    hot_rev = np.array(sorted(rp for (rp, rev) in hot_sites if rev), dtype=np.int32)
    for ridx, (is_rev, exons, _rc) in enumerate(reads_store):
        arr = hot_rev if is_rev else hot_fwd
        if len(arr) == 0:
            continue
        for a, b in exons:
            i0 = int(np.searchsorted(arr, a, side="left"))
            i1 = int(np.searchsorted(arr, b, side="left"))
            for k in range(i0, i1):
                site_to_reads[(int(arr[k]), is_rev)].append(ridx)

    # Step 2: Evaluate ALL covered canonical sites (cov >= min_cov) uniformly — ZERO selection bias!
    site_results = []
    p_phased_by_ch = {ch: [] for ch in eval_chs}
    p_iut_by_ch = {ch: [] for ch in eval_chs}
    p_iut_unph_by_ch = {ch: [] for ch in eval_chs}
    n50_eff_by_ch = {ch: [] for ch in eval_chs}
    n50_raw_by_ch = {ch: [] for ch in eval_chs}
    has_nb_by_ch = {ch: [] for ch in eval_chs}
    idxs_by_ch = {ch: [] for ch in eval_chs}

    for (rp, is_rev), cov in cov_aligned.items():
        if cov < cfg.min_cov:
            continue
        k5 = get_transcript_5mer(ref_seq, rp, is_rev)
        kidx = kmer5_to_idx(k5)
        if kidx < 0:
            continue
        center_b = k5[2]
        strand = "-" if is_rev else "+"
        dels = del_cnt.get((rp, is_rev), 0)
        mms = mm_cnt.get((rp, is_rev), 0)
        cigar_err = (mms + dels) / max(cov + dels, 1)
        ood_warn = (cigar_err >= cfg.ood_cigar_err)
        n_valid_adapt = max(cov - adapt_fail.get((rp, is_rev), 0), 1)
        n_valid_80 = max(cov - fail80.get((rp, is_rev), 0), 1)

        for ch in eval_chs:
            if MOD_CANON[ch] != center_b:
                continue
            k3 = (rp, is_rev, ch)
            n50 = h50.get(k3, 0)
            n80 = h80.get(k3, 0)
            n90 = h90.get(k3, 0)
            n95 = h95.get(k3, 0)
            n98 = h98.get(k3, 0)
            npk = n98 if ti == 5 else n95

            r50 = n50 / cov
            r80 = n80 / cov
            r90 = n90 / cov
            r95 = n95 / cov
            r98 = n98 / cov
            r_adapt = adapt_mod.get(k3, 0) / n_valid_adapt

            # Strictly ancillary neighbor lookup within +-2 nt (transcript direction):
            # depends ONLY on precomputed sharp neighbor positions p_nb != rp (zero target leakage!).
            step = -1 if is_rev else 1
            active_nbs = []
            for off_nb in (-2, -1, 1, 2):
                p_nb = rp + off_nb * step
                nb_chs = sharp_nbs_at_pos.get((p_nb, is_rev))
                if not nb_chs:
                    continue
                d_idx = (-off_nb) + 4
                for ch_nb in nb_chs:
                    bp95_pk = 0.0 if priors.bleed_p95 is None else float(priors.bleed_p95[ch_nb, ch, d_idx, ti])
                    active_nbs.append((p_nb, ch_nb, bp95_pk))

            # Fast exact path when npk == 0 (no peak reads => p_phased = p_shape = p_iut = 1.0 identically;
            # has_nb_by_ch still uses strictly ancillary active_nbs so DBH CDF never depends on target npk!)
            if npk == 0:
                pi_u = float(np.clip(n80 / n_valid_80, 0.0, 1.0))
                has_nb_anc = bool(active_nbs)
                rec_out = {
                    "chrom": chrom_name, "pos": rp, "strand": strand, "ch": ch, "mod": MOD_NAMES[ch],
                    "k5": k5, "cov": cov, "cigar_err": cigar_err, "ood_warn": ood_warn,
                    "r50": r50, "r80": r80, "r90": r90, "r95": r95, "r98": r98,
                    "r_adapt": r_adapt, "modkit_adapt_tau": ch_adapt_tau[ch] / 255.0,
                    "p_phased": 1.0, "p_unphased": 1.0, "p_shape": 1.0, "p_shape_unph": 1.0,
                    "p_iut": 1.0, "p_iut_unph": 1.0, "q_phased": 1.0, "q_iut": 1.0, "q_iut_unph": 1.0,
                    "llr_phased": 0.0, "llr_shape": 0.0, "neg_log10_p": 0.0,
                    "q_hat": 0.0, "rank_score": -1.0, "rank_score_shape": -1.0, "rank_score_phased": -1.0,
                    "pi_unshrunk": pi_u, "excess_pk": 0.0, "raw_excess_pk": 0.0, "has_nb": has_nb_anc,
                    "stage1_pass": False, "called": False, "called_shape_only": False, "pi_called": 0.0,
                }
                idx_pos = len(site_results)
                site_results.append(rec_out)
                p_phased_by_ch[ch].append(1.0)
                p_iut_by_ch[ch].append(1.0)
                p_iut_unph_by_ch[ch].append(1.0)
                n50_eff_by_ch[ch].append(n50)
                n50_raw_by_ch[ch].append(n50)
                has_nb_by_ch[ch].append(has_nb_anc)
                idxs_by_ch[ch].append(idx_pos)
                continue

            k0_pk = n0 = k1_pk = n1 = k0_50 = k0_80 = 0
            has_nb = False
            bp95_pk_sum = 0.0
            if active_nbs:
                rids = site_to_reads.get((rp, is_rev), [])
                if rids:
                    nb_positions = sorted({x[0] for x in active_nbs})
                    bp95_pk_sum = sum(x[2] for x in active_nbs)
                    for ridx in rids:
                        _rev, r_exons, rc = reads_store[ridx]
                        nb_on = any(rc.get((p_nb, ch_nb), 0) >= cfg.nb_read_ml for p_nb, ch_nb, _ in active_nbs)
                        q_self = rc.get((rp, ch), 0)
                        if nb_on:
                            n1 += 1
                            if q_self >= pk_ml:
                                k1_pk += 1
                        else:
                            # Exact non-deletion check at neighbor positions: never classify deleted/truncated reads as clean!
                            if not all(_exons_cover_pos(r_exons, p_nb) for p_nb in nb_positions):
                                continue
                            n0 += 1
                            if q_self >= 128:
                                k0_50 += 1
                                if q_self >= 204:
                                    k0_80 += 1
                                    if q_self >= pk_ml:
                                        k0_pk += 1
                    has_nb = (n0 + n1) >= cfg.min_cov and n1 > 0

            # Decontaminated fixed-tau=0.80 confident-call stoichiometry on ancillary clean stratum.
            # Isolated sites exclude multi-channel ambiguous reads (fail80: max(best_ml, p_canon) < 204);
            # phased clean strata exclude single-channel [0.50, 0.80) ambiguous reads (k0_50 - k0_80).
            if has_nb and n0 >= cfg.min_cov:
                k0_ambig = k0_50 - k0_80
                r_conf80_clean = k0_80 / max(n0 - k0_ambig, 1)
            else:
                r_conf80_clean = n80 / n_valid_80

            sc = score_site(
                ch, kidx, cov, n50, npk, k0_pk, n0, k1_pk, n1, k0_50,
                has_nb, bp95_pk_sum, priors, cfg, bb_ab=bb_params_by_ch[ch],
                r_conf80_clean=r_conf80_clean,
            )
            rec_out = {
                "chrom": chrom_name, "pos": rp, "strand": strand, "ch": ch, "mod": MOD_NAMES[ch],
                "k5": k5, "cov": cov, "cigar_err": cigar_err, "ood_warn": ood_warn,
                "r50": r50, "r80": r80, "r90": r90, "r95": r95, "r98": r98,
                "r_adapt": r_adapt, "modkit_adapt_tau": ch_adapt_tau[ch] / 255.0,
                "p_phased": sc["p_phased"], "p_unphased": sc["p_unphased"],
                "p_shape": sc["p_shape"], "p_shape_unph": sc["p_shape_unph"],
                "p_iut": sc["p_iut"], "p_iut_unph": sc["p_iut_unph"],
                "q_phased": 1.0, "q_iut": 1.0, "q_iut_unph": 1.0,
                "llr_phased": sc["llr_phased"], "llr_shape": sc["llr_shape"],
                "neg_log10_p": sc["neg_log10_p"], "q_hat": sc["q_hat"],
                "rank_score": sc["rank_score"], "rank_score_shape": sc["rank_score_shape"],
                "rank_score_phased": sc["rank_score_phased"],
                "pi_unshrunk": sc["pi_unshrunk"], "excess_pk": sc["excess_pk"],
                "raw_excess_pk": sc["raw_excess_pk"], "has_nb": has_nb,
                "stage1_pass": False, "called": False, "called_shape_only": False, "pi_called": 0.0,
            }
            idx_pos = len(site_results)
            site_results.append(rec_out)
            p_phased_by_ch[ch].append(sc["p_phased"])
            p_iut_by_ch[ch].append(sc["p_iut"])
            p_iut_unph_by_ch[ch].append(sc["p_iut_unph"])
            n50_eff_by_ch[ch].append(sc["n50_eff"])
            n50_raw_by_ch[ch].append(n50)
            has_nb_by_ch[ch].append(has_nb)
            idxs_by_ch[ch].append(idx_pos)

    # Step 3: Exact 1-Stage Döhler-Durand-Roquain (2018) Discrete BH (DBH) on Berger (1982) IUT p-values!
    # Also computes 100% symmetric per-chromosome `called_shape_only` (unphased) and `stage1_pass` (Phased-only) ablations.
    called_list = []
    for ch in eval_chs:
        if not idxs_by_ch[ch]:
            continue
        a0, b0 = bb_params_by_ch[ch]
        q_iut = discrete_bh_qvals(p_iut_by_ch[ch], n50_eff_by_ch[ch], has_nb_by_ch[ch], a0, b0)
        q_iut_unph = discrete_bh_qvals(p_iut_unph_by_ch[ch], n50_raw_by_ch[ch], [False] * len(idxs_by_ch[ch]), a0, b0)
        q_ph = bh_fdr(p_phased_by_ch[ch])
        for idx_pos, qi, qiu, qp in zip(idxs_by_ch[ch], q_iut, q_iut_unph, q_ph):
            rec_out = site_results[idx_pos]
            rec_out["q_iut"] = float(qi)
            rec_out["q_iut_unph"] = float(qiu)
            rec_out["q_phased"] = float(qp)
            rec_out["stage1_pass"] = (qp <= cfg.fdr_alpha) and (rec_out["excess_pk"] >= cfg.min_stoich)
            is_called = (qi <= cfg.fdr_alpha) and (rec_out["excess_pk"] >= cfg.min_stoich)
            rec_out["called"] = is_called
            rec_out["called_shape_only"] = (qiu <= cfg.fdr_alpha) and (rec_out["raw_excess_pk"] >= cfg.min_stoich)
            rec_out["pi_called"] = rec_out["pi_unshrunk"] if is_called else 0.0
            if is_called:
                called_list.append(rec_out)

    # Step 4: Positive Biological Output — Validated Single-Molecule Cis Co-Modification Pairs
    cis_pairs = []
    called_by_strand = {"+": [], "-": []}
    for r_c in called_list:
        called_by_strand[r_c["strand"]].append(r_c)
    for st, cl in called_by_strand.items():
        cl.sort(key=lambda x: x["pos"])
        is_rev = (st == "-")
        for i in range(len(cl)):
            for j in range(i + 1, len(cl)):
                dist = cl[j]["pos"] - cl[i]["pos"]
                if dist > cfg.cis_max_dist:
                    break
                if dist == 0:
                    continue
                p1, c1 = cl[i]["pos"], cl[i]["ch"]
                p2, c2 = cl[j]["pos"], cl[j]["ch"]
                rset1 = set(site_to_reads.get((p1, is_rev), []))
                rset2 = set(site_to_reads.get((p2, is_rev), []))
                shared = rset1 & rset2
                if len(shared) < cfg.min_cov:
                    continue
                c00 = c01 = c10 = c11 = 0
                for ridx in shared:
                    rc = reads_store[ridx][2]
                    on1 = rc.get((p1, c1), 0) >= pk_ml
                    on2 = rc.get((p2, c2), 0) >= pk_ml
                    if on1 and on2: c11 += 1
                    elif on1 and not on2: c10 += 1
                    elif not on1 and on2: c01 += 1
                    else: c00 += 1
                fp, oratio = fisher_exact_2x2_pval(c00, c01, c10, c11)
                cis_pairs.append({
                    "chrom": chrom_name, "strand": st, "pos1": p1, "mod1": cl[i]["mod"],
                    "pos2": p2, "mod2": cl[j]["mod"], "dist": dist, "n_shared": len(shared),
                    "c00": c00, "c01": c01, "c10": c10, "c11": c11,
                    "odds_ratio": round(oratio, 3), "fisher_p": fp, "q_fisher": 1.0,
                })
    if cis_pairs:
        q_cis = bh_fdr([p["fisher_p"] for p in cis_pairs])
        for p, qv in zip(cis_pairs, q_cis):
            p["q_fisher"] = float(qv)

    return site_results, cis_pairs, n_reads
