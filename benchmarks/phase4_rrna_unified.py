#!/usr/bin/env python3
"""
Phase-4 Hardened Unified rRNA & mt-rRNA Benchmark:
Runs the EXACT SAME frozen `phaseddeconv.bam_engine.run_chrom_pileup` and `PhasedDeconvConfig`
(ZERO rRNA-specific parameter changes!) on:
  1. Human Cytoplasmic 18S & 28S rRNA (HG002, MODOMICS truth, 217 modeled sites + 14 OOD sites)
     — BOTH synthetic-priors AND prior-free modes!
  2. Human Mitochondrial 12S & 16S mt-rRNA (HG002 chrM, 5 modeled + 5 OOD + 2,503 unmodified bases)
     — BOTH synthetic-priors AND prior-free modes!
"""

import difflib
import gzip
import json
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from phaseddeconv.core import CalibrationPriors, PhasedDeconvConfig, MOD_NAMES, MOD_CANON
from phaseddeconv.bam_engine import load_fasta_dict, read_bam_header_and_records, run_chrom_pileup
from phaseddeconv.metrics import auroc_and_auprc, bh_fdr

RRNA_DIR = os.path.join(HERE, "data", "rrna")
OUT_DIR = os.path.join(HERE, "results")

CHAR_TO_DNA = {
    "A": "A", "C": "C", "G": "G", "U": "T",
    "#": "G", "7": "G", "B": "C", "J": "T", "M": "C", "P": "T",
    "ʍ": "A", "α": "T", "ζ": "A", "Ж": "A", "?": "C", "Z": "T", "δ": "T", "Ѣ": "A",
}
MOD_CHAR_INFO = {
    "Ж": ("m6A", 0),
    "ʍ": ("2OmeA", 2),
    "?": ("m5C", 3),
    "B": ("2OmeC", 4),
    "#": ("2OmeG", 5),
    "P": ("pseU", 6),
    "J": ("2OmeU", 7),
    "α": ("m1acp3Y", None),
    "7": ("m7G", None),
    "M": ("ac4C", None),
    "ζ": ("m6,2A", None),
    "Ѣ": ("m1A", None),
    "δ": ("m3U", None),
    "Z": ("Ym", None),
}

MT_REGIONS = [(647, 1601, "12S_MT-RNR1"), (1670, 3229, "16S_MT-RNR2")]
MT_TRUTH = {
    1075: ("m5U",   None, "12S_m5U429(OOD)"),
    1485: ("m4C",   None, "12S_m4C839(OOD)"),
    1487: ("m5C",   3,    "12S_m5C841(MODELED)"),
    1582: ("m6,2A", None, "12S_m62A936(OOD)"),
    1583: ("m6,2A", None, "12S_m62A937(OOD)"),
    2616: ("m1A",   None, "16S_m1A947(OOD)"),
    2814: ("2OmeG", 5,    "16S_Gm1145(MODELED)"),
    3038: ("2OmeU", 7,    "16S_Um1369(MODELED_DIMER)"),
    3039: ("2OmeG", 5,    "16S_Gm1370(MODELED_DIMER)"),
    3066: ("pseU",  6,    "16S_pseU1397(MODELED)"),
}


def load_fa_single(path):
    return "".join(l.strip().upper() for l in gzip.open(path, "rt") if not l.startswith(">"))


def build_contig_to_rrna_map(contig_seq, start_pos, rrna_dna):
    sub = contig_seq[start_pos : min(len(contig_seq), start_pos + len(rrna_dna) + 80)]
    if len(sub) >= len(rrna_dna) and sum(1 for a, b in zip(rrna_dna, sub[: len(rrna_dna)]) if a != b) <= 20:
        return {start_pos + i: i for i in range(len(rrna_dna))}
    sm = difflib.SequenceMatcher(None, sub, rrna_dna, autojunk=False)
    mp = {}
    for a, b, sz in sm.get_matching_blocks():
        for k in range(sz):
            mp[start_pos + a + k] = b + k
    return mp


def lift_record_to_rrna(rec, cmap):
    """Project a contig primary '+' BAM record onto canonical 18S/28S CIGAR without touching qseq/MM/ML."""
    rid, pos, flag, mapq, qseq, cigar, mm_str, ml_bytes = rec
    if flag & 16:
        return None
    qlen = len(qseq)
    pairs = []
    r = pos
    q = 0
    for op, length in cigar:
        if op in (0, 7, 8):
            for k in range(length):
                rp_new = cmap.get(r + k)
                if rp_new is not None:
                    pairs.append((q + k, rp_new))
            r += length
            q += length
        elif op in (1, 4):
            q += length
        elif op in (2, 3):
            r += length
    if len(pairs) < 50:
        return None
    # Ensure monotone increasing rRNA coordinates
    clean = [pairs[0]]
    for qp, rp in pairs[1:]:
        if qp > clean[-1][0] and rp > clean[-1][1]:
            clean.append((qp, rp))
    if len(clean) < 50:
        return None
    new_pos = clean[0][1]
    new_cigar = []
    if clean[0][0] > 0:
        new_cigar.append((4, clean[0][0]))
    run_len = 1
    prev_q, prev_r = clean[0]
    for qp, rp in clean[1:]:
        dq = qp - prev_q
        dr = rp - prev_r
        if dq == 1 and dr == 1:
            run_len += 1
        else:
            new_cigar.append((0, run_len))
            if dq > 1:
                new_cigar.append((1, dq - 1))
            if dr > 1:
                new_cigar.append((2, dr - 1))
            run_len = 1
        prev_q, prev_r = qp, rp
    new_cigar.append((0, run_len))
    rem_q = qlen - 1 - prev_q
    if rem_q > 0:
        new_cigar.append((4, rem_q))
    return (0, new_pos, flag, mapq, qseq, new_cigar, mm_str, ml_bytes)


def eval_cyto_rrna(prior_free=False):
    mod = json.load(open(os.path.join(RRNA_DIR, "modomics_human_rrna.json")))
    gl_fa = load_fa_single(os.path.join(RRNA_DIR, "chrUn_GL000220v1.fa.gz"))
    ki_fa = load_fa_single(os.path.join(RRNA_DIR, "chr22_KI270733v1_random.fa.gz"))
    cfg = PhasedDeconvConfig(prior_free=prior_free)
    priors = None if prior_free else CalibrationPriors.load_synthetic()

    rrnas = {}
    for nm, eid, gl_starts, ki_starts in [
        ("18S", "1222", [109077, 153049], [125930, 171011]),
        ("28S", "1223", [113347, 157319], [130203, 175282]),
    ]:
        mseq = mod[eid]["seq"]
        dna = "".join(CHAR_TO_DNA[c] for c in mseq)
        truth = {i: MOD_CHAR_INFO[c] for i, c in enumerate(mseq) if c in MOD_CHAR_INFO}
        gl_map = {}
        for st in gl_starts:
            gl_map.update(build_contig_to_rrna_map(gl_fa, st, dna))
        ki_map = {}
        for st in ki_starts:
            ki_map.update(build_contig_to_rrna_map(ki_fa, st, dna))
        rrnas[nm] = {"dna": dna, "truth": truth, "maps": {170: gl_map, 59: ki_map}, "records": []}

    for bgzf_fn, uoff, rid in [
        ("hg002_gl000220_bgzf.bin", 26996, 170),
        ("hg002_ki270733_bgzf.bin", 57969, 59),
    ]:
        path = os.path.join(RRNA_DIR, bgzf_fn)
        _names, gen = read_bam_header_and_records(path, target_ref_id=rid, start_uoffset=uoff, min_mapq=0, allow_secondary=False)
        for rec in gen:
            if rec[2] & 16:
                continue
            r0 = rec[1]
            qlen = len(rec[4])
            for nm, rd in rrnas.items():
                cmap = rd["maps"][rid]
                if r0 not in cmap and (r0 + qlen // 2) not in cmap and (r0 + qlen - 10) not in cmap:
                    continue
                lifted = lift_record_to_rrna(rec, cmap)
                if lifted is not None:
                    rd["records"].append(lifted)

    all_sites = []
    tot_reads = 0
    for nm in ("18S", "28S"):
        rd = rrnas[nm]
        sr, _cis, nr = run_chrom_pileup(rd["records"], rd["dna"], nm, priors, cfg)
        sr_plus = [s for s in sr if s["strand"] == "+"]
        all_sites.extend(sr_plus)
        tot_reads += nr

    # Ground-truth classification for every covered (rrna, pos, ch) site-channel
    # True positive = (pos in truth and truth[pos][1] == ch)
    # Bleed FP = false call within <=3 nt of a DIFFERENT true modeled modification
    # OOD FP = false call at or within <=2 nt of an OOD unmodeled modification
    # Strictly symmetric per-chromosome unphased Shape-only calls computed inside run_chrom_pileup!
    y = []
    near_modeled = []
    near_ood = []
    for s in all_sites:
        tr = rrnas[s["chrom"]]["truth"]
        p, ch = s["pos"], s["ch"]
        is_tp = (p in tr and tr[p][1] == ch)
        y.append(1 if is_tp else 0)
        is_ood_near = any((p + d) in tr and tr[p + d][1] is None for d in range(-2, 3))
        is_bleed_near = (not is_tp) and any((p + d) in tr and tr[p + d][1] is not None and not (d == 0 and tr[p][1] == ch) for d in range(-3, 4))
        near_modeled.append(is_bleed_near)
        near_ood.append(is_ood_near)
    y = np.array(y, dtype=np.int64)
    n_truth = int(y.sum())

    methods = {
        "modkit adapt (r>=10%)": (lambda s: s["r_adapt"] >= 0.10, lambda s: s["r_adapt"]),
        "modkit@0.80 (r>=10%)": (lambda s: s["r80"] >= 0.10, lambda s: s["r80"]),
        "modkit@0.90 (r>=10%)": (lambda s: s["r90"] >= 0.10, lambda s: s["r90"]),
        "modkit@0.98 (r>=5%)": (lambda s: s["r98"] >= 0.05, lambda s: s["r98"]),
        "Shape-only (unph DBH)": (lambda s: s["called_shape_only"], lambda s: s["rank_score_shape"]),
        "Phased-only (Stage-1)": (lambda s: s["stage1_pass"], lambda s: s["rank_score_phased"]),
        "PhasedDeconv (1-stage DBH)": (lambda s: s["called"], lambda s: s["rank_score"]),
    }

    mode = "PRIOR-FREE" if prior_free else "SYNTHETIC-PRIORS"
    print(f"\n=== CYTOPLASMIC 18S+28S rRNA ({mode}) | {tot_reads} reads | universe={len(all_sites):,} | covered truth={n_truth} ===")
    out = {"mode": mode, "reads": tot_reads, "universe": len(all_sites), "covered_truth": n_truth, "methods": {}}
    for name, (cfn, sfn) in methods.items():
        scores = np.array([sfn(s) for s in all_sites], dtype=np.float64)
        auroc, auprc, bf1 = auroc_and_auprc(y, scores)
        cidx = [i for i, s in enumerate(all_sites) if cfn(s)]
        tp = int(sum(y[i] for i in cidx))
        fp = len(cidx) - tp
        bleed_fp = int(sum(1 for i in cidx if y[i] == 0 and near_modeled[i]))
        ood_fp = int(sum(1 for i in cidx if y[i] == 0 and near_ood[i]))
        prec = tp / max(len(cidx), 1)
        rec = tp / max(n_truth, 1)
        f1 = 2 * prec * rec / max(prec + rec, 1e-12)
        print(f"  {name:24s} calls={len(cidx):4d} TP={tp:3d} FP={fp:3d} (bleed={bleed_fp:2d} ood={ood_fp:2d}) prec={prec:5.1%} rec={rec:5.1%} F1={f1:.3f} | AUPRC={auprc:.4f}")
        out["methods"][name] = {
            "calls": len(cidx), "tp": tp, "fp": fp, "bleed_fp": bleed_fp, "ood_fp": ood_fp,
            "prec": round(prec, 4), "rec": round(rec, 4), "f1": round(f1, 4),
            "auroc": round(auroc, 4), "auprc": round(auprc, 4), "best_f1": round(bf1, 4),
        }
    return out


def eval_mt_rrna(prior_free=False):
    chrm_fa = load_fa_single(os.path.join(RRNA_DIR, "chrM.fa.gz"))
    chrm_bgzf = os.path.join(RRNA_DIR, "hg002_chrM_25mb_bgzf.bin")
    cfg = PhasedDeconvConfig(prior_free=prior_free)
    priors = None if prior_free else CalibrationPriors.load_synthetic()

    _names, gen = read_bam_header_and_records(chrm_bgzf, target_ref_id=24, start_uoffset=21561, min_mapq=10)
    # Stream ALL '+' strand reads overlapping 12S/16S (pos < 3300) — never truncate coordinate-sorted reads!
    mt_recs = [rec for rec in gen if not (rec[2] & 16) and rec[1] < 3300]
    sr, _cis, nr = run_chrom_pileup(mt_recs, chrm_fa[:3500], "chrM", priors, cfg)
    in_mt = [s for s in sr if s["strand"] == "+" and any(a <= s["pos"] < b for a, b, _ in MT_REGIONS)]

    y = np.array([1 if (s["pos"] in MT_TRUTH and MT_TRUTH[s["pos"]][1] == s["ch"]) else 0 for s in in_mt], dtype=np.int64)
    ood_pos = {p for p, (_, ch, _) in MT_TRUTH.items() if ch is None}

    methods = {
        "modkit adapt (r>=10%)": (lambda s: s["r_adapt"] >= 0.10, lambda s: s["r_adapt"]),
        "modkit@0.80 (r>=10%)": (lambda s: s["r80"] >= 0.10, lambda s: s["r80"]),
        "modkit@0.90 (r>=10%)": (lambda s: s["r90"] >= 0.10, lambda s: s["r90"]),
        "modkit@0.98 (r>=5%)": (lambda s: s["r98"] >= 0.05, lambda s: s["r98"]),
        "Shape-only (unph DBH)": (lambda s: s["called_shape_only"], lambda s: s["rank_score_shape"]),
        "Phased-only (Stage-1)": (lambda s: s["stage1_pass"], lambda s: s["rank_score_phased"]),
        "PhasedDeconv (1-stage DBH)": (lambda s: s["called"], lambda s: s["rank_score"]),
    }

    mode = "PRIOR-FREE" if prior_free else "SYNTHETIC-PRIORS"
    print(f"\n=== MITOCHONDRIAL 12S+16S mt-rRNA ({mode}) | {nr} reads | universe={len(in_mt):,} | modeled truth={int(y.sum())} ===")
    out = {"mode": mode, "reads": nr, "universe": len(in_mt), "modeled_truth": int(y.sum()), "methods": {}, "canonical_sites": {}}
    for name, (cfn, sfn) in methods.items():
        scores = np.array([sfn(s) for s in in_mt], dtype=np.float64)
        auroc, auprc, bf1 = auroc_and_auprc(y, scores)
        cidx = [i for i, s in enumerate(in_mt) if cfn(s)]
        tp = int(sum(y[i] for i in cidx))
        fp = len(cidx) - tp
        ood_hit = len({in_mt[i]["pos"] for i in cidx if in_mt[i]["pos"] in ood_pos})
        ood_warn_hit = len({in_mt[i]["pos"] for i in cidx if in_mt[i]["pos"] in ood_pos and in_mt[i]["ood_warn"]})
        prec = tp / max(len(cidx), 1)
        rec = tp / max(int(y.sum()), 1)
        f1 = 2 * prec * rec / max(prec + rec, 1e-12)
        print(f"  {name:24s} calls={len(cidx):3d} TP={tp}/5 FP={fp:2d} (OOD_pos={ood_hit}/5) prec={prec:5.1%} rec={rec:5.1%} F1={f1:.3f} | AUPRC={auprc:.4f}")
        out["methods"][name] = {
            "calls": len(cidx), "tp": tp, "fp": fp, "ood_pos_called": ood_hit,
            "prec": round(prec, 4), "rec": round(rec, 4), "f1": round(f1, 4),
            "auroc": round(auroc, 4), "auprc": round(auprc, 4),
        }

    # Detailed readout on all 10 canonical sites
    for pos, (mname, tgt_ch, lbl) in sorted(MT_TRUTH.items()):
        rows = [s for s in in_mt if s["pos"] == pos]
        called_mods = [s["mod"] for s in rows if s["called"]]
        max_r80 = max((s["r80"] for s in rows), default=0.0)
        max_r98 = max((s["r98"] for s in rows), default=0.0)
        cerr = rows[0]["cigar_err"] if rows else 0.0
        ood_w = rows[0]["ood_warn"] if rows else False
        out["canonical_sites"][lbl] = {
            "called_mods": called_mods, "max_r80": round(max_r80, 4), "max_r98": round(max_r98, 4),
            "cigar_err": round(cerr, 4), "ood_warn": ood_w,
        }
        print(f"    {lbl:28s}: called={called_mods} r80={max_r80:.3f} r98={max_r98:.3f} cigar_err={cerr:.3f} ood_warn={ood_w}")
    return out


def main():
    t0 = time.time()
    res = {
        "cyto_18s_28s_syn": eval_cyto_rrna(prior_free=False),
        "cyto_18s_28s_pf": eval_cyto_rrna(prior_free=True),
        "mt_12s_16s_syn": eval_mt_rrna(prior_free=False),
        "mt_12s_16s_pf": eval_mt_rrna(prior_free=True),
    }
    out_p = os.path.join(OUT_DIR, "phase4_unified_rrna_all.json")
    with open(out_p, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved {out_p} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
