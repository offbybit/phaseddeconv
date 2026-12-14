#!/usr/bin/env python3
"""
Phase-6 Causal Perturbation Proof: Human HD10.6 DMSO vs STM2457 (METTL3 Inhibitor)
on Dorado v6.0.0 SUP (4-head 8-modification) SQK-RNA004 Direct RNA Sequencing.

Tests:
  1. Positive Control: Causal m6A depletion at DRACH & GLORI sites under STM2457.
  2. Causal Crosstalk Proof: modkit DRACH+1 phantom m5C calls collapse proportionally
     to delta-m6A at the -1 anchor under STM2457 (Spearman/Pearson dose-response + Wilcoxon).
  3. Zero-Inhibitor Pre-emptive Rejection: PhasedDeconv (both Synthetic-Prior & Prior-Free)
     already rejects those DRACH+1 ghosts in DMSO alone without needing STM2457.
  4. True NSUN2/UBS-seq m5C Invariance & Precision: True UBS-seq m5C stoichiometry remains
     invariant under METTL3 inhibition, with high PhasedDeconv precision & AUPRC in both arms.
  5. Specificity Controls: BID-seq pseU invariance & 2'-O-Me artifact suppression.
"""

import gzip
import json
import math
import os
import sys
import time
import zipfile
import xml.etree.ElementTree as ET
import numpy as np


def _ranks(a):
    """Average-tie ranks (1-based) matching scipy.stats.rankdata."""
    a = np.asarray(a, dtype=np.float64)
    n = len(a)
    order = np.argsort(a, kind="mergesort")
    ranks = np.empty(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and a[order[j + 1]] == a[order[i]]:
            j += 1
        avg_r = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg_r
        i = j + 1
    return ranks


def _norm_sf(z):
    return 0.5 * math.erfc(z / math.sqrt(2.0))


class _StatRes:
    def __init__(self, stat, pval):
        self.statistic = stat
        self.pvalue = pval


def wilcoxon(x, y):
    d = np.asarray(x, dtype=np.float64) - np.asarray(y, dtype=np.float64)
    d = d[d != 0.0]
    n = len(d)
    if n < 2:
        return _StatRes(0.0, 1.0)
    r = _ranks(np.abs(d))
    w_plus = float(r[d > 0].sum())
    mean_w = n * (n + 1) / 4.0
    # Tie correction
    _, cnts = np.unique(np.abs(d), return_counts=True)
    tie_corr = float(np.sum(cnts * (cnts * cnts - 1))) / 48.0
    var_w = n * (n + 1) * (2 * n + 1) / 24.0 - tie_corr
    if var_w <= 0:
        return _StatRes(w_plus, 1.0)
    z = abs(w_plus - mean_w) / math.sqrt(var_w)
    return _StatRes(w_plus, min(1.0, 2.0 * _norm_sf(z)))


def mannwhitneyu(x, y, alternative="two-sided"):
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    nx, ny = len(x), len(y)
    if nx == 0 or ny == 0:
        return _StatRes(0.0, 1.0)
    both = np.concatenate([x, y])
    r = _ranks(both)
    u1 = float(r[:nx].sum()) - nx * (nx + 1) / 2.0
    mean_u = nx * ny / 2.0
    n = nx + ny
    _, cnts = np.unique(both, return_counts=True)
    tie_term = float(np.sum(cnts ** 3 - cnts)) / (n * (n - 1)) if n > 1 else 0.0
    var_u = nx * ny * (n + 1.0 - tie_term) / 12.0
    if var_u <= 0:
        return _StatRes(u1, 1.0)
    z = (u1 - mean_u) / math.sqrt(var_u)
    if alternative == "less":
        p = _norm_sf(-z)
    elif alternative == "greater":
        p = _norm_sf(z)
    else:
        p = min(1.0, 2.0 * _norm_sf(abs(z)))
    return _StatRes(u1, p)


def pearsonr(x, y):
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    n = len(x)
    if n < 3 or np.std(x) < 1e-12 or np.std(y) < 1e-12:
        return 0.0, 1.0
    r = float(np.corrcoef(x, y)[0, 1])
    r_c = max(min(r, 0.999999999), -0.999999999)
    # Fisher z p-value (exact for moderate/large n)
    z = 0.5 * math.log((1.0 + r_c) / (1.0 - r_c)) * math.sqrt(max(n - 3, 1))
    return r, min(1.0, 2.0 * _norm_sf(abs(z)))


def spearmanr(x, y):
    return pearsonr(_ranks(x), _ranks(y))

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
TRUTH_DIR = os.path.join(HERE, "data", "cellular_truth")

from phaseddeconv.core import CalibrationPriors, PhasedDeconvConfig, fisher_exact_2x2_pval
from phaseddeconv.bam_engine import COMP_TABLE, load_fasta_dict, read_bam_header_and_records, run_chrom_pileup
from phaseddeconv.metrics import auroc_and_auprc, pearson_spearman_mae_bias

STD_CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
STD_CHROM_SET = set(STD_CHROMS)
CH_NAMES = {0: "m6A", 1: "Inosine", 2: "2OmeA", 3: "m5C", 4: "2OmeC", 5: "2OmeG", 6: "pseU", 7: "2OmeU"}


def _col_letter_to_idx(ref):
    col = "".join(ch for ch in ref if ch.isalpha())
    idx = 0
    for ch in col:
        idx = idx * 26 + (ord(ch.upper()) - ord("A") + 1)
    return idx - 1


def load_all_truth():
    """Load GLORI m6A, UBS-seq m5C, BID-seq pseU across all standard hg38 chroms in one pass."""
    glori_acc = {}
    for fn in ("GSM6432595_Hela_GLORI.csv.gz", "GSM6432590_293T_GLORI.csv.gz"):
        with gzip.open(os.path.join(TRUTH_DIR, fn), "rt") as f:
            _ = f.readline()
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) < 10 or p[0] not in STD_CHROM_SET:
                    continue
                glori_acc.setdefault((p[0], int(p[1]) - 1, p[2]), []).append(float(p[9]))
    glori = {k: float(np.mean(v)) for k, v in glori_acc.items()}

    ubs = {}
    for fn in ("GSE225614_HEK293T-WT_sites.tsv.gz", "GSE225614_HeLa-WT_sites.tsv.gz"):
        with gzip.open(os.path.join(TRUTH_DIR, fn), "rt") as f:
            _ = f.readline()
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) < 9:
                    continue
                ch = p[0] if p[0].startswith("chr") else f"chr{p[0]}"
                if ch not in STD_CHROM_SET:
                    continue
                key = (ch, int(p[1]) - 1, p[2])
                val = float(p[8])
                if key not in ubs or val > ubs[key]:
                    ubs[key] = val

    bid_acc = {}
    for fn in (
        "GSE179798_HeLa_mRNA_WT_BID-seq.xlsx",
        "GSE179798_HEK293T_mRNA_WT_BID-seq.xlsx",
        "GSE179798_A549_mRNA_WT_BID-seq.xlsx",
    ):
        with zipfile.ZipFile(os.path.join(TRUTH_DIR, fn)) as z:
            ns = {"a": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
            ss = []
            if "xl/sharedStrings.xml" in z.namelist():
                for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("a:si", ns):
                    ss.append("".join(t.text or "" for t in si.findall(".//a:t", ns)))
            sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
            hdr_map = {}
            for r_i, row in enumerate(sheet.findall(".//a:sheetData/a:row", ns)):
                vals = {}
                for c in row.findall("a:c", ns):
                    ci = _col_letter_to_idx(c.attrib["r"])
                    t = c.attrib.get("t")
                    v = c.find("a:v", ns)
                    if v is None:
                        continue
                    vals[ci] = ss[int(v.text)] if t == "s" else (v.text or "")
                if r_i == 2:
                    for ci, h in vals.items():
                        hdr_map[h.strip()] = ci
                    continue
                if r_i < 3:
                    continue
                ch = vals.get(hdr_map.get("chr", 0), "").strip()
                if ch not in STD_CHROM_SET:
                    continue
                try:
                    pos0 = int(float(vals[hdr_map.get("pos", 1)])) - 1
                    st = vals[hdr_map.get("strand", 5)].strip()
                    frac = min(max(float(vals.get(hdr_map.get("Frac_Ave %", 15), "0")) / 100.0, 0.0), 1.0)
                except Exception:
                    continue
                bid_acc.setdefault((ch, pos0, st), []).append(frac)
    bid = {k: float(np.mean(v)) for k, v in bid_acc.items()}
    print(f"  [Truth loaded] GLORI m6A={len(glori):,}, UBS-seq m5C={len(ubs):,}, BID-seq pseU={len(bid):,}", flush=True)
    return {0: glori, 3: ubs, 6: bid}


def is_drach(k5):
    return len(k5) == 5 and k5[0] in "AGT" and k5[1] in "AG" and k5[2] == "A" and k5[3] == "C" and k5[4] in "ACT"


def is_nsun2_grich(ref_seq, pos0, strand):
    """3'-G-rich NSUN2-like motif: >=3 G's in downstream +1..+5."""
    if strand == "+":
        if pos0 + 6 > len(ref_seq):
            return False
        dn = ref_seq[pos0 + 1 : pos0 + 6]
    else:
        if pos0 < 5:
            return False
        dn = ref_seq[pos0 - 5 : pos0].translate(COMP_TABLE)[::-1]
    return dn.count("G") >= 3


def run_bam_all_chroms(bam_path, refs, prior_free=False):
    """Stream coordinate-sorted BAM across all standard hg38 chromosomes."""
    t0 = time.time()
    cfg = PhasedDeconvConfig(prior_free=prior_free)
    priors = None if prior_free else CalibrationPriors.load_synthetic()
    ref_names, rec_gen = read_bam_header_and_records(bam_path, min_mapq=10, allow_secondary=False)
    allowed = set(STD_CHROMS) & set(refs.keys())

    sites_by_key = {}  # (chrom, pos, strand, ch) -> site dict
    tot_reads = 0
    tot_cis = 0
    cur_rid = None
    cur_buf = []

    def flush(rid, buf):
        nonlocal tot_reads, tot_cis
        if rid is None or not buf:
            return
        cname = ref_names[rid]
        if cname not in allowed:
            return
        sr, cis, nr = run_chrom_pileup(buf, refs[cname], cname, priors, cfg)
        tot_reads += nr
        tot_cis += len(cis)
        for s in sr:
            sites_by_key[(cname, s["pos"], s["strand"], s["ch"])] = s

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
    dt = time.time() - t0
    print(f"  [Pileup {'PF' if prior_free else 'SYN'}] {os.path.basename(bam_path)}: {tot_reads:,} primary reads, {len(sites_by_key):,} site-ch, {tot_cis:,} cis pairs ({dt:.1f}s)", flush=True)
    return sites_by_key, tot_reads, tot_cis


def eval_single_arm_truth(sites_by_key, truth_maps, arm_name):
    out = {}
    for ch, tlabel in [(0, "GLORI_m6A"), (3, "UBSseq_m5C"), (6, "BIDseq_pseU")]:
        sub = [s for k, s in sites_by_key.items() if k[3] == ch]
        if not sub:
            continue
        tmap = truth_maps[ch]
        y = np.array([1 if (s["chrom"], s["pos"], s["strand"]) in tmap else 0 for s in sub], dtype=np.int64)
        nt = int(y.sum())
        res_ch = {"universe": len(sub), "covered_truth": nt, "methods": {}}
        methods = [
            ("modkit_adapt", np.array([s["r_adapt"] >= 0.10 for s in sub]), np.array([s["r_adapt"] for s in sub], dtype=np.float64)),
            ("modkit_80",    np.array([s["r80"] >= 0.10 for s in sub]),     np.array([s["r80"] for s in sub], dtype=np.float64)),
            ("modkit_98",    np.array([s["r98"] >= 0.05 for s in sub]),     np.array([s["r98"] for s in sub], dtype=np.float64)),
            ("shape_only",   np.array([s["called_shape_only"] for s in sub]), np.array([s["rank_score_shape"] for s in sub], dtype=np.float64)),
            ("phaseddeconv", np.array([s["called"] for s in sub]),          np.array([s["rank_score"] for s in sub], dtype=np.float64)),
        ]
        for mname, cm, sc in methods:
            auroc, auprc, bf1 = auroc_and_auprc(y, sc)
            nc = int(cm.sum())
            tp = int(y[cm].sum())
            pr = tp / max(nc, 1)
            rc = tp / max(nt, 1)
            f1 = 2 * pr * rc / max(pr + rc, 1e-12)
            res_ch["methods"][mname] = {
                "calls": nc, "tp": tp, "prec": round(pr, 4), "rec": round(rc, 4),
                "f1": round(f1, 4), "auroc": round(auroc, 4), "auprc": round(auprc, 4),
            }
        out[tlabel] = res_ch
    # Also 2'-O-Me total calls (channels 2, 4, 5, 7)
    ome_mk80 = sum(1 for k, s in sites_by_key.items() if k[3] in (2, 4, 5, 7) and s["r80"] >= 0.10)
    ome_pd = sum(1 for k, s in sites_by_key.items() if k[3] in (2, 4, 5, 7) and s["called"])
    out["2Ome_all4_calls"] = {
        "modkit_80": ome_mk80,
        "phaseddeconv": ome_pd,
        "reduction_pct": round(100.0 * (1.0 - ome_pd / max(ome_mk80, 1)), 2),
    }
    print(f"  [{arm_name}] 2'-O-Me calls: modkit@0.80={ome_mk80:,} -> PhasedDeconv={ome_pd:,} (-{out['2Ome_all4_calls']['reduction_pct']:.2f}%)", flush=True)
    return out


def eval_causal_pair(dmso_sites, stm_sites, refs, truth_maps, label):
    """Run paired DMSO vs STM2457 causal analysis."""
    # 1. Positive control: paired m6A at DRACH sites & GLORI truth
    glori = truth_maps[0]
    ubs = truth_maps[3]
    bid = truth_maps[6]

    m6a_drach_paired = []
    m6a_glori_paired = []
    for k, sd in dmso_sites.items():
        if k[3] != 0 or k not in stm_sites:
            continue
        ss = stm_sites[k]
        if is_drach(sd["k5"]):
            m6a_drach_paired.append((sd, ss))
            if (k[0], k[1], k[2]) in glori:
                m6a_glori_paired.append((sd, ss))

    def summarize_m6a(pairs):
        if not pairs:
            return {"n": 0}
        d_r80 = np.array([a["r80"] for a, _ in pairs])
        s_r80 = np.array([b["r80"] for _, b in pairs])
        d_pi = np.array([a["pi_unshrunk"] for a, _ in pairs])
        s_pi = np.array([b["pi_unshrunk"] for _, b in pairs])
        # Active in DMSO (called by PD or r80 >= 0.20)
        act = d_r80 >= 0.20
        d_a, s_a = d_r80[act], s_r80[act]
        d_pa, s_pa = d_pi[act], s_pi[act]
        wp = float(wilcoxon(d_a, s_a).pvalue) if len(d_a) >= 10 else 1.0
        return {
            "n_paired": len(pairs),
            "n_active_dmso_r80_ge20": int(act.sum()),
            "dmso_called_pd": int(sum(1 for a, _ in pairs if a["called"])),
            "stm_called_pd": int(sum(1 for _, b in pairs if b["called"])),
            "dmso_called_mk80": int(sum(1 for a, _ in pairs if a["r80"] >= 0.10)),
            "stm_called_mk80": int(sum(1 for _, b in pairs if b["r80"] >= 0.10)),
            "active_mean_r80_dmso": round(float(d_a.mean()), 4) if len(d_a) else 0.0,
            "active_mean_r80_stm": round(float(s_a.mean()), 4) if len(s_a) else 0.0,
            "active_r80_rel_drop_pct": round(float(100.0 * (1.0 - s_a.mean() / max(d_a.mean(), 1e-9))), 2) if len(d_a) else 0.0,
            "active_mean_pi_dmso": round(float(d_pa.mean()), 4) if len(d_pa) else 0.0,
            "active_mean_pi_stm": round(float(s_pa.mean()), 4) if len(s_pa) else 0.0,
            "active_pi_rel_drop_pct": round(float(100.0 * (1.0 - s_pa.mean() / max(d_pa.mean(), 1e-9))), 2) if len(d_pa) else 0.0,
            "wilcoxon_p": wp,
        }

    # 2. Causal DRACH+1 phantom m5C ghost audit
    # Active DMSO m6A-DRACH anchors (same exact definition as Phase-5: r80 >= 0.25)
    dmso_m6a_anchors = {}
    for k, sd in dmso_sites.items():
        if k[3] == 0 and sd["r80"] >= 0.25 and is_drach(sd["k5"]):
            dmso_m6a_anchors[(k[0], k[1], k[2])] = sd

    drach_p1_paired = []      # (sd_m5c, ss_m5c, dmso_m6a_anchor, stm_m6a_anchor)
    ubs_m5c_paired = []       # (sd_m5c, ss_m5c)
    nsun2_non_drach_paired = []

    for k, sd in dmso_sites.items():
        if k[3] != 3 or k not in stm_sites:
            continue
        ss = stm_sites[k]
        chrom, pos, strand, _ = k
        is_ubs = (chrom, pos, strand) in ubs
        step = -1 if strand == "-" else 1
        anc_key = (chrom, pos - step, strand)
        if is_ubs:
            ubs_m5c_paired.append((sd, ss))
        elif anc_key in dmso_m6a_anchors:
            anc_dmso = dmso_m6a_anchors[anc_key]
            anc_stm = stm_sites.get((chrom, pos - step, strand, 0))
            drach_p1_paired.append((sd, ss, anc_dmso, anc_stm))
        elif is_nsun2_grich(refs[chrom], pos, strand):
            nsun2_non_drach_paired.append((sd, ss))

    # Quantify DRACH+1 ghost counts in DMSO vs STM2457 + causal collapse!
    dp1 = {
        "n_paired_drach_p1_non_ubs": len(drach_p1_paired),
        "dmso_calls": {},
        "stm_calls": {},
    }
    for mname, fn in [
        ("modkit_adapt", lambda s: s["r_adapt"] >= 0.10),
        ("modkit_80",    lambda s: s["r80"] >= 0.10),
        ("modkit_90",    lambda s: s["r90"] >= 0.10),
        ("modkit_98",    lambda s: s["r98"] >= 0.05),
        ("shape_only",   lambda s: bool(s["called_shape_only"])),
        ("phased_only",  lambda s: bool(s["stage1_pass"])),
        ("phaseddeconv", lambda s: bool(s["called"])),
    ]:
        c_d = sum(1 for a, b, _, _ in drach_p1_paired if fn(a))
        c_s = sum(1 for a, b, _, _ in drach_p1_paired if fn(b))
        dp1["dmso_calls"][mname] = c_d
        dp1["stm_calls"][mname] = c_s

    # Focus on modkit@0.80 DMSO-called DRACH+1 ghosts: what happens under STM2457?
    mk80_ghosts = [(a, b, ad, as_) for a, b, ad, as_ in drach_p1_paired if a["r80"] >= 0.10]
    if mk80_ghosts:
        gd_r80 = np.array([a["r80"] for a, _, _, _ in mk80_ghosts])
        gs_r80 = np.array([b["r80"] for _, b, _, _ in mk80_ghosts])
        vanished_mk80 = int((gs_r80 < 0.10).sum())
        dropped_any = int((gs_r80 < gd_r80).sum())
        pd_already_rejected_in_dmso = int(sum(1 for a, _, _, _ in mk80_ghosts if not a["called"]))
        wp_ghost = float(wilcoxon(gd_r80, gs_r80).pvalue) if len(gd_r80) >= 5 else 1.0
        dp1["modkit80_dmso_ghost_fate_under_stm2457"] = {
            "n_dmso_mk80_ghosts": len(mk80_ghosts),
            "vanished_below_10pct_in_stm": vanished_mk80,
            "vanished_pct": round(100.0 * vanished_mk80 / len(mk80_ghosts), 2),
            "dropped_in_stm_count": dropped_any,
            "mean_r80_dmso": round(float(gd_r80.mean()), 4),
            "mean_r80_stm": round(float(gs_r80.mean()), 4),
            "rel_drop_pct": round(float(100.0 * (1.0 - gs_r80.mean() / max(gd_r80.mean(), 1e-9))), 2),
            "wilcoxon_p": wp_ghost,
            "phaseddeconv_already_rejected_in_dmso": pd_already_rejected_in_dmso,
            "phaseddeconv_preemptive_rejection_pct": round(100.0 * pd_already_rejected_in_dmso / len(mk80_ghosts), 2),
        }

    # Causal dose-response: delta_m6A(anchor) vs delta_m5C(DRACH+1) across ALL paired DRACH+1 with anchor in both arms
    both_anc = [(a, b, ad, as_) for a, b, ad, as_ in drach_p1_paired if as_ is not None]
    if len(both_anc) >= 10:
        dm6a = np.array([as_["r80"] - ad["r80"] for _, _, ad, as_ in both_anc])
        dm5c = np.array([b["r80"] - a["r80"] for a, b, _, _ in both_anc])
        pr_r, pr_p = pearsonr(dm6a, dm5c)
        sp_r, sp_p = spearmanr(dm6a, dm5c)
        # Also restrict to sites where DMSO m5C r80 >= 0.05 (nonzero crosstalk regime)
        nz = np.array([a["r80"] >= 0.05 for a, _, _, _ in both_anc])
        nz_stats = {}
        if nz.sum() >= 10:
            pr2, pp2 = pearsonr(dm6a[nz], dm5c[nz])
            sp2, sp2p = spearmanr(dm6a[nz], dm5c[nz])
            nz_stats = {
                "n": int(nz.sum()),
                "pearson_r": round(float(pr2), 4), "pearson_p": float(pp2),
                "spearman_rho": round(float(sp2), 4), "spearman_p": float(sp2p),
            }
        dp1["causal_dose_response_delta_m6A_vs_delta_m5C"] = {
            "n_all_paired": len(both_anc),
            "pearson_r": round(float(pr_r), 4), "pearson_p": float(pr_p),
            "spearman_rho": round(float(sp_r), 4), "spearman_p": float(sp_p),
            "nonzero_dmso_m5c_ge5pct": nz_stats,
        }

    # 3. True UBS-seq m5C invariance under STM2457!
    ubs_called_dmso = [(a, b) for a, b in ubs_m5c_paired if a["called"] or a["r80"] >= 0.10]
    ubs_out = {
        "n_paired_ubs_m5c": len(ubs_m5c_paired),
        "dmso_called_pd": int(sum(1 for a, _ in ubs_m5c_paired if a["called"])),
        "stm_called_pd": int(sum(1 for _, b in ubs_m5c_paired if b["called"])),
        "both_called_pd": int(sum(1 for a, b in ubs_m5c_paired if a["called"] and b["called"])),
        "dmso_called_mk80": int(sum(1 for a, _ in ubs_m5c_paired if a["r80"] >= 0.10)),
        "stm_called_mk80": int(sum(1 for _, b in ubs_m5c_paired if b["r80"] >= 0.10)),
    }
    if ubs_called_dmso:
        ud_r80 = np.array([a["r80"] for a, _ in ubs_called_dmso])
        us_r80 = np.array([b["r80"] for _, b in ubs_called_dmso])
        ud_pi = np.array([a["pi_unshrunk"] for a, _ in ubs_called_dmso])
        us_pi = np.array([b["pi_unshrunk"] for _, b in ubs_called_dmso])
        ubs_out.update({
            "n_active": len(ubs_called_dmso),
            "mean_r80_dmso": round(float(ud_r80.mean()), 4),
            "mean_r80_stm": round(float(us_r80.mean()), 4),
            "delta_r80": round(float((us_r80 - ud_r80).mean()), 4),
            "mean_pi_dmso": round(float(ud_pi.mean()), 4),
            "mean_pi_stm": round(float(us_pi.mean()), 4),
            "delta_pi": round(float((us_pi - ud_pi).mean()), 4),
            "wilcoxon_pi_p": float(wilcoxon(ud_pi, us_pi).pvalue) if len(ud_pi) >= 5 else 1.0,
        })
        if mk80_ghosts:
            # Mann-Whitney U: delta_r80 of DRACH+1 ghosts vs delta_r80 of true UBS-seq m5C!
            d_ghost = np.array([b["r80"] - a["r80"] for a, b, _, _ in mk80_ghosts])
            d_ubs = us_r80 - ud_r80
            mwu_p = float(mannwhitneyu(d_ghost, d_ubs, alternative="less").pvalue)
            ubs_out["mwu_drach_p1_drop_vs_ubs_m5c_p"] = mwu_p
            ubs_out["mean_delta_r80_drach_p1_ghosts"] = round(float(d_ghost.mean()), 4)
            ubs_out["mean_delta_r80_ubs_true_m5c"] = round(float(d_ubs.mean()), 4)

    # 4. Also check PhasedDeconv called non-DRACH+1 m5C (NSUN2-like) stability
    pd_nondrach_dmso = [(a, b) for a, b in nsun2_non_drach_paired if a["called"]]
    nsun2_out = {"n_paired_grich": len(nsun2_non_drach_paired), "dmso_called_pd": len(pd_nondrach_dmso)}
    if pd_nondrach_dmso:
        nd_pi = np.array([a["pi_unshrunk"] for a, _ in pd_nondrach_dmso])
        ns_pi = np.array([b["pi_unshrunk"] for _, b in pd_nondrach_dmso])
        nsun2_out.update({
            "retained_in_stm_pd": int(sum(1 for _, b in pd_nondrach_dmso if b["called"])),
            "mean_pi_dmso": round(float(nd_pi.mean()), 4),
            "mean_pi_stm": round(float(ns_pi.mean()), 4),
            "delta_pi": round(float((ns_pi - nd_pi).mean()), 4),
        })

    # 5. BID-seq pseU invariance under STM2457
    bid_paired = []
    for k, sd in dmso_sites.items():
        if k[3] == 6 and k in stm_sites and (k[0], k[1], k[2]) in bid:
            bid_paired.append((sd, stm_sites[k]))
    bid_act = [(a, b) for a, b in bid_paired if a["called"] or a["r80"] >= 0.10]
    bid_out = {
        "n_paired_bid_pseu": len(bid_paired),
        "dmso_called_pd": int(sum(1 for a, _ in bid_paired if a["called"])),
        "stm_called_pd": int(sum(1 for _, b in bid_paired if b["called"])),
    }
    if bid_act:
        bd = np.array([a["pi_unshrunk"] for a, _ in bid_act])
        bs = np.array([b["pi_unshrunk"] for _, b in bid_act])
        bid_out.update({
            "n_active": len(bid_act),
            "mean_pi_dmso": round(float(bd.mean()), 4),
            "mean_pi_stm": round(float(bs.mean()), 4),
            "delta_pi": round(float((bs - bd).mean()), 4),
        })

    # 6. Full 8-channel x d in [-4..+4] causal m6A -> neighbor crosstalk matrix!
    # Also compare localized |d|<=4 around active DMSO m6A vs distant (|d|>4) background sites!
    all_neigh_by_ch_d = {}  # (ch_name, d) -> list of (sd, ss, ad, as_)
    all_neigh_pooled = []   # all non-m6A channels at d in [-4..+4] (excluding d=0 for non-A bases naturally)
    ome_neigh_pooled = []   # 2'-O-Me channels (2,4,5,7) at d in [-4..+4] around active m6A
    ome_distant_paired = [] # 2'-O-Me channels (2,4,5,7) NOT within +-4 of any active DMSO m6A

    # Index active DMSO m6A positions per (chrom, strand) for O(1) lookup
    for k, sd in dmso_sites.items():
        ch = k[3]
        if ch == 0 or k not in stm_sites:
            continue
        ss = stm_sites[k]
        chrom, pos, strand, _ = k
        step = -1 if strand == "-" else 1
        found_d = None
        for d in (-4, -3, -2, -1, 0, 1, 2, 3, 4):
            anc_pos = pos - d * step
            anc_key = (chrom, anc_pos, strand)
            if anc_key in dmso_m6a_anchors:
                ad = dmso_m6a_anchors[anc_key]
                as_ = stm_sites.get((chrom, anc_pos, strand, 0))
                cname = CH_NAMES[ch]
                all_neigh_by_ch_d.setdefault((cname, d), []).append((sd, ss, ad, as_))
                if found_d is None or abs(d) < abs(found_d[0]):
                    found_d = (d, sd, ss, ad, as_)
        if found_d is not None:
            all_neigh_pooled.append(found_d)
            if ch in (2, 4, 5, 7):
                ome_neigh_pooled.append(found_d)
        else:
            if ch in (2, 4, 5, 7):
                ome_distant_paired.append((sd, ss))

    def summarize_neighbor_group(rows):
        if not rows:
            return {"n": 0}
        mk80_d = [r for r in rows if r[1]["r80"] >= 0.10]
        mk80_s = [r for r in rows if r[2]["r80"] >= 0.10]
        pd_d = [r for r in rows if r[1]["called"]]
        pd_s = [r for r in rows if r[2]["called"]]
        out_g = {
            "n_paired": len(rows),
            "dmso_mk80": len(mk80_d),
            "stm_mk80": len(mk80_s),
            "dmso_pd": len(pd_d),
            "stm_pd": len(pd_s),
        }
        if mk80_d:
            gd = np.array([r[1]["r80"] for r in mk80_d])
            gs = np.array([r[2]["r80"] for r in mk80_d])
            van = int((gs < 0.10).sum())
            pd_rej = int(sum(1 for r in mk80_d if not r[1]["called"]))
            wp = float(wilcoxon(gd, gs).pvalue) if len(gd) >= 5 else 1.0
            out_g.update({
                "ghost_vanished_in_stm": van,
                "ghost_vanished_pct": round(100.0 * van / len(mk80_d), 2),
                "ghost_mean_r80_dmso": round(float(gd.mean()), 4),
                "ghost_mean_r80_stm": round(float(gs.mean()), 4),
                "ghost_rel_drop_pct": round(float(100.0 * (1.0 - gs.mean() / max(gd.mean(), 1e-9))), 2),
                "ghost_wilcoxon_p": wp,
                "pd_preemptive_rejected_in_dmso": pd_rej,
                "pd_preemptive_rejected_pct": round(100.0 * pd_rej / len(mk80_d), 2),
            })
        # Dose-response delta_m6A vs delta_mod across sites with anchor in both arms
        ba = [r for r in rows if r[4] is not None and r[1]["r80"] >= 0.05]
        if len(ba) >= 10:
            dm6 = np.array([r[4]["r80"] - r[3]["r80"] for r in ba])
            dnb = np.array([r[2]["r80"] - r[1]["r80"] for r in ba])
            pr_r, pr_p = pearsonr(dm6, dnb)
            sp_r, sp_p = spearmanr(dm6, dnb)
            out_g["dose_response_ge5pct"] = {
                "n": len(ba),
                "pearson_r": round(float(pr_r), 4), "pearson_p": float(pr_p),
                "spearman_rho": round(float(sp_r), 4), "spearman_p": float(sp_p),
            }
        return out_g

    # Top (channel, d) hotspots where dmso_mk80 >= 3
    hotspots = {}
    for (cname, d), rows in sorted(all_neigh_by_ch_d.items()):
        wrapped = [(d, a, b, ad, as_) for (a, b, ad, as_) in rows]
        s_g = summarize_neighbor_group(wrapped)
        if s_g.get("dmso_mk80", 0) >= 2:
            hotspots[f"{cname}_d={d:+d}"] = s_g

    # Spatial specificity control: distant (|d|>4) 2'-O-Me calls in DMSO vs STM2457
    dist_mk80_d = [(a, b) for a, b in ome_distant_paired if a["r80"] >= 0.10]
    dist_out = {
        "n_paired_distant_2ome": len(ome_distant_paired),
        "dmso_mk80": len(dist_mk80_d),
        "stm_mk80": sum(1 for _, b in ome_distant_paired if b["r80"] >= 0.10),
        "dmso_pd": sum(1 for a, _ in ome_distant_paired if a["called"]),
        "stm_pd": sum(1 for _, b in ome_distant_paired if b["called"]),
    }
    if dist_mk80_d:
        dd = np.array([a["r80"] for a, _ in dist_mk80_d])
        ds = np.array([b["r80"] for _, b in dist_mk80_d])
        dist_out.update({
            "mean_r80_dmso": round(float(dd.mean()), 4),
            "mean_r80_stm": round(float(ds.mean()), 4),
            "rel_change_pct": round(float(100.0 * (ds.mean() - dd.mean()) / max(dd.mean(), 1e-9)), 2),
        })
        if ome_neigh_pooled:
            near_mk80 = [r for r in ome_neigh_pooled if r[1]["r80"] >= 0.10]
            if near_mk80:
                d_near = np.array([r[2]["r80"] - r[1]["r80"] for r in near_mk80])
                d_dist = ds - dd
                dist_out["mwu_near_drop_vs_distant_p"] = float(mannwhitneyu(d_near, d_dist, alternative="less").pvalue)
                dist_out["mean_delta_near_2ome"] = round(float(d_near.mean()), 4)
                dist_out["mean_delta_distant_2ome"] = round(float(d_dist.mean()), 4)

    return {
        "mode": label,
        "positive_control_m6A_DRACH": summarize_m6a(m6a_drach_paired),
        "positive_control_m6A_GLORI": summarize_m6a(m6a_glori_paired),
        "causal_drach_p1_m5C_ghosts": dp1,
        "causal_all_non_m6A_neighbors_d4": summarize_neighbor_group(all_neigh_pooled),
        "causal_2ome_neighbors_d4": summarize_neighbor_group(ome_neigh_pooled),
        "spatial_control_distant_2ome": dist_out,
        "causal_hotspots_by_ch_d": hotspots,
        "true_ubsseq_m5C_invariance": ubs_out,
        "nsun2_grich_m5C_invariance": nsun2_out,
        "bidseq_pseU_invariance": bid_out,
    }


def main():
    dmso_bam = sys.argv[1]
    stm_bam = sys.argv[2]
    ref_fa = sys.argv[3]
    out_json = sys.argv[4]

    t0 = time.time()
    print(f"=== Loading reference {ref_fa} (standard chroms only) ===", flush=True)
    all_refs = load_fasta_dict(ref_fa)
    refs = {k: v for k, v in all_refs.items() if k in set(STD_CHROMS)}
    del all_refs
    print(f"  Loaded {len(refs)} standard chroms in {time.time()-t0:.1f}s", flush=True)

    truth_maps = load_all_truth()

    report = {
        "dmso_bam": os.path.basename(dmso_bam),
        "stm_bam": os.path.basename(stm_bam),
        "modes": {},
    }

    for prior_free in (False, True):
        mlbl = "prior_free" if prior_free else "synthetic_priors"
        print(f"\n================ MODE: {mlbl.upper()} ================", flush=True)
        dmso_s, dmso_nr, dmso_cis = run_bam_all_chroms(dmso_bam, refs, prior_free=prior_free)
        stm_s, stm_nr, stm_cis = run_bam_all_chroms(stm_bam, refs, prior_free=prior_free)

        dmso_truth = eval_single_arm_truth(dmso_s, truth_maps, f"DMSO-{mlbl}")
        stm_truth = eval_single_arm_truth(stm_s, truth_maps, f"STM2457-{mlbl}")
        causal = eval_causal_pair(dmso_s, stm_s, refs, truth_maps, mlbl)

        report["modes"][mlbl] = {
            "dmso_reads": dmso_nr, "dmso_cis": dmso_cis,
            "stm_reads": stm_nr, "stm_cis": stm_cis,
            "dmso_truth": dmso_truth,
            "stm_truth": stm_truth,
            "causal_analysis": causal,
        }
        print(json.dumps(causal, indent=2), flush=True)

    with open(out_json, "w") as f:
        json.dump(report, f, indent=2)
    print(f"\nALL DONE in {time.time()-t0:.1f}s -> {out_json}", flush=True)


if __name__ == "__main__":
    main()
