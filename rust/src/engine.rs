//! High-performance single-chromosome PhasedDeconv pileup engine.
//! Numerically faithful to phaseddeconv/bam_engine.py v1.0.0.

use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};

use crate::bam::{comp_base, get_transcript_5mer, parse_mm_ml_spec, BamRecord};
use crate::stats::{
    bh_fdr, bimodal_sharpness_pval, discrete_bh_qvals, fisher_exact_2x2_pval,
    fit_kleinman_betabinom_em, kmer5_to_idx, mod_key_to_idx, score_site, CalibrationPriors,
    PhasedDeconvConfig, MOD_CANON, MOD_NAMES,
};

/// Fast deterministic FxHasher (zero external crates).
#[derive(Default)]
pub struct FxHasher {
    hash: u64,
}
impl Hasher for FxHasher {
    #[inline]
    fn finish(&self) -> u64 {
        self.hash
    }
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.hash = (self.hash.rotate_left(5) ^ (b as u64)).wrapping_mul(0x517cc1b727220a95);
        }
    }
    #[inline]
    fn write_u64(&mut self, i: u64) {
        self.hash = (self.hash.rotate_left(5) ^ i).wrapping_mul(0x517cc1b727220a95);
    }
    #[inline]
    fn write_usize(&mut self, i: usize) {
        self.write_u64(i as u64);
    }
}
pub type FxMap<K, V> = HashMap<K, V, BuildHasherDefault<FxHasher>>;
pub type FxSet<K> = HashSet<K, BuildHasherDefault<FxHasher>>;

#[inline]
fn key2(rp: usize, is_rev: bool) -> u64 {
    ((rp as u64) << 1) | (is_rev as u64)
}

#[inline]
fn key3(rp: usize, is_rev: bool, ch: usize) -> u64 {
    ((rp as u64) << 4) | ((is_rev as u64) << 3) | (ch as u64)
}

#[inline]
fn exons_cover_pos(exons: &[(usize, usize)], pos: usize) -> bool {
    for &(a, b) in exons {
        if a <= pos && pos < b {
            return true;
        }
        if a > pos {
            return false;
        }
    }
    false
}

pub struct SiteResult {
    pub chrom: String,
    pub pos: usize,
    pub strand: char,
    pub ch: usize,
    pub cov: usize,
    pub pi_called: f64,
    pub pi_unshrunk: f64,
    pub r80: f64,
    pub r98: f64,
    pub p_phased: f64,
    pub p_shape: f64,
    pub p_iut: f64,
    pub q_iut: f64,
    pub rank_score: f64,
    pub has_nb: bool,
    pub cigar_err: f64,
    pub ood_warn: bool,
    pub called: bool,
    pub excess_pk: f64,
}

pub struct CisPair {
    pub chrom: String,
    pub strand: char,
    pub pos1: usize,
    pub mod1: &'static str,
    pub pos2: usize,
    pub mod2: &'static str,
    pub dist: usize,
    pub n_shared: usize,
    pub c00: usize,
    pub c01: usize,
    pub c10: usize,
    pub c11: usize,
    pub odds_ratio: f64,
    pub fisher_p: f64,
    pub q_fisher: f64,
}

struct CompactRead {
    is_rev: bool,
    exons: Vec<(usize, usize)>,
    /// Compact per-read calls: sorted by (rp, ch) -> ml
    rc: Vec<(usize, u8, u8)>,
}

impl CompactRead {
    #[inline]
    fn get_ml(&self, rp: usize, ch: usize) -> u8 {
        let ch8 = ch as u8;
        match self.rc.binary_search_by_key(&(rp, ch8), |&(p, c, _)| (p, c)) {
            Ok(i) => self.rc[i].2,
            Err(_) => 0,
        }
    }
}

pub fn run_chrom_pileup(
    records: &[BamRecord],
    ref_seq: &[u8],
    chrom_name: &str,
    priors_in: Option<&CalibrationPriors>,
    cfg: &PhasedDeconvConfig,
) -> (Vec<SiteResult>, Vec<CisPair>, usize) {
    let ti = cfg.peak_thresh_idx;
    let pk_ml: u8 = priors_in
        .map(|p| p.ml_thresh[ti])
        .unwrap_or(if ti == 5 { 250 } else { 242 });

    let mut cov_aligned: FxMap<u64, usize> = FxMap::default();
    let mut mm_cnt: FxMap<u64, usize> = FxMap::default();
    let mut del_cnt: FxMap<u64, usize> = FxMap::default();
    let mut fail80: FxMap<u64, usize> = FxMap::default();

    let mut h50: FxMap<u64, usize> = FxMap::default();
    let mut h80: FxMap<u64, usize> = FxMap::default();
    let mut h95: FxMap<u64, usize> = FxMap::default();
    let mut h98: FxMap<u64, usize> = FxMap::default();

    let mut reads_store: Vec<CompactRead> = Vec::with_capacity(records.len());
    let ref_len = ref_seq.len();

    let mut q2r: Vec<i32> = Vec::new();
    let mut emitted_rp: FxMap<usize, (u32, u8, u8)> = FxMap::default();

    for rec in records {
        let is_rev = (rec.flag & 16) != 0;
        let qlen = rec.seq.len();
        q2r.clear();
        q2r.resize(qlen, -1);
        let mut exons: Vec<(usize, usize)> = Vec::with_capacity(rec.cigar.len());

        let mut r = rec.pos.max(0) as usize;
        let mut q = 0usize;
        for &(op, length_u) in &rec.cigar {
            let length = length_u as usize;
            match op {
                0 | 7 | 8 => {
                    let r_end = (r + length).min(ref_len);
                    if r < r_end {
                        exons.push((r, r_end));
                        for k in 0..(r_end - r) {
                            let rp = r + k;
                            let qp = q + k;
                            if qp < qlen {
                                q2r[qp] = rp as i32;
                                let k2 = key2(rp, is_rev);
                                *cov_aligned.entry(k2).or_insert(0) += 1;
                                if rec.seq[qp] != ref_seq[rp] {
                                    *mm_cnt.entry(k2).or_insert(0) += 1;
                                }
                            }
                        }
                    }
                    r += length;
                    q += length;
                }
                1 | 4 => q += length,
                2 => {
                    let dl = length.min(ref_len.saturating_sub(r));
                    for k in 0..dl {
                        let k2 = key2(r + k, is_rev);
                        *del_cnt.entry(k2).or_insert(0) += 1;
                    }
                    r += length;
                }
                3 => r += length,
                _ => {}
            }
        }

        emitted_rp.clear();
        let mut rc_vec: Vec<(usize, u8, u8)> = Vec::new();
        if let (Some(mm), Some(ml)) = (&rec.mm_str, &rec.ml_bytes) {
            let calls = parse_mm_ml_spec(&rec.seq, mm, ml, is_rev);
            for (_cb_raw, mkey, qp, ml_v) in calls {
                let ch = match mod_key_to_idx(&mkey) {
                    Some(c) => c,
                    None => continue,
                };
                if qp >= qlen {
                    continue;
                }
                let rp_i = q2r[qp];
                if rp_i < 0 {
                    continue;
                }
                let rp = rp_i as usize;
                let cb = MOD_CANON[ch];
                let e = emitted_rp.entry(rp).or_insert((0, 0, cb));
                e.0 += ml_v as u32;
                if ml_v > e.1 {
                    e.1 = ml_v;
                }
                if ml_v < 128 {
                    continue;
                }
                rc_vec.push((rp, ch as u8, ml_v));
                let k3 = key3(rp, is_rev, ch);
                *h50.entry(k3).or_insert(0) += 1;
                if ml_v >= 204 {
                    *h80.entry(k3).or_insert(0) += 1;
                    if ml_v >= 242 {
                        *h95.entry(k3).or_insert(0) += 1;
                        if ml_v >= 250 {
                            *h98.entry(k3).or_insert(0) += 1;
                        }
                    }
                }
            }
        }
        rc_vec.sort_unstable_by_key(|&(p, c, _)| (p, c));

        for (&rp, &(sum_ml, best_ml, cb)) in &emitted_rp {
            let mut rb = ref_seq[rp];
            if is_rev {
                rb = comp_base(rb);
            }
            if rb != cb {
                continue;
            }
            let p_canon = 255u32.saturating_sub(sum_ml) as u8;
            let win_ml = best_ml.max(p_canon);
            if win_ml < 204 {
                *fail80.entry(key2(rp, is_rev)).or_insert(0) += 1;
            }
        }

        reads_store.push(CompactRead {
            is_rev,
            exons,
            rc: rc_vec,
        });
    }

    let n_reads = reads_store.len();
    let h_pk = if ti == 5 { &h98 } else { &h95 };

    // Self-calibrate priors if prior_free or no synthetic priors given
    let owned_priors;
    let priors: &CalibrationPriors = if cfg.prior_free || priors_in.is_none() {
        let mut emp_b0_50 = [0.0_f64; 8];
        let mut emp_b0_pk = [0.0_f64; 8];
        for ch in 0..8 {
            let canon = MOD_CANON[ch];
            let mut r50s: Vec<f64> = Vec::new();
            let mut rpks: Vec<f64> = Vec::new();
            for (&k2, &c) in &cov_aligned {
                if c < cfg.min_cov {
                    continue;
                }
                let rp = (k2 >> 1) as usize;
                let is_rev = (k2 & 1) != 0;
                let b = if is_rev { comp_base(ref_seq[rp]) } else { ref_seq[rp] };
                if b != canon {
                    continue;
                }
                let k3 = key3(rp, is_rev, ch);
                let cf = c as f64;
                r50s.push((*h50.get(&k3).unwrap_or(&0) as f64) / cf);
                rpks.push((*h_pk.get(&k3).unwrap_or(&0) as f64) / cf);
            }
            if !r50s.is_empty() {
                r50s.sort_by(|a, b| a.total_cmp(b));
                rpks.sort_by(|a, b| a.total_cmp(b));
                let cut = ((0.90 * (r50s.len() as f64)) as usize).max(1);
                emp_b0_50[ch] = r50s[..cut].iter().sum::<f64>() / (cut as f64);
                emp_b0_pk[ch] = rpks[..cut].iter().sum::<f64>() / (cut as f64);
            }
        }
        owned_priors = CalibrationPriors::self_calibrate_from_bam(&emp_b0_50, &emp_b0_pk, ti);
        &owned_priors
    } else {
        priors_in.unwrap()
    };

    // Active mod positions for short dense contig clean-subset selection
    let mut active_mod_pos: FxSet<u64> = FxSet::default();
    for (&k3, &n80_v) in &h80 {
        let rp = (k3 >> 4) as usize;
        let is_rev = ((k3 >> 3) & 1) != 0;
        let k2 = key2(rp, is_rev);
        let c_v = *cov_aligned.get(&k2).unwrap_or(&0);
        if c_v >= cfg.min_cov && ((n80_v as f64) / (c_v as f64)) >= 0.15 {
            active_mod_pos.insert(k2);
        }
    }

    // Fit non-truncated 2-component Kleinman BB-EM null per channel
    let mut bb_params_by_ch = [(1.0_f64, 24.0_f64); 8];
    let mut ks_all: [Vec<usize>; 8] = Default::default();
    let mut ns_all: [Vec<usize>; 8] = Default::default();
    let mut ks_clean: [Vec<usize>; 8] = Default::default();
    let mut ns_clean: [Vec<usize>; 8] = Default::default();

    for (&k3, &n50_v) in &h50 {
        if n50_v < 5 {
            continue;
        }
        let rp = (k3 >> 4) as usize;
        let is_rev = ((k3 >> 3) & 1) != 0;
        let ch = (k3 & 7) as usize;
        let k2 = key2(rp, is_rev);
        let c_v = *cov_aligned.get(&k2).unwrap_or(&0);
        if c_v < cfg.min_cov {
            continue;
        }
        let npk_v = *h_pk.get(&k3).unwrap_or(&0);
        ks_all[ch].push(npk_v);
        ns_all[ch].push(n50_v);
        let r80_v = (*h80.get(&k3).unwrap_or(&0) as f64) / (c_v as f64);
        if r80_v < 0.10 {
            let mut near_active = false;
            for d_off in -2isize..=2isize {
                let p2 = (rp as isize) + d_off;
                if p2 >= 0 && active_mod_pos.contains(&key2(p2 as usize, is_rev)) {
                    near_active = true;
                    break;
                }
            }
            if !near_active {
                ks_clean[ch].push(npk_v);
                ns_clean[ch].push(n50_v);
            }
        }
    }

    for ch in 0..8 {
        let is_short_dense = ns_all[ch].len() < cfg.short_contig_max_sites;
        let (use_ks, use_ns) = if is_short_dense && ns_clean[ch].len() >= 30 {
            (&ks_clean[ch], &ns_clean[ch])
        } else {
            (&ks_all[ch], &ns_all[ch])
        };
        let mu_cap = if cfg.prior_free {
            0.25
        } else if ti == 5 {
            priors.q0_98[ch]
        } else {
            priors.q0_95[ch]
        };
        let rho_cap = if is_short_dense {
            cfg.short_contig_rho_max
        } else {
            0.20
        };
        bb_params_by_ch[ch] = fit_kleinman_betabinom_em(use_ks, use_ns, 8, mu_cap, rho_cap);
    }

    // Precompute strictly neighbor-only sharp active neighbors
    let mut sharp_nbs_at_pos: FxMap<u64, Vec<usize>> = FxMap::default();
    for (&k3, &n80_nb) in &h80 {
        let p_nb = (k3 >> 4) as usize;
        let is_rev_nb = ((k3 >> 3) & 1) != 0;
        let ch_nb = (k3 & 7) as usize;
        let k2 = key2(p_nb, is_rev_nb);
        let c_nb = *cov_aligned.get(&k2).unwrap_or(&0);
        if c_nb < 15 {
            continue;
        }
        if ((n80_nb as f64) / (c_nb as f64)) < cfg.nb_activity_r80 {
            continue;
        }
        let n50_nb = *h50.get(&k3).unwrap_or(&0);
        let npk_nb = *h_pk.get(&k3).unwrap_or(&0);
        if n50_nb == 0 || ((npk_nb as f64) / (n50_nb as f64)) < 0.25 {
            continue;
        }
        let q0_nb = if ti == 5 { priors.q0_98[ch_nb] } else { priors.q0_95[ch_nb] };
        let (p_sh_nb, _) = bimodal_sharpness_pval(npk_nb, n50_nb, q0_nb, Some(bb_params_by_ch[ch_nb]));
        if p_sh_nb <= 0.05 {
            sharp_nbs_at_pos.entry(k2).or_default().push(ch_nb);
        }
    }

    // Hot sites needing exact read index (npk >= 1 & cov >= min_cov)
    let mut hot_fwd: Vec<usize> = Vec::new();
    let mut hot_rev: Vec<usize> = Vec::new();
    let mut hot_seen: FxSet<u64> = FxSet::default();
    for (&k3, &npk_v) in h_pk {
        if npk_v < 1 {
            continue;
        }
        let rp = (k3 >> 4) as usize;
        let is_rev = ((k3 >> 3) & 1) != 0;
        let k2 = key2(rp, is_rev);
        if *cov_aligned.get(&k2).unwrap_or(&0) >= cfg.min_cov && hot_seen.insert(k2) {
            if is_rev {
                hot_rev.push(rp);
            } else {
                hot_fwd.push(rp);
            }
        }
    }
    hot_fwd.sort_unstable();
    hot_rev.sort_unstable();

    let mut site_to_reads: FxMap<u64, Vec<usize>> = FxMap::default();
    for (ridx, rd) in reads_store.iter().enumerate() {
        let arr = if rd.is_rev { &hot_rev } else { &hot_fwd };
        if arr.is_empty() {
            continue;
        }
        for &(a, b) in &rd.exons {
            let i0 = arr.partition_point(|&p| p < a);
            let i1 = arr.partition_point(|&p| p < b);
            for &rp in &arr[i0..i1] {
                site_to_reads.entry(key2(rp, rd.is_rev)).or_default().push(ridx);
            }
        }
    }

    // Collect and sort all covered positions deterministically by (pos, is_rev)
    let mut covered_keys: Vec<(usize, bool, usize)> = cov_aligned
        .iter()
        .filter_map(|(&k2, &cov)| {
            if cov >= cfg.min_cov {
                Some(((k2 >> 1) as usize, (k2 & 1) != 0, cov))
            } else {
                None
            }
        })
        .collect();
    covered_keys.sort_unstable_by_key(|&(rp, rev, _)| (rp, rev));

    let mut site_results: Vec<SiteResult> = Vec::new();
    let mut p_iut_by_ch: [Vec<f64>; 8] = Default::default();
    let mut n50_eff_by_ch: [Vec<usize>; 8] = Default::default();
    let mut has_nb_by_ch: [Vec<bool>; 8] = Default::default();
    let mut idxs_by_ch: [Vec<usize>; 8] = Default::default();

    let mut active_nbs: Vec<(usize, usize, f64)> = Vec::new();
    let mut nb_positions: Vec<usize> = Vec::new();

    for (rp, is_rev, cov) in covered_keys {
        let k5 = get_transcript_5mer(ref_seq, rp, is_rev);
        let kidx_i = kmer5_to_idx(&k5);
        if kidx_i < 0 {
            continue;
        }
        let kidx = kidx_i as usize;
        let center_b = k5[2];
        let strand = if is_rev { '-' } else { '+' };
        let k2 = key2(rp, is_rev);
        let dels = *del_cnt.get(&k2).unwrap_or(&0);
        let mms = *mm_cnt.get(&k2).unwrap_or(&0);
        let cigar_err = ((mms + dels) as f64) / ((cov + dels).max(1) as f64);
        let ood_warn = cigar_err >= cfg.ood_cigar_err;
        let n_valid_80 = cov.saturating_sub(*fail80.get(&k2).unwrap_or(&0)).max(1);
        let step: isize = if is_rev { -1 } else { 1 };

        for ch in 0..8 {
            if MOD_CANON[ch] != center_b {
                continue;
            }
            let k3 = key3(rp, is_rev, ch);
            let n50 = *h50.get(&k3).unwrap_or(&0);
            let n80 = *h80.get(&k3).unwrap_or(&0);
            let n95 = *h95.get(&k3).unwrap_or(&0);
            let n98 = *h98.get(&k3).unwrap_or(&0);
            let npk = if ti == 5 { n98 } else { n95 };

            let r80 = (n80 as f64) / (cov as f64);
            let r98 = (n98 as f64) / (cov as f64);

            active_nbs.clear();
            for off_nb in [-2isize, -1, 1, 2] {
                let p_nb_i = (rp as isize) + off_nb * step;
                if p_nb_i < 0 {
                    continue;
                }
                let p_nb = p_nb_i as usize;
                if let Some(nb_chs) = sharp_nbs_at_pos.get(&key2(p_nb, is_rev)) {
                    let d_idx = ((-off_nb) + 4) as usize;
                    for &ch_nb in nb_chs {
                        let bp95_pk = priors.get_bleed_p95(ch_nb, ch, d_idx, ti);
                        active_nbs.push((p_nb, ch_nb, bp95_pk));
                    }
                }
            }

            if npk == 0 {
                let pi_u = ((n80 as f64) / (n_valid_80 as f64)).clamp(0.0, 1.0);
                let has_nb_anc = !active_nbs.is_empty();
                let idx_pos = site_results.len();
                site_results.push(SiteResult {
                    chrom: chrom_name.to_string(),
                    pos: rp,
                    strand,
                    ch,
                    cov,
                    pi_called: 0.0,
                    pi_unshrunk: pi_u,
                    r80,
                    r98,
                    p_phased: 1.0,
                    p_shape: 1.0,
                    p_iut: 1.0,
                    q_iut: 1.0,
                    rank_score: -1.0,
                    has_nb: has_nb_anc,
                    cigar_err,
                    ood_warn,
                    called: false,
                    excess_pk: 0.0,
                });
                p_iut_by_ch[ch].push(1.0);
                n50_eff_by_ch[ch].push(n50);
                has_nb_by_ch[ch].push(has_nb_anc);
                idxs_by_ch[ch].push(idx_pos);
                continue;
            }

            let mut k0_pk = 0usize;
            let mut n0 = 0usize;
            let mut k1_pk = 0usize;
            let mut n1 = 0usize;
            let mut k0_50 = 0usize;
            let mut k0_80 = 0usize;
            let mut has_nb = false;
            let mut bp95_pk_sum = 0.0_f64;

            if !active_nbs.is_empty() {
                if let Some(rids) = site_to_reads.get(&k2) {
                    nb_positions.clear();
                    bp95_pk_sum = 0.0;
                    for &(p_nb, _, bp) in &active_nbs {
                        bp95_pk_sum += bp;
                        if !nb_positions.contains(&p_nb) {
                            nb_positions.push(p_nb);
                        }
                    }
                    nb_positions.sort_unstable();
                    for &ridx in rids {
                        let rd = &reads_store[ridx];
                        let nb_on = active_nbs
                            .iter()
                            .any(|&(p_nb, ch_nb, _)| rd.get_ml(p_nb, ch_nb) >= cfg.nb_read_ml);
                        let q_self = rd.get_ml(rp, ch);
                        if nb_on {
                            n1 += 1;
                            if q_self >= pk_ml {
                                k1_pk += 1;
                            }
                        } else {
                            if !nb_positions.iter().all(|&p_nb| exons_cover_pos(&rd.exons, p_nb)) {
                                continue;
                            }
                            n0 += 1;
                            if q_self >= 128 {
                                k0_50 += 1;
                                if q_self >= 204 {
                                    k0_80 += 1;
                                    if q_self >= pk_ml {
                                        k0_pk += 1;
                                    }
                                }
                            }
                        }
                    }
                    has_nb = (n0 + n1) >= cfg.min_cov && n1 > 0;
                }
            }

            let r_conf80_clean = if has_nb && n0 >= cfg.min_cov {
                let k0_ambig = k0_50 - k0_80;
                (k0_80 as f64) / (n0.saturating_sub(k0_ambig).max(1) as f64)
            } else {
                (n80 as f64) / (n_valid_80 as f64)
            };

            let sc = score_site(
                ch,
                kidx,
                cov,
                n50,
                npk,
                k0_pk,
                n0,
                k1_pk,
                n1,
                k0_50,
                has_nb,
                bp95_pk_sum,
                priors,
                cfg,
                Some(bb_params_by_ch[ch]),
                Some(r_conf80_clean),
            );
            let idx_pos = site_results.len();
            site_results.push(SiteResult {
                chrom: chrom_name.to_string(),
                pos: rp,
                strand,
                ch,
                cov,
                pi_called: 0.0,
                pi_unshrunk: sc.pi_unshrunk,
                r80,
                r98,
                p_phased: sc.p_phased,
                p_shape: sc.p_shape,
                p_iut: sc.p_iut,
                q_iut: 1.0,
                rank_score: sc.rank_score,
                has_nb,
                cigar_err,
                ood_warn,
                called: false,
                excess_pk: sc.excess_pk,
            });
            p_iut_by_ch[ch].push(sc.p_iut);
            n50_eff_by_ch[ch].push(sc.n50_eff);
            has_nb_by_ch[ch].push(has_nb);
            idxs_by_ch[ch].push(idx_pos);
        }
    }

    // Exact 1-Stage DDR (2018) DBH-SD per channel
    let mut called_fwd: Vec<(usize, usize)> = Vec::new();
    let mut called_rev: Vec<(usize, usize)> = Vec::new();
    for ch in 0..8 {
        if idxs_by_ch[ch].is_empty() {
            continue;
        }
        let (a0, b0) = bb_params_by_ch[ch];
        let q_iut = discrete_bh_qvals(
            &p_iut_by_ch[ch],
            &n50_eff_by_ch[ch],
            &has_nb_by_ch[ch],
            a0,
            b0,
            true,
        );
        for (&idx_pos, &qi) in idxs_by_ch[ch].iter().zip(q_iut.iter()) {
            let r = &mut site_results[idx_pos];
            r.q_iut = qi;
            let is_called = qi <= cfg.fdr_alpha && r.excess_pk >= cfg.min_stoich;
            r.called = is_called;
            r.pi_called = if is_called { r.pi_unshrunk } else { 0.0 };
            if is_called {
                if r.strand == '-' {
                    called_rev.push((r.pos, r.ch));
                } else {
                    called_fwd.push((r.pos, r.ch));
                }
            }
        }
    }

    // Single-molecule cis co-modification pairs
    let mut cis_pairs: Vec<CisPair> = Vec::new();
    for (st, is_rev, cl) in [('+', false, &mut called_fwd), ('-', true, &mut called_rev)] {
        cl.sort_unstable();
        for i in 0..cl.len() {
            let (p1, c1) = cl[i];
            for j in (i + 1)..cl.len() {
                let (p2, c2) = cl[j];
                let dist = p2 - p1;
                if (dist as i32) > cfg.cis_max_dist {
                    break;
                }
                if dist == 0 {
                    continue;
                }
                let r1 = match site_to_reads.get(&key2(p1, is_rev)) {
                    Some(v) => v,
                    None => continue,
                };
                let r2 = match site_to_reads.get(&key2(p2, is_rev)) {
                    Some(v) => v,
                    None => continue,
                };
                // r1 and r2 are strictly sorted ridx lists -> O(|r1| + |r2|) two-pointer intersection!
                let mut a_i = 0usize;
                let mut b_i = 0usize;
                let mut n_sh = 0usize;
                let mut c00 = 0usize;
                let mut c01 = 0usize;
                let mut c10 = 0usize;
                let mut c11 = 0usize;
                while a_i < r1.len() && b_i < r2.len() {
                    let ra = r1[a_i];
                    let rb = r2[b_i];
                    if ra == rb {
                        n_sh += 1;
                        let rd = &reads_store[ra];
                        let on1 = rd.get_ml(p1, c1) >= pk_ml;
                        let on2 = rd.get_ml(p2, c2) >= pk_ml;
                        match (on1, on2) {
                            (true, true) => c11 += 1,
                            (true, false) => c10 += 1,
                            (false, true) => c01 += 1,
                            (false, false) => c00 += 1,
                        }
                        a_i += 1;
                        b_i += 1;
                    } else if ra < rb {
                        a_i += 1;
                    } else {
                        b_i += 1;
                    }
                }
                if n_sh < cfg.min_cov {
                    continue;
                }
                let (fp, oratio) = fisher_exact_2x2_pval(c00, c01, c10, c11);
                cis_pairs.push(CisPair {
                    chrom: chrom_name.to_string(),
                    strand: st,
                    pos1: p1,
                    mod1: MOD_NAMES[c1],
                    pos2: p2,
                    mod2: MOD_NAMES[c2],
                    dist,
                    n_shared: n_sh,
                    c00,
                    c01,
                    c10,
                    c11,
                    odds_ratio: (oratio * 1000.0).round() / 1000.0,
                    fisher_p: fp,
                    q_fisher: 1.0,
                });
            }
        }
    }
    if !cis_pairs.is_empty() {
        let fps: Vec<f64> = cis_pairs.iter().map(|p| p.fisher_p).collect();
        let q_cis = bh_fdr(&fps);
        for (p, qv) in cis_pairs.iter_mut().zip(q_cis.into_iter()) {
            p.q_fisher = qv;
        }
    }

    (site_results, cis_pairs, n_reads)
}
