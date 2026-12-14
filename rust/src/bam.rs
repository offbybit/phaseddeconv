//! 100% safe zero-crate streaming BGZF/BAM, FASTA (.fa / .fa.gz), NPZ priors, and SAMtags MM/ML parser.
//! Uses pure-Rust RFC 1951/1952 inflate (zero libz / zero DLL dependencies on Linux, macOS, Windows).

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};

use crate::inflate::{decompress_gzip_file, inflate_raw};
use crate::stats::CalibrationPriors;

#[inline]
pub fn comp_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' => b'A',
        _ => b'N',
    }
}

/// Load plain or .gz FASTA into {chrom_name: UPPERCASE ASCII bytes}.
pub fn load_fasta_dict(path: &str) -> Result<HashMap<String, Vec<u8>>, String> {
    let mut seqs = HashMap::new();
    let parse_lines = |reader: &mut dyn BufRead, seqs: &mut HashMap<String, Vec<u8>>| -> Result<(), String> {
        let mut line = String::new();
        let mut name: Option<String> = None;
        let mut buf: Vec<u8> = Vec::new();
        loop {
            line.clear();
            let n = reader.read_line(&mut line).map_err(|e| e.to_string())?;
            if n == 0 {
                break;
            }
            let s = line.trim();
            if s.is_empty() {
                continue;
            }
            if let Some(rest) = s.strip_prefix('>') {
                if let Some(prev) = name.take() {
                    seqs.insert(prev, std::mem::take(&mut buf));
                }
                let cname = rest.split_whitespace().next().unwrap_or("").to_string();
                name = Some(cname);
            } else {
                buf.extend(s.bytes().map(|b| b.to_ascii_uppercase()));
            }
        }
        if let Some(prev) = name {
            seqs.insert(prev, buf);
        }
        Ok(())
    };

    if path.ends_with(".gz") {
        let raw = decompress_gzip_file(path)?;
        let mut cursor = std::io::Cursor::new(raw);
        parse_lines(&mut cursor, &mut seqs)?;
    } else {
        let f = File::open(path).map_err(|e| format!("Failed to open FASTA {}: {}", path, e))?;
        let mut rdr = BufReader::with_capacity(4 << 20, f);
        parse_lines(&mut rdr, &mut seqs)?;
    }
    Ok(seqs)
}

#[inline]
pub fn get_transcript_5mer(ref_seq: &[u8], pos0: usize, is_rev: bool) -> [u8; 5] {
    if pos0 < 2 || pos0 + 3 > ref_seq.len() {
        return [b'N'; 5];
    }
    if is_rev {
        [
            comp_base(ref_seq[pos0 + 2]),
            comp_base(ref_seq[pos0 + 1]),
            comp_base(ref_seq[pos0]),
            comp_base(ref_seq[pos0 - 1]),
            comp_base(ref_seq[pos0 - 2]),
        ]
    } else {
        [
            ref_seq[pos0 - 2],
            ref_seq[pos0 - 1],
            ref_seq[pos0],
            ref_seq[pos0 + 1],
            ref_seq[pos0 + 2],
        ]
    }
}

/// Minimal zero-crate NPZ (.zip / ZIP64 of .npy) loader for synthetic priors (v6_sup_priors.npz).
pub fn load_npz_priors(path: &str) -> Result<CalibrationPriors, String> {
    let mut f = File::open(path).map_err(|e| format!("Failed to open priors {}: {}", path, e))?;
    let mut data = Vec::new();
    f.read_to_end(&mut data).map_err(|e| e.to_string())?;

    // Locate End of Central Directory (EOCD: 0x06054b50) from the end of the file
    let mut eocd_off = None;
    let search_lo = data.len().saturating_sub(65558);
    for i in (search_lo..=data.len().saturating_sub(22)).rev() {
        if u32::from_le_bytes(data[i..i + 4].try_into().unwrap()) == 0x06054b50 {
            eocd_off = Some(i);
            break;
        }
    }
    let eocd = eocd_off.ok_or_else(|| format!("Invalid NPZ/ZIP (no EOCD) in {}", path))?;
    let cd_count = u16::from_le_bytes(data[eocd + 10..eocd + 12].try_into().unwrap()) as usize;
    let cd_off = u32::from_le_bytes(data[eocd + 16..eocd + 20].try_into().unwrap()) as usize;

    let mut entries: HashMap<String, Vec<u8>> = HashMap::new();
    let mut off = cd_off;
    for _ in 0..cd_count {
        if off + 46 > data.len() {
            break;
        }
        let sig = u32::from_le_bytes(data[off..off + 4].try_into().unwrap());
        if sig != 0x02014b50 {
            break;
        }
        let method = u16::from_le_bytes(data[off + 10..off + 12].try_into().unwrap());
        let mut comp_sz = u32::from_le_bytes(data[off + 20..off + 24].try_into().unwrap()) as usize;
        let mut uncomp_sz = u32::from_le_bytes(data[off + 24..off + 28].try_into().unwrap()) as usize;
        let name_len = u16::from_le_bytes(data[off + 28..off + 30].try_into().unwrap()) as usize;
        let extra_len = u16::from_le_bytes(data[off + 30..off + 32].try_into().unwrap()) as usize;
        let comment_len = u16::from_le_bytes(data[off + 32..off + 34].try_into().unwrap()) as usize;
        let mut lfh_off = u32::from_le_bytes(data[off + 42..off + 46].try_into().unwrap()) as usize;
        let name = String::from_utf8_lossy(&data[off + 46..off + 46 + name_len]).to_string();

        // Parse ZIP64 extra field (header ID 0x0001) if any 32-bit field is sentinel 0xFFFFFFFF
        let extra = &data[off + 46 + name_len..off + 46 + name_len + extra_len];
        let mut eo = 0usize;
        while eo + 4 <= extra.len() {
            let eid = u16::from_le_bytes(extra[eo..eo + 2].try_into().unwrap());
            let esz = u16::from_le_bytes(extra[eo + 2..eo + 4].try_into().unwrap()) as usize;
            if eid == 0x0001 && eo + 4 + esz <= extra.len() {
                let mut p = eo + 4;
                if uncomp_sz == 0xFFFFFFFF && p + 8 <= eo + 4 + esz {
                    uncomp_sz = u64::from_le_bytes(extra[p..p + 8].try_into().unwrap()) as usize;
                    p += 8;
                }
                if comp_sz == 0xFFFFFFFF && p + 8 <= eo + 4 + esz {
                    comp_sz = u64::from_le_bytes(extra[p..p + 8].try_into().unwrap()) as usize;
                    p += 8;
                }
                if lfh_off == 0xFFFFFFFF && p + 8 <= eo + 4 + esz {
                    lfh_off = u64::from_le_bytes(extra[p..p + 8].try_into().unwrap()) as usize;
                }
            }
            eo += 4 + esz;
        }

        let l_name_len = u16::from_le_bytes(data[lfh_off + 26..lfh_off + 28].try_into().unwrap()) as usize;
        let l_extra_len = u16::from_le_bytes(data[lfh_off + 28..lfh_off + 30].try_into().unwrap()) as usize;
        let body_start = lfh_off + 30 + l_name_len + l_extra_len;
        let body_end = body_start + comp_sz;
        let payload = if method == 0 {
            data[body_start..body_end].to_vec()
        } else if method == 8 {
            inflate_raw(&data[body_start..body_end], uncomp_sz)?
        } else {
            return Err(format!("Unsupported ZIP method {} in {}", method, path));
        };
        entries.insert(name, payload);
        off += 46 + name_len + extra_len + comment_len;
    }

    let parse_npy_f64 = |name: &str| -> Result<Vec<f64>, String> {
        let raw = entries
            .get(name)
            .ok_or_else(|| format!("Missing {} in {}", name, path))?;
        if raw.len() < 10 || &raw[..6] != b"\x93NUMPY" {
            return Err(format!("Invalid .npy header for {}", name));
        }
        let v_maj = raw[6];
        let hdr_len = if v_maj == 1 {
            u16::from_le_bytes(raw[8..10].try_into().unwrap()) as usize + 10
        } else {
            u32::from_le_bytes(raw[8..12].try_into().unwrap()) as usize + 12
        };
        let hdr_str = std::str::from_utf8(&raw[if v_maj == 1 { 10 } else { 12 }..hdr_len]).unwrap_or("");
        let body = &raw[hdr_len..];
        if hdr_str.contains("<f8") {
            let mut out = Vec::with_capacity(body.len() / 8);
            for c in body.chunks_exact(8) {
                out.push(f64::from_le_bytes(c.try_into().unwrap()));
            }
            Ok(out)
        } else if hdr_str.contains("<f4") {
            let mut out = Vec::with_capacity(body.len() / 4);
            for c in body.chunks_exact(4) {
                out.push(f32::from_le_bytes(c.try_into().unwrap()) as f64);
            }
            Ok(out)
        } else {
            Err(format!("Unsupported dtype in {}: {}", name, hdr_str))
        }
    };

    let parse_npy_u8 = |name: &str| -> Result<Vec<u8>, String> {
        let raw = entries
            .get(name)
            .ok_or_else(|| format!("Missing {} in {}", name, path))?;
        let v_maj = raw[6];
        let hdr_len = if v_maj == 1 {
            u16::from_le_bytes(raw[8..10].try_into().unwrap()) as usize + 10
        } else {
            u32::from_le_bytes(raw[8..12].try_into().unwrap()) as usize + 12
        };
        let hdr_str = std::str::from_utf8(&raw[if v_maj == 1 { 10 } else { 12 }..hdr_len]).unwrap_or("");
        let body = &raw[hdr_len..];
        if hdr_str.contains("|u1") || hdr_str.contains("u1") {
            Ok(body.to_vec())
        } else if hdr_str.contains("<i8") {
            Ok(body.chunks_exact(8).map(|c| i64::from_le_bytes(c.try_into().unwrap()) as u8).collect())
        } else if hdr_str.contains("<i4") {
            Ok(body.chunks_exact(4).map(|c| i32::from_le_bytes(c.try_into().unwrap()) as u8).collect())
        } else {
            Err(format!("Unsupported ml_thresh dtype: {}", hdr_str))
        }
    };

    let b0 = parse_npy_f64("b0.npy")?;
    let bleed_p95 = parse_npy_f64("bleed_p95.npy")?;
    let q95_v = parse_npy_f64("q0_95_p95.npy")?;
    let q98_v = parse_npy_f64("q0_98_p95.npy")?;
    let ml_v = parse_npy_u8("ml_thresh.npy")?;

    let mut q0_95 = [0.20_f64; 8];
    let mut q0_98 = [0.15_f64; 8];
    let mut ml_thresh = [128u8, 179, 204, 230, 242, 250];
    for i in 0..8 {
        q0_95[i] = q95_v[i].clamp(0.08, 0.25);
        q0_98[i] = q98_v[i].clamp(0.08, 0.20);
    }
    for i in 0..6.min(ml_v.len()) {
        ml_thresh[i] = ml_v[i];
    }

    Ok(CalibrationPriors {
        b0,
        bleed_p95: Some(bleed_p95),
        q0_95,
        q0_98,
        ml_thresh,
    })
}

const BAM_SEQ_LUT: [u8; 16] = *b"=ACMGRSVTWYHKDBN";

#[derive(Clone)]
pub struct BamRecord {
    pub rid: i32,
    pub pos: i32,
    pub flag: u16,
    pub seq: Vec<u8>,
    pub cigar: Vec<(u8, u32)>,
    pub mm_str: Option<String>,
    pub ml_bytes: Option<Vec<u8>>,
}

pub struct BamReader {
    fh: File,
    raw_buf: Vec<u8>,
    raw_off: usize,
    eof: bool,
    buf: Vec<u8>,
    pb: usize,
    pub ref_names: Vec<String>,
    min_mapq: u8,
    skip_mask: u16,
}

impl BamReader {
    pub fn open(bam_path: &str, min_mapq: u8) -> Result<Self, String> {
        let fh = File::open(bam_path).map_err(|e| format!("Failed to open BAM {}: {}", bam_path, e))?;
        let mut r = Self {
            fh,
            raw_buf: Vec::with_capacity(4 << 20),
            raw_off: 0,
            eof: false,
            buf: Vec::with_capacity(2 << 20),
            pb: 0,
            ref_names: Vec::new(),
            min_mapq,
            skip_mask: 4 | 256 | 2048,
        };
        r.refill()?;
        if r.buf.len() >= 4 && &r.buf[..4] == b"BAM\x01" {
            let l_text = u32::from_le_bytes(r.buf[4..8].try_into().unwrap()) as usize;
            while r.buf.len() < 8 + l_text + 4 {
                if !r.refill()? {
                    break;
                }
            }
            let mut o = 8 + l_text;
            let n_ref = i32::from_le_bytes(r.buf[o..o + 4].try_into().unwrap()) as usize;
            o += 4;
            for _ in 0..n_ref {
                while r.buf.len() < o + 8 {
                    if !r.refill()? {
                        break;
                    }
                }
                let ln = u32::from_le_bytes(r.buf[o..o + 4].try_into().unwrap()) as usize;
                o += 4;
                while r.buf.len() < o + ln + 4 {
                    if !r.refill()? {
                        break;
                    }
                }
                let rname = String::from_utf8_lossy(&r.buf[o..o + ln - 1]).to_string();
                o += ln + 4;
                r.ref_names.push(rname);
            }
            r.pb = o;
        }
        Ok(r)
    }

    fn ensure_raw(&mut self, n_need: usize) -> Result<bool, String> {
        while self.raw_buf.len() - self.raw_off < n_need && !self.eof {
            if self.raw_off > (1 << 20) {
                self.raw_buf.drain(..self.raw_off);
                self.raw_off = 0;
            }
            let mut tmp = vec![0u8; 4 << 20];
            let n = self.fh.read(&mut tmp).map_err(|e| e.to_string())?;
            if n == 0 {
                self.eof = true;
                break;
            }
            self.raw_buf.extend_from_slice(&tmp[..n]);
        }
        Ok(self.raw_buf.len() - self.raw_off >= n_need)
    }

    fn refill(&mut self) -> Result<bool, String> {
        let start_len = self.buf.len();
        while self.buf.len() - self.pb < (1 << 20) {
            if !self.ensure_raw(18)? {
                break;
            }
            if self.raw_buf[self.raw_off] != 31 || self.raw_buf[self.raw_off + 1] != 139 {
                break;
            }
            let xlen = u16::from_le_bytes(
                self.raw_buf[self.raw_off + 10..self.raw_off + 12]
                    .try_into()
                    .unwrap(),
            ) as usize;
            if !self.ensure_raw(12 + xlen + 8)? {
                break;
            }
            let mut bsize = 0usize;
            let mut p = self.raw_off + 12;
            let xend = self.raw_off + 12 + xlen;
            while p + 4 <= xend {
                let si1 = self.raw_buf[p];
                let si2 = self.raw_buf[p + 1];
                let slen = u16::from_le_bytes(self.raw_buf[p + 2..p + 4].try_into().unwrap()) as usize;
                if si1 == 66 && si2 == 67 && p + 6 <= xend {
                    bsize = u16::from_le_bytes(self.raw_buf[p + 4..p + 6].try_into().unwrap()) as usize;
                }
                p += 4 + slen;
            }
            if bsize == 0 || !self.ensure_raw(bsize + 1)? {
                break;
            }
            let isize_hint = u32::from_le_bytes(
                self.raw_buf[self.raw_off + bsize + 1 - 4..self.raw_off + bsize + 1]
                    .try_into()
                    .unwrap(),
            ) as usize;
            let comp = &self.raw_buf[self.raw_off + 12 + xlen..self.raw_off + bsize + 1 - 8];
            let blk = inflate_raw(comp, isize_hint.max(64))?;
            self.raw_off += bsize + 1;
            self.buf.extend_from_slice(&blk);
        }
        Ok(self.buf.len() > start_len)
    }

    pub fn next_record(&mut self) -> Result<Option<BamRecord>, String> {
        loop {
            if self.buf.len() - self.pb < 4 {
                if self.pb > 0 {
                    self.buf.drain(..self.pb);
                    self.pb = 0;
                }
                self.refill()?;
                if self.buf.len() < 4 {
                    return Ok(None);
                }
            }
            let bs = u32::from_le_bytes(self.buf[self.pb..self.pb + 4].try_into().unwrap()) as usize;
            if self.buf.len() - self.pb < 4 + bs {
                if self.pb > 0 {
                    self.buf.drain(..self.pb);
                    self.pb = 0;
                }
                self.refill()?;
                if self.buf.len() < 4 + bs {
                    return Ok(None);
                }
            }
            let r0 = self.pb + 4;
            let r1 = r0 + bs;
            self.pb = r1;
            let rec = &self.buf[r0..r1];

            let rid = i32::from_le_bytes(rec[0..4].try_into().unwrap());
            let pos = i32::from_le_bytes(rec[4..8].try_into().unwrap());
            let lrn = rec[8] as usize;
            let mapq = rec[9];
            let ncg = u16::from_le_bytes(rec[12..14].try_into().unwrap()) as usize;
            let flag = u16::from_le_bytes(rec[14..16].try_into().unwrap());
            let lseq = u32::from_le_bytes(rec[16..20].try_into().unwrap()) as usize;

            if (flag & self.skip_mask) != 0 || mapq < self.min_mapq || lseq == 0 {
                continue;
            }

            let mut o = 32 + lrn;
            let mut cigar = Vec::with_capacity(ncg);
            for _ in 0..ncg {
                let c = u32::from_le_bytes(rec[o..o + 4].try_into().unwrap());
                cigar.push(((c & 0xF) as u8, c >> 4));
                o += 4;
            }
            let sb = (lseq + 1) / 2;
            let mut seq = Vec::with_capacity(lseq);
            for &b in &rec[o..o + sb] {
                seq.push(BAM_SEQ_LUT[(b >> 4) as usize]);
                if seq.len() < lseq {
                    seq.push(BAM_SEQ_LUT[(b & 0xF) as usize]);
                }
            }
            o += sb + lseq; // skip qual

            let mut mm_str: Option<String> = None;
            let mut ml_bytes: Option<Vec<u8>> = None;
            let rl = rec.len();
            while o + 3 <= rl {
                let tag = &rec[o..o + 2];
                let vt = rec[o + 2];
                o += 3;
                match vt {
                    b'A' | b'c' | b'C' => o += 1,
                    b's' | b'S' => o += 2,
                    b'i' | b'I' | b'f' => o += 4,
                    b'Z' | b'H' => {
                        let mut end = o;
                        while end < rl && rec[end] != 0 {
                            end += 1;
                        }
                        if tag == b"MM" || tag == b"Mm" {
                            mm_str = Some(String::from_utf8_lossy(&rec[o..end]).to_string());
                        }
                        o = end + 1;
                    }
                    b'B' => {
                        if o + 5 > rl {
                            break;
                        }
                        let st = rec[o];
                        let alen = u32::from_le_bytes(rec[o + 1..o + 5].try_into().unwrap()) as usize;
                        let sz = match st {
                            b'c' | b'C' => 1,
                            b's' | b'S' => 2,
                            b'i' | b'I' | b'f' => 4,
                            _ => break,
                        };
                        let a0 = o + 5;
                        let a1 = a0 + alen * sz;
                        if a1 > rl {
                            break;
                        }
                        if (tag == b"ML" || tag == b"Ml") && st == b'C' {
                            ml_bytes = Some(rec[a0..a1].to_vec());
                        }
                        o = a1;
                    }
                    _ => break,
                }
            }
            return Ok(Some(BamRecord {
                rid,
                pos,
                flag,
                seq,
                cigar,
                mm_str,
                ml_bytes,
            }));
        }
    }
}

/// SAMtags-compliant MM/ML parser returning (canon_base, mod_key_string, qpos, ml_uint8) calls.
pub fn parse_mm_ml_spec(
    seq: &[u8],
    mm_str: &str,
    ml_bytes: &[u8],
    is_reverse: bool,
) -> Vec<(u8, String, usize, u8)> {
    let seq_len = seq.len();
    let seq_fwd: Vec<u8> = if is_reverse {
        seq.iter().rev().map(|&b| comp_base(b)).collect()
    } else {
        seq.to_vec()
    };

    let mut base_positions: [Option<Vec<usize>>; 5] = [None, None, None, None, None];
    let mut out = Vec::new();
    let mut ml_idx = 0usize;
    let n_ml = ml_bytes.len();

    for entry in mm_str.split(';') {
        if entry.is_empty() {
            continue;
        }
        let mut parts = entry.split(',');
        let header = match parts.next() {
            Some(h) if h.len() >= 3 => h,
            _ => continue,
        };
        let hb = header.as_bytes();
        let canon_base = hb[0].to_ascii_uppercase();
        let mut codes_str = &header[2..];
        if let Some(stripped) = codes_str.strip_suffix('.').or_else(|| codes_str.strip_suffix('?')) {
            codes_str = stripped;
        }
        if codes_str.is_empty() {
            continue;
        }
        let codes: Vec<String> = if codes_str.bytes().all(|b| b.is_ascii_digit()) {
            vec![codes_str.to_string()]
        } else {
            codes_str.chars().map(|c| c.to_string()).collect()
        };
        let n_codes = codes.len();
        let keys: Vec<String> = codes
            .iter()
            .map(|c| format!("{}+{}", canon_base as char, c))
            .collect();

        let slot = match canon_base {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            b'N' => 4,
            _ => continue,
        };
        if base_positions[slot].is_none() {
            let v: Vec<usize> = if canon_base == b'N' {
                (0..seq_len).collect()
            } else {
                seq_fwd
                    .iter()
                    .enumerate()
                    .filter_map(|(i, &b)| if b == canon_base { Some(i) } else { None })
                    .collect()
            };
            base_positions[slot] = Some(v);
        }
        let bpos = base_positions[slot].as_ref().unwrap();
        let n_bpos = bpos.len();

        let mut b_idx: isize = -1;
        for skip_s in parts {
            if skip_s.is_empty() {
                continue;
            }
            let skip_v: isize = match skip_s.parse() {
                Ok(v) => v,
                Err(_) => continue,
            };
            b_idx += skip_v + 1;
            if b_idx < 0 || (b_idx as usize) >= n_bpos || ml_idx + n_codes > n_ml {
                ml_idx += n_codes;
                continue;
            }
            let fpos = bpos[b_idx as usize];
            let qpos = if is_reverse { seq_len - 1 - fpos } else { fpos };
            for (ci, k) in keys.iter().enumerate() {
                out.push((canon_base, k.clone(), qpos, ml_bytes[ml_idx + ci]));
            }
            ml_idx += n_codes;
        }
    }
    out
}
