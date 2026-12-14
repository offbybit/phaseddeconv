//! 100% safe, zero-crate RFC 1951 (DEFLATE) and RFC 1952 (multi-member GZIP) decompressor.
//! Enables zero-C-library, zero-DLL static builds across Linux, macOS (ARM64/x86_64), and Windows.

use std::fs::File;
use std::io::Read;

struct BitReader<'a> {
    data: &'a [u8],
    pos: usize,
    bit_buf: u64,
    bit_cnt: u32,
}

impl<'a> BitReader<'a> {
    #[inline]
    fn new(data: &'a [u8]) -> Self {
        Self {
            data,
            pos: 0,
            bit_buf: 0,
            bit_cnt: 0,
        }
    }

    #[inline]
    fn ensure(&mut self, n: u32) {
        while self.bit_cnt < n && self.pos < self.data.len() {
            self.bit_buf |= (self.data[self.pos] as u64) << self.bit_cnt;
            self.pos += 1;
            self.bit_cnt += 8;
        }
    }

    #[inline]
    fn read_bits(&mut self, n: u32) -> Result<u32, String> {
        if n == 0 {
            return Ok(0);
        }
        self.ensure(n);
        if self.bit_cnt < n {
            return Err("Unexpected EOF in DEFLATE bitstream".to_string());
        }
        let v = (self.bit_buf & ((1u64 << n) - 1)) as u32;
        self.bit_buf >>= n;
        self.bit_cnt -= n;
        Ok(v)
    }

    #[inline]
    fn align_byte(&mut self) {
        let drop = self.bit_cnt & 7;
        self.bit_buf >>= drop;
        self.bit_cnt -= drop;
    }

    fn read_u16_aligned(&mut self) -> Result<u16, String> {
        self.align_byte();
        let lo = self.read_bits(8)? as u16;
        let hi = self.read_bits(8)? as u16;
        Ok(lo | (hi << 8))
    }

    fn read_exact_aligned(&mut self, n: usize, out: &mut Vec<u8>) -> Result<(), String> {
        self.align_byte();
        let mut rem = n;
        while rem > 0 && self.bit_cnt >= 8 {
            out.push((self.bit_buf & 0xFF) as u8);
            self.bit_buf >>= 8;
            self.bit_cnt -= 8;
            rem -= 1;
        }
        if self.pos + rem > self.data.len() {
            return Err("Unexpected EOF in stored DEFLATE block".to_string());
        }
        out.extend_from_slice(&self.data[self.pos..self.pos + rem]);
        self.pos += rem;
        Ok(())
    }

    /// Total bytes consumed from `data` once aligned (for multi-member gzip).
    fn bytes_consumed(&self) -> usize {
        self.pos - ((self.bit_cnt / 8) as usize)
    }
}

const FAST_BITS: u32 = 9;
const FAST_MASK: usize = (1 << FAST_BITS) - 1;

struct HuffTable {
    /// Fast lookup table for codes <= FAST_BITS: (symbol << 5) | bit_len (0 = slow path)
    fast: Vec<u32>,
    /// Canonical decode fallback for codes > FAST_BITS
    count: [u16; 16],
    symbols: Vec<u16>,
    max_bits: u32,
}

impl HuffTable {
    fn from_lengths(lengths: &[u8]) -> Result<Self, String> {
        let mut count = [0u16; 16];
        let mut max_bits = 0u32;
        for &l in lengths {
            if l > 15 {
                return Err("Invalid Huffman code length > 15".to_string());
            }
            if l > 0 {
                count[l as usize] += 1;
                if (l as u32) > max_bits {
                    max_bits = l as u32;
                }
            }
        }
        let mut offs = [0u16; 16];
        let mut total = 0u16;
        for bits in 1..=15 {
            offs[bits] = total;
            total = total.checked_add(count[bits]).ok_or("Huffman overflow")?;
        }
        let mut symbols = vec![0u16; total as usize];
        let mut cur_offs = offs;
        for (sym, &l) in lengths.iter().enumerate() {
            if l > 0 {
                let lu = l as usize;
                symbols[cur_offs[lu] as usize] = sym as u16;
                cur_offs[lu] += 1;
            }
        }

        // Build fast table for bit lengths <= FAST_BITS
        let mut fast = vec![0u32; 1 << FAST_BITS];
        let mut code = 0u32;
        let mut idx = 0usize;
        for bits in 1..=15u32 {
            let cnt = count[bits as usize] as usize;
            if bits <= FAST_BITS {
                for _ in 0..cnt {
                    let sym = symbols[idx] as u32;
                    let rev = reverse_bits(code, bits) as usize;
                    let entry = (sym << 5) | bits;
                    let step = 1usize << bits;
                    let mut pos = rev;
                    while pos < fast.len() {
                        fast[pos] = entry;
                        pos += step;
                    }
                    code += 1;
                    idx += 1;
                }
            } else {
                code += cnt as u32;
                idx += cnt;
            }
            code <<= 1;
        }

        Ok(Self {
            fast,
            count,
            symbols,
            max_bits,
        })
    }

    #[inline]
    fn decode(&self, br: &mut BitReader) -> Result<u16, String> {
        br.ensure(self.max_bits.max(FAST_BITS));
        if br.bit_cnt > 0 {
            let entry = self.fast[(br.bit_buf as usize) & FAST_MASK];
            if entry != 0 {
                let len = entry & 31;
                if br.bit_cnt >= len {
                    br.bit_buf >>= len;
                    br.bit_cnt -= len;
                    return Ok((entry >> 5) as u16);
                }
            }
        }
        // Slow path for codes > FAST_BITS (or near end of stream)
        let mut code = 0i32;
        let mut first = 0i32;
        let mut index = 0usize;
        for len in 1..=15usize {
            let bit = br.read_bits(1)? as i32;
            code |= bit;
            let cnt = self.count[len] as i32;
            if code - cnt < first {
                return Ok(self.symbols[index + (code - first) as usize]);
            }
            index += cnt as usize;
            first = (first + cnt) << 1;
            code <<= 1;
        }
        Err("Invalid Huffman code in DEFLATE stream".to_string())
    }
}

#[inline]
fn reverse_bits(mut v: u32, bits: u32) -> u32 {
    let mut r = 0u32;
    for _ in 0..bits {
        r = (r << 1) | (v & 1);
        v >>= 1;
    }
    r
}

const LEN_BASE: [u16; 29] = [
    3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131,
    163, 195, 227, 258,
];
const LEN_EXTRA: [u8; 29] = [
    0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0,
];
const DIST_BASE: [u16; 30] = [
    1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537,
    2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577,
];
const DIST_EXTRA: [u8; 30] = [
    0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13,
    13,
];
const CL_ORDER: [usize; 19] = [
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
];

fn fixed_tables() -> (HuffTable, HuffTable) {
    let mut lit_len = [0u8; 288];
    for i in 0..=143 {
        lit_len[i] = 8;
    }
    for i in 144..=255 {
        lit_len[i] = 9;
    }
    for i in 256..=279 {
        lit_len[i] = 7;
    }
    for i in 280..=287 {
        lit_len[i] = 8;
    }
    let dist_len = [5u8; 32];
    (
        HuffTable::from_lengths(&lit_len).unwrap(),
        HuffTable::from_lengths(&dist_len).unwrap(),
    )
}

fn inflate_raw_with_consumed(input: &[u8], expected_size: usize) -> Result<(Vec<u8>, usize), String> {
    let mut br = BitReader::new(input);
    let mut out = Vec::with_capacity(expected_size.max(256));
    let mut fixed_cache: Option<(HuffTable, HuffTable)> = None;

    loop {
        let bfinal = br.read_bits(1)?;
        let btype = br.read_bits(2)?;
        match btype {
            0 => {
                let len = br.read_u16_aligned()?;
                let nlen = br.read_u16_aligned()?;
                if len != !nlen {
                    return Err("Corrupt stored DEFLATE block length".to_string());
                }
                br.read_exact_aligned(len as usize, &mut out)?;
            }
            1 | 2 => {
                let dyn_tables;
                let (lit_tab, dist_tab) = if btype == 1 {
                    if fixed_cache.is_none() {
                        fixed_cache = Some(fixed_tables());
                    }
                    let (a, b) = fixed_cache.as_ref().unwrap();
                    (a, b)
                } else {
                    let hlit = (br.read_bits(5)? as usize) + 257;
                    let hdist = (br.read_bits(5)? as usize) + 1;
                    let hclen = (br.read_bits(4)? as usize) + 4;
                    let mut cl_lens = [0u8; 19];
                    for i in 0..hclen {
                        cl_lens[CL_ORDER[i]] = br.read_bits(3)? as u8;
                    }
                    let cl_tab = HuffTable::from_lengths(&cl_lens)?;
                    let total_codes = hlit + hdist;
                    let mut lens = Vec::with_capacity(total_codes);
                    while lens.len() < total_codes {
                        let sym = cl_tab.decode(&mut br)?;
                        match sym {
                            0..=15 => lens.push(sym as u8),
                            16 => {
                                let prev = *lens.last().ok_or("Repeat with no prev code len")?;
                                let rep = (br.read_bits(2)? as usize) + 3;
                                for _ in 0..rep {
                                    lens.push(prev);
                                }
                            }
                            17 => {
                                let rep = (br.read_bits(3)? as usize) + 3;
                                lens.resize(lens.len() + rep, 0);
                            }
                            18 => {
                                let rep = (br.read_bits(7)? as usize) + 11;
                                lens.resize(lens.len() + rep, 0);
                            }
                            _ => return Err("Invalid code-length symbol".to_string()),
                        }
                    }
                    if lens.len() > total_codes {
                        return Err("Code lengths exceeded header count".to_string());
                    }
                    dyn_tables = (
                        HuffTable::from_lengths(&lens[..hlit])?,
                        HuffTable::from_lengths(&lens[hlit..total_codes])?,
                    );
                    (&dyn_tables.0, &dyn_tables.1)
                };

                loop {
                    let sym = lit_tab.decode(&mut br)?;
                    if sym < 256 {
                        out.push(sym as u8);
                    } else if sym == 256 {
                        break;
                    } else {
                        let lidx = (sym as usize) - 257;
                        if lidx >= 29 {
                            return Err(format!("Invalid length symbol {}", sym));
                        }
                        let length = (LEN_BASE[lidx] as usize)
                            + (br.read_bits(LEN_EXTRA[lidx] as u32)? as usize);
                        let dsym = dist_tab.decode(&mut br)? as usize;
                        if dsym >= 30 {
                            return Err(format!("Invalid distance symbol {}", dsym));
                        }
                        let dist = (DIST_BASE[dsym] as usize)
                            + (br.read_bits(DIST_EXTRA[dsym] as u32)? as usize);
                        if dist == 0 || dist > out.len() {
                            return Err("DEFLATE back-reference out of range".to_string());
                        }
                        let start = out.len() - dist;
                        if dist >= length {
                            out.extend_from_within(start..start + length);
                        } else {
                            for k in 0..length {
                                let b = out[start + (k % dist)];
                                out.push(b);
                            }
                        }
                    }
                }
            }
            _ => return Err("Invalid DEFLATE block type 3".to_string()),
        }
        if bfinal != 0 {
            break;
        }
    }
    br.align_byte();
    Ok((out, br.bytes_consumed()))
}

/// Decompress a single raw RFC 1951 DEFLATE stream (used by BGZF & ZIP/NPZ).
pub fn inflate_raw(input: &[u8], expected_size: usize) -> Result<Vec<u8>, String> {
    let (out, _) = inflate_raw_with_consumed(input, expected_size)?;
    Ok(out)
}

/// Decompress a full RFC 1952 gzip file (including multi-member / BGZF .fa.gz) in pure safe Rust.
pub fn decompress_gzip_file(path: &str) -> Result<Vec<u8>, String> {
    let mut f = File::open(path).map_err(|e| format!("Failed to open {}: {}", path, e))?;
    let mut data = Vec::new();
    f.read_to_end(&mut data)
        .map_err(|e| format!("Failed to read {}: {}", path, e))?;

    let mut out = Vec::with_capacity(data.len() * 3);
    let mut off = 0usize;
    while off < data.len() {
        if off + 18 > data.len() || data[off] != 31 || data[off + 1] != 139 || data[off + 2] != 8 {
            return Err(format!("Invalid gzip header at offset {} in {}", off, path));
        }
        let flg = data[off + 3];
        let mut p = off + 10;
        if (flg & 0x04) != 0 {
            if p + 2 > data.len() {
                return Err("Truncated gzip FEXTRA".to_string());
            }
            let xlen = u16::from_le_bytes([data[p], data[p + 1]]) as usize;
            p += 2 + xlen;
        }
        if (flg & 0x08) != 0 {
            while p < data.len() && data[p] != 0 {
                p += 1;
            }
            p += 1;
        }
        if (flg & 0x10) != 0 {
            while p < data.len() && data[p] != 0 {
                p += 1;
            }
            p += 1;
        }
        if (flg & 0x02) != 0 {
            p += 2;
        }
        if p > data.len() {
            return Err("Truncated gzip header".to_string());
        }
        let (member_out, consumed) = inflate_raw_with_consumed(&data[p..], 65536)?;
        out.extend_from_slice(&member_out);
        off = p + consumed + 8; // skip 4-byte CRC32 + 4-byte ISIZE
    }
    Ok(out)
}
