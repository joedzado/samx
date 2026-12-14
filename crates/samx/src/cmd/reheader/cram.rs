//! CRAM container plumbing for `samx reheader`: the file definition, the SAM header container
//! (read, rewrite in place, write anew) and the EOF container, following htslib 1.25
//! `cram_io.c` (`cram_read_container`, `cram_store_container`, `cram_write_SAM_hdr`,
//! `cram_write_eof_block`) and samtools `bam_reheader.c` (`cram_reheader_inplace2/3`).
//!
//! Data containers are never decoded: `reheader` reads them container by container and block by
//! block and writes them back out (`cram_reheader`), so container and block headers are
//! re-encoded and block CRCs recomputed, as htslib does.

use std::io::{self, Read};

fn crc32(data: &[u8]) -> u32 {
    // SAFETY: libdeflate_crc32 reads `len` bytes from a valid slice.
    unsafe { libdeflate_sys::libdeflate_crc32(0, data.as_ptr().cast(), data.len()) }
}

pub const FILE_DEF_LEN: usize = 26;
const FILE_HEADER: u8 = 0;
const COMPRESSION_HEADER: u8 = 1;
const RAW: u8 = 0;
const GZIP: u8 = 1;
/// The last block compression method htslib 1.25 knows.
const TOK3: u8 = 8;

fn bad(m: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, m.to_string())
}

/// ITF8: htslib `safe_itf8_get`.
pub fn get_itf8(b: &[u8], at: &mut usize) -> io::Result<i32> {
    let p = &b[(*at).min(b.len())..];
    let b0 = *p.first().ok_or_else(|| bad("truncated ITF8"))? as u32;
    let n = match b0 {
        0x00..=0x7f => 1,
        0x80..=0xbf => 2,
        0xc0..=0xdf => 3,
        0xe0..=0xef => 4,
        _ => 5,
    };
    if p.len() < n {
        return Err(bad("truncated ITF8"));
    }
    let g = |i: usize| p[i] as u32;
    let v = match n {
        1 => b0,
        2 => ((b0 << 8) | g(1)) & 0x3fff,
        3 => ((b0 << 16) | (g(1) << 8) | g(2)) & 0x1f_ffff,
        4 => ((b0 << 24) | (g(1) << 16) | (g(2) << 8) | g(3)) & 0x0fff_ffff,
        _ => ((b0 & 0x0f) << 28) | (g(1) << 20) | (g(2) << 12) | (g(3) << 4) | (g(4) & 0x0f),
    };
    *at += n;
    Ok(v as i32)
}

pub fn put_itf8(out: &mut Vec<u8>, v: i32) {
    let u = v as u32;
    if u < 0x80 {
        out.push(u as u8);
    } else if u < 0x4000 {
        out.extend_from_slice(&[(u >> 8) as u8 | 0x80, u as u8]);
    } else if u < 0x20_0000 {
        out.extend_from_slice(&[(u >> 16) as u8 | 0xc0, (u >> 8) as u8, u as u8]);
    } else if u < 0x1000_0000 {
        out.extend_from_slice(&[
            (u >> 24) as u8 | 0xe0,
            (u >> 16) as u8,
            (u >> 8) as u8,
            u as u8,
        ]);
    } else {
        out.extend_from_slice(&[
            0xf0 | ((u >> 28) & 0x0f) as u8,
            (u >> 20) as u8,
            (u >> 12) as u8,
            (u >> 4) as u8,
            (u & 0x0f) as u8,
        ]);
    }
}

/// LTF8: the number of leading one bits of the first byte is the number of extra bytes.
pub fn get_ltf8(b: &[u8], at: &mut usize) -> io::Result<i64> {
    let p = &b[(*at).min(b.len())..];
    let b0 = *p.first().ok_or_else(|| bad("truncated LTF8"))?;
    let extra = b0.leading_ones() as usize;
    if p.len() < 1 + extra {
        return Err(bad("truncated LTF8"));
    }
    let mut v: u64 = if extra >= 7 {
        0
    } else {
        (b0 & (0x7f >> extra)) as u64
    };
    for &x in &p[1..=extra] {
        v = (v << 8) | x as u64;
    }
    *at += 1 + extra;
    Ok(v as i64)
}

pub fn put_ltf8(out: &mut Vec<u8>, v: i64) {
    let u = v as u64;
    // Smallest encoding whose payload bits hold `u`.
    let bits = 64 - u.leading_zeros() as usize;
    let extra = (0..=8)
        .find(|&e| {
            let payload = if e >= 7 { 8 * e } else { 7 - e + 8 * e };
            bits <= payload
        })
        .unwrap_or(8);
    let mut bytes = Vec::with_capacity(9);
    let prefix: u8 = if extra == 0 {
        0
    } else {
        !(0xffu16 >> extra) as u8
    };
    let first_payload = if extra >= 7 {
        0
    } else {
        (u >> (8 * extra)) as u8
    };
    bytes.push(prefix | first_payload);
    for i in (0..extra).rev() {
        bytes.push((u >> (8 * i)) as u8);
    }
    out.extend_from_slice(&bytes);
}

/// A container header (`cram_container` fields `reheader` needs to keep or rewrite).
#[derive(Clone, Debug, Default)]
pub struct Container {
    pub length: i32,
    pub ref_seq_id: i32,
    pub start: i32,
    pub span: i32,
    pub num_records: i32,
    pub record_counter: i64,
    pub bases: i64,
    pub num_blocks: i32,
    pub landmarks: Vec<i32>,
}

impl Container {
    /// Parse a container header from `b`; returns it and its size in bytes.
    pub fn parse(b: &[u8], major: u8) -> io::Result<(Self, usize)> {
        if b.len() < 4 {
            return Err(bad("truncated container"));
        }
        let length = i32::from_le_bytes([b[0], b[1], b[2], b[3]]);
        let mut at = 4;
        let ref_seq_id = get_itf8(b, &mut at)?;
        let start = get_itf8(b, &mut at)?;
        let span = get_itf8(b, &mut at)?;
        let num_records = get_itf8(b, &mut at)?;
        let (record_counter, bases) = if major >= 3 {
            (get_ltf8(b, &mut at)?, get_ltf8(b, &mut at)?)
        } else {
            (get_itf8(b, &mut at)? as i64, get_ltf8(b, &mut at)?)
        };
        let num_blocks = get_itf8(b, &mut at)?;
        let n = get_itf8(b, &mut at)?;
        if !(0..=1_000_000).contains(&n) {
            return Err(bad("bad landmark count"));
        }
        let mut landmarks = Vec::with_capacity(n as usize);
        for _ in 0..n {
            landmarks.push(get_itf8(b, &mut at)?);
        }
        if major >= 3 {
            if b.len() < at + 4 {
                return Err(bad("truncated container"));
            }
            let want = u32::from_le_bytes([b[at], b[at + 1], b[at + 2], b[at + 3]]);
            if crc32(&b[..at]) != want {
                return Err(bad("Container header CRC32 failure"));
            }
            at += 4;
        }
        Ok((
            Self {
                length,
                ref_seq_id,
                start,
                span,
                num_records,
                record_counter,
                bases,
                num_blocks,
                landmarks,
            },
            at,
        ))
    }

    /// `cram_store_container`.
    pub fn store(&self, major: u8) -> Vec<u8> {
        let mut out = Vec::with_capacity(64);
        out.extend_from_slice(&self.length.to_le_bytes());
        if self.ref_seq_id == -2 {
            // multi_seq: htslib writes the start and span as 0.
            put_itf8(&mut out, -2);
            put_itf8(&mut out, 0);
            put_itf8(&mut out, 0);
        } else {
            put_itf8(&mut out, self.ref_seq_id);
            put_itf8(&mut out, self.start);
            put_itf8(&mut out, self.span);
        }
        put_itf8(&mut out, self.num_records);
        if major >= 3 {
            put_ltf8(&mut out, self.record_counter);
        } else {
            put_itf8(&mut out, self.record_counter as i32);
        }
        put_ltf8(&mut out, self.bases);
        put_itf8(&mut out, self.num_blocks);
        put_itf8(&mut out, self.landmarks.len() as i32);
        for &l in &self.landmarks {
            put_itf8(&mut out, l);
        }
        if major >= 3 {
            let crc = crc32(&out);
            out.extend_from_slice(&crc.to_le_bytes());
        }
        out
    }
}

/// A block as written: `method`, `content_type`, id 0, the (possibly compressed) `data` and its
/// uncompressed size.
pub fn store_block(major: u8, method: u8, content_type: u8, data: &[u8], uncomp: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(data.len() + 32);
    out.push(method);
    out.push(content_type);
    put_itf8(&mut out, 0);
    put_itf8(&mut out, data.len() as i32);
    put_itf8(&mut out, uncomp as i32);
    out.extend_from_slice(data);
    if major >= 3 {
        let crc = crc32(&out);
        out.extend_from_slice(&crc.to_le_bytes());
    }
    out
}

/// A parsed block header: method, uncompressed size, the data and the whole block's size.
pub struct Block<'a> {
    pub method: u8,
    pub uncomp: usize,
    pub data: &'a [u8],
}

pub fn parse_block(b: &[u8], major: u8) -> io::Result<(Block<'_>, usize)> {
    if b.len() < 2 {
        return Err(bad("truncated block"));
    }
    let method = b[0];
    let mut at = 2;
    let _id = get_itf8(b, &mut at)?;
    let comp = get_itf8(b, &mut at)?;
    let uncomp = get_itf8(b, &mut at)?;
    if comp < 0 || uncomp < 0 || b.len() < at + comp as usize {
        return Err(bad("truncated block"));
    }
    // cram_read_block: a raw block's two sizes must agree.
    if method == RAW && comp != uncomp {
        return Err(bad("bad raw block"));
    }
    let data = &b[at..at + comp as usize];
    at += comp as usize + if major >= 3 { 4 } else { 0 };
    if at > b.len() {
        return Err(bad("truncated block"));
    }
    Ok((
        Block {
            method,
            uncomp: uncomp as usize,
            data,
        },
        at,
    ))
}

/// htslib's CRAM gzip method at CRAM `level` (`libdeflate_deflate` in `cram_io.c`: the level is
/// scaled onto libdeflate's 1..12, and libdeflate 1.14, which the reference samtools links,
/// gives the same bytes).
fn gzip(data: &[u8], level: i32) -> io::Result<Vec<u8>> {
    use libdeflate_sys as sys;
    let mut level = if level > 0 { level } else { 6 };
    level = (f64::from(level) * 1.23) as i32;
    level += i32::from(level >= 8);
    level = level.min(12);
    // SAFETY: the compressor is checked for NULL and freed once; the input and output pointers
    // and lengths come from live slices.
    let (mut out, n) = unsafe {
        let z = sys::libdeflate_alloc_compressor(level);
        if z.is_null() {
            return Err(io::Error::other("libdeflate_alloc_compressor failed"));
        }
        let cap = sys::libdeflate_gzip_compress_bound(z, data.len());
        let mut out = vec![0u8; cap];
        let n = sys::libdeflate_gzip_compress(
            z,
            data.as_ptr().cast(),
            data.len(),
            out.as_mut_ptr().cast(),
            out.len(),
        );
        sys::libdeflate_free_compressor(z);
        (out, n)
    };
    if n == 0 {
        return Err(io::Error::other("libdeflate_gzip_compress failed"));
    }
    out.truncate(n);
    Ok(out)
}

/// Bytes of `v` in ITF8.
fn itf8_len(v: i32) -> usize {
    let mut b = Vec::with_capacity(5);
    put_itf8(&mut b, v);
    b.len()
}

/// `int32_put_blk(b, len)` + header text.
fn header_payload(text: &[u8]) -> Vec<u8> {
    let mut p = Vec::with_capacity(text.len() + 4);
    p.extend_from_slice(&(text.len() as i32).to_le_bytes());
    p.extend_from_slice(text);
    p
}

/// The file definition and the SAM header container of a CRAM file, read from its start.
pub struct Head {
    pub major: u8,
    pub minor: u8,
    /// Bytes of the file definition and the header container (all of it, padding included).
    pub bytes: Vec<u8>,
}

/// Append exactly `n` more bytes from `r` to `bytes`, growing the buffer only as data arrives
/// (a corrupt length must not allocate gigabytes up front).
fn read_more<R: Read>(r: &mut R, bytes: &mut Vec<u8>, n: usize) -> io::Result<()> {
    bytes.reserve(n.min(1 << 24));
    let got = r.take(n as u64).read_to_end(bytes)?;
    if got < n {
        return Err(io::ErrorKind::UnexpectedEof.into());
    }
    Ok(())
}

/// Read the file definition and the header container.
pub fn read_head<R: Read>(r: &mut R) -> io::Result<Head> {
    let mut bytes = vec![0u8; FILE_DEF_LEN];
    r.read_exact(&mut bytes)?;
    if &bytes[..4] != b"CRAM" {
        return Err(bad("not CRAM"));
    }
    let (major, minor) = (bytes[4], bytes[5]);
    if major == 1 {
        // CRAM 1.x: an int32 length and the text, no container.
        let mut l = [0u8; 4];
        r.read_exact(&mut l)?;
        bytes.extend_from_slice(&l);
        let n = i32::from_le_bytes(l);
        if n < 0 {
            return Err(bad("bad header length"));
        }
        read_more(r, &mut bytes, n as usize)?;
        return Ok(Head {
            major,
            minor,
            bytes,
        });
    }
    let Some((c, hdr)) = read_container(r, major)? else {
        return Err(io::ErrorKind::UnexpectedEof.into());
    };
    if c.length < 0 {
        return Err(bad("bad container length"));
    }
    bytes.extend_from_slice(&hdr);
    read_more(r, &mut bytes, c.length as usize)?;
    Ok(Head {
        major,
        minor,
        bytes,
    })
}

/// Read one byte; `None` at end of input.
fn byte<R: Read>(r: &mut R) -> io::Result<Option<u8>> {
    let mut one = [0u8; 1];
    loop {
        match r.read(&mut one) {
            Ok(0) => return Ok(None),
            Ok(_) => return Ok(Some(one[0])),
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
}

/// Append one ITF8 (`ltf8` false) or LTF8 value's bytes from `r` to `out`.
fn read_varint<R: Read>(r: &mut R, out: &mut Vec<u8>, ltf8: bool) -> io::Result<()> {
    let b0 = byte(r)?.ok_or(io::ErrorKind::UnexpectedEof)?;
    let extra = if ltf8 {
        b0.leading_ones() as usize
    } else {
        (b0.leading_ones() as usize).min(4)
    };
    out.push(b0);
    read_more(r, out, extra)
}

/// `cram_read_container`: the container header from `r`, parsed and as read. `None` when the
/// input ends before its first byte.
pub fn read_container<R: Read>(r: &mut R, major: u8) -> io::Result<Option<(Container, Vec<u8>)>> {
    let mut h = Vec::with_capacity(64);
    match byte(r)? {
        None => return Ok(None),
        Some(b) => h.push(b),
    }
    read_more(r, &mut h, 3)?;
    for _ in 0..4 {
        read_varint(r, &mut h, false)?; // ref id, start, span, records
    }
    read_varint(r, &mut h, major >= 3)?; // record counter
    read_varint(r, &mut h, true)?; // bases
    read_varint(r, &mut h, false)?; // blocks
    let at = h.len();
    read_varint(r, &mut h, false)?;
    let n = get_itf8(&h, &mut { at })?;
    if !(0..=1_000_000).contains(&n) {
        return Err(bad("bad landmark count"));
    }
    for _ in 0..n {
        read_varint(r, &mut h, false)?;
    }
    if major >= 3 {
        read_more(r, &mut h, 4)?;
    }
    let (c, used) = Container::parse(&h, major)?;
    debug_assert_eq!(used, h.len());
    Ok(Some((c, h)))
}

/// `cram_read_block` then `cram_write_block`: the block from `r`, re-encoded with a fresh CRC
/// (CRAM 3). Errors where htslib's read fails.
pub fn copy_block<R: Read>(r: &mut R, major: u8) -> io::Result<Vec<u8>> {
    let mut h = Vec::with_capacity(16);
    let method = byte(r)?.ok_or(io::ErrorKind::UnexpectedEof)?;
    if method > TOK3 {
        return Err(bad("Unknown block compression method"));
    }
    h.push(method);
    read_more(r, &mut h, 1)?;
    for _ in 0..3 {
        read_varint(r, &mut h, false)?;
    }
    let mut at = 2;
    let id = get_itf8(&h, &mut at)?;
    let comp = get_itf8(&h, &mut at)?;
    let uncomp = get_itf8(&h, &mut at)?;
    if comp < 0 || uncomp < 0 || (method == RAW && comp != uncomp) {
        return Err(bad("bad block sizes"));
    }
    let mut out = Vec::with_capacity(32);
    out.push(method);
    out.push(h[1]);
    put_itf8(&mut out, id);
    put_itf8(&mut out, comp);
    put_itf8(&mut out, uncomp);
    read_more(r, &mut out, comp as usize)?;
    if major >= 3 {
        // htslib checks nothing here and writes a fresh CRC.
        r.read_exact(&mut [0u8; 4])?;
        let crc = crc32(&out);
        out.extend_from_slice(&crc.to_le_bytes());
    }
    Ok(out)
}

impl Head {
    /// The size of the file definition plus the header container, and the parsed container.
    pub fn container(&self) -> io::Result<(Container, usize, usize)> {
        let (c, hlen) = Container::parse(&self.bytes[FILE_DEF_LEN..], self.major)?;
        let total = FILE_DEF_LEN + hlen + c.length.max(0) as usize;
        Ok((c, hlen, total))
    }
}

/// `cram_write_SAM_hdr` for a new file (`major` >= 2): file definition, then the header
/// container (CRAM 3: a gzip block and a blank raw block; CRAM 2: one raw block padded with NULs).
pub fn new_head(major: u8, minor: u8, text: &[u8]) -> io::Result<Vec<u8>> {
    let mut out = Vec::with_capacity(text.len() + 10_100);
    out.extend_from_slice(b"CRAM");
    out.push(major);
    out.push(minor);
    let mut id = [0u8; 20];
    id[0] = b'-';
    out.extend_from_slice(&id);
    let payload = header_payload(text);
    if major >= 3 {
        // cram_write_SAM_hdr compresses at the default CRAM level (5).
        let mut z = gzip(&payload, 5)?;
        let mut method = GZIP;
        if z.len() >= payload.len() {
            z = payload.clone();
            method = RAW;
        }
        let b1 = store_block(major, method, FILE_HEADER, &z, payload.len());
        let len1 = b1.len() as i32;
        let pad = ((len1 as f64 * 0.5) as i32).clamp(0, 10_000) as usize;
        let b2 = store_block(major, RAW, FILE_HEADER, &vec![0u8; pad], pad);
        let c = Container {
            length: len1 + b2.len() as i32,
            num_blocks: 2,
            landmarks: vec![0, len1],
            ..Default::default()
        };
        out.extend_from_slice(&c.store(major));
        out.extend_from_slice(&b1);
        out.extend_from_slice(&b2);
    } else {
        let mut data = payload;
        // htslib sizes the container before padding the block, so it counts the ITF8 sizes of
        // the unpadded length: where the ITF8 of the padded length is longer (headers of up to
        // 127 bytes, of 6,384 to 16,383, ...), the container length comes out 2 bytes short.
        let length = data.len() + 10_000 + 2 + 1 + 2 * itf8_len(data.len() as i32);
        data.resize(data.len() + 10_000, 0);
        let b = store_block(major, RAW, FILE_HEADER, &data, data.len());
        let c = Container {
            length: length as i32,
            num_blocks: 1,
            landmarks: vec![0],
            ..Default::default()
        };
        out.extend_from_slice(&c.store(major));
        out.extend_from_slice(&b);
    }
    Ok(out)
}

/// `cram_write_eof_block`.
pub fn eof_container(major: u8) -> Vec<u8> {
    let b = store_block(major, RAW, COMPRESSION_HEADER, &[1, 0, 1, 0, 1, 0], 6);
    let c = Container {
        length: b.len() as i32,
        ref_seq_id: -1,
        start: 0x454f46,
        num_blocks: 1,
        landmarks: Vec::new(),
        ..Default::default()
    };
    let mut out = c.store(major);
    out.extend_from_slice(&b);
    out
}

/// Why an in-place rewrite failed.
pub enum InplaceError {
    /// htslib returns -1 (message already printed, if any).
    Fail,
    /// The new header does not fit (-2).
    NoRoom,
}

/// `cram_reheader_inplace2` / `cram_reheader_inplace3`: the bytes to write at offset 26
/// (they cover the old header container exactly).
pub fn inplace(head: &Head, text: &[u8]) -> Result<Vec<u8>, InplaceError> {
    let major = head.major;
    let (c, hlen, _) = head.container().map_err(|_| InplaceError::Fail)?;
    let body = &head.bytes[FILE_DEF_LEN + hlen..];
    let header_len = text.len();
    if major == 2 {
        let (b, _) = parse_block(body, major).map_err(|_| InplaceError::Fail)?;
        // htslib fills `uncomp` bytes of a buffer sized for the compressed data here (a
        // compressed 2.x header block is undefined behaviour there): refused.
        if b.method != RAW {
            return Err(InplaceError::Fail);
        }
        if b.uncomp < header_len + 4 {
            eprintln!(
                "New header will not fit. Use non-inplace version ({} > {})",
                header_len + 4,
                b.uncomp
            );
            return Err(InplaceError::NoRoom);
        }
        let mut data = header_payload(text);
        data.resize(b.uncomp, 0);
        let mut out = c.store(major);
        // The block keeps its method byte as read; its data is now uncompressed.
        out.append(&mut store_block(major, RAW, FILE_HEADER, &data, b.uncomp));
        return Ok(out);
    }
    // Version 3.
    let max_container_sz = hlen + 5;
    let sz = hlen + c.length.max(0) as usize;
    let mut nc = c.clone();
    nc.num_blocks = 1;
    if !nc.landmarks.is_empty() {
        nc.landmarks = vec![0];
    }
    let s1 = nc.store(major).len();
    if s1 > max_container_sz || s1 > sz {
        return Err(InplaceError::Fail);
    }
    nc.length = (sz - s1) as i32;
    let stored = nc.store(major);
    if stored.len() != s1 {
        eprintln!("Quirk of fate makes this troublesome! Please use non-inplace version.");
        return Err(InplaceError::Fail);
    }
    let payload = header_payload(text);
    let mut z = gzip(&payload, 9).map_err(|_| InplaceError::Fail)?;
    let mut method = GZIP;
    if z.len() >= payload.len() {
        z = payload.clone();
        method = RAW;
    }
    let blk = store_block(major, method, FILE_HEADER, &z, payload.len());
    if blk.len() > nc.length as usize {
        eprintln!(
            "New header will not fit. Use non-inplace version ({} > {})",
            blk.len(),
            nc.length
        );
        return Err(InplaceError::NoRoom);
    }
    let mut out = stored;
    out.extend_from_slice(&blk);
    out.resize(sz, 0);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn itf8_ltf8_roundtrip() {
        for v in [
            0,
            1,
            127,
            128,
            0x3fff,
            0x4000,
            0x1f_ffff,
            0x20_0000,
            0x0fff_ffff,
            0x1000_0000,
            -1,
            i32::MAX,
            i32::MIN,
        ] {
            let mut b = Vec::new();
            put_itf8(&mut b, v);
            let mut at = 0;
            assert_eq!(get_itf8(&b, &mut at).unwrap(), v, "{v}");
            assert_eq!(at, b.len());
        }
        for v in [
            0i64,
            1,
            127,
            128,
            0x3fff,
            0x4000,
            1 << 20,
            1 << 40,
            1 << 55,
            (1 << 56) - 1,
            1 << 56,
            i64::MAX,
            -1,
        ] {
            let mut b = Vec::new();
            put_ltf8(&mut b, v);
            let mut at = 0;
            assert_eq!(get_ltf8(&b, &mut at).unwrap(), v, "{v}");
            assert_eq!(at, b.len());
        }
    }

    #[test]
    fn eof_matches_htslib() {
        let want: [u8; 38] = [
            0x0f, 0, 0, 0, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0, 0, 0, 0, 1, 0,
            0x05, 0xbd, 0xd9, 0x4f, 0, 1, 0, 6, 6, 1, 0, 1, 0, 1, 0, 0xee, 0x63, 0x01, 0x4b,
        ];
        assert_eq!(eof_container(3), want);
    }

    #[test]
    fn gzip_and_new_head_succeed() {
        let empty = gzip(&[], 5).unwrap();
        assert!(!empty.is_empty());
        let small = gzip(b"abc", 5).unwrap();
        assert!(!small.is_empty());
        let hdr = new_head(3, 0, b"@HD\tVN:1.6\n").unwrap();
        assert!(hdr.starts_with(b"CRAM\x03\x00"));
    }
}
