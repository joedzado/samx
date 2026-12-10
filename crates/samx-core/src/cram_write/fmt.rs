//! CRAM 3.x byte-level writers: ITF8/LTF8 integers, blocks, container headers, the file
//! definition and the EOF container (CRAM specification §§ 2, 6-9).

use crate::index::deflate::crc32;

/// Block content types (§ 8.1).
pub(super) mod content_type {
    pub const FILE_HEADER: u8 = 0;
    pub const COMPRESSION_HEADER: u8 = 1;
    pub const SLICE_HEADER: u8 = 2;
    pub const EXTERNAL: u8 = 4;
    pub const CORE: u8 = 5;
}

/// Block compression methods (§ 8.1).
pub(super) mod method {
    pub const RAW: u8 = 0;
    pub const GZIP: u8 = 1;
    pub const BZIP2: u8 = 2;
    pub const LZMA: u8 = 3;
    pub const RANS4X8: u8 = 4;
    pub const RANSNX16: u8 = 5;
    pub const ARITH: u8 = 6;
    pub const FQZCOMP: u8 = 7;
    pub const TOK3: u8 = 8;
}

/// ITF8 (§ 2.3), the value taken as 32 unsigned bits.
pub(super) fn put_itf8(buf: &mut Vec<u8>, v: i32) {
    let u = v as u32;
    if u < 0x80 {
        buf.push(u as u8);
    } else if u < 0x4000 {
        buf.extend_from_slice(&[0x80 | (u >> 8) as u8, u as u8]);
    } else if u < 0x20_0000 {
        buf.extend_from_slice(&[0xc0 | (u >> 16) as u8, (u >> 8) as u8, u as u8]);
    } else if u < 0x1000_0000 {
        buf.extend_from_slice(&[
            0xe0 | (u >> 24) as u8,
            (u >> 16) as u8,
            (u >> 8) as u8,
            u as u8,
        ]);
    } else {
        buf.extend_from_slice(&[
            0xf0 | ((u >> 28) & 0x0f) as u8,
            (u >> 20) as u8,
            (u >> 12) as u8,
            (u >> 4) as u8,
            (u & 0x0f) as u8,
        ]);
    }
}

pub(super) fn itf8_len(v: i32) -> usize {
    let u = v as u32;
    if u < 0x80 {
        1
    } else if u < 0x4000 {
        2
    } else if u < 0x20_0000 {
        3
    } else if u < 0x1000_0000 {
        4
    } else {
        5
    }
}

/// LTF8 (§ 2.3), the value taken as 64 unsigned bits.
pub(super) fn put_ltf8(buf: &mut Vec<u8>, v: i64) {
    let u = v as u64;
    // Number of bytes: one marker bit per extra byte in the first byte.
    let n = match u {
        _ if u < 1 << 7 => 1,
        _ if u < 1 << 14 => 2,
        _ if u < 1 << 21 => 3,
        _ if u < 1 << 28 => 4,
        _ if u < 1 << 35 => 5,
        _ if u < 1 << 42 => 6,
        _ if u < 1 << 49 => 7,
        _ if u < 1 << 56 => 8,
        _ => 9,
    };
    if n == 9 {
        buf.push(0xff);
        buf.extend_from_slice(&u.to_be_bytes());
        return;
    }
    let marker: u8 = !(0xffu8 >> (n - 1));
    let first = marker | (u >> (8 * (n - 1))) as u8;
    buf.push(first);
    for i in (0..n - 1).rev() {
        buf.push((u >> (8 * i)) as u8);
    }
}

/// One block (§ 8): method, content type, content id, sizes, data and (CRAM 3) CRC32.
pub(super) fn put_block(
    out: &mut Vec<u8>,
    v3: bool,
    method: u8,
    ctype: u8,
    content_id: i32,
    raw_size: usize,
    data: &[u8],
) {
    let start = out.len();
    out.push(method);
    out.push(ctype);
    put_itf8(out, content_id);
    put_itf8(out, data.len() as i32);
    put_itf8(out, raw_size as i32);
    out.extend_from_slice(data);
    if v3 {
        let crc = crc32(&out[start..]);
        out.extend_from_slice(&crc.to_le_bytes());
    }
}

/// Container header fields (§ 7).
pub(super) struct ContainerHeader {
    pub length: i32,
    pub ref_id: i32,
    pub start: i64,
    pub span: i64,
    pub n_records: i32,
    pub record_counter: i64,
    pub bases: i64,
    pub n_blocks: i32,
    pub landmarks: Vec<i32>,
}

/// A container header; CRAM 2 has an ITF8 record counter and no CRC32.
pub(super) fn put_container_header(out: &mut Vec<u8>, v3: bool, h: &ContainerHeader) {
    let start = out.len();
    out.extend_from_slice(&h.length.to_le_bytes());
    put_itf8(out, h.ref_id);
    put_itf8(out, h.start as i32);
    put_itf8(out, h.span as i32);
    put_itf8(out, h.n_records);
    if v3 {
        put_ltf8(out, h.record_counter);
    } else {
        put_itf8(out, h.record_counter as i32);
    }
    put_ltf8(out, h.bases);
    put_itf8(out, h.n_blocks);
    put_itf8(out, h.landmarks.len() as i32);
    for &l in &h.landmarks {
        put_itf8(out, l);
    }
    if v3 {
        let crc = crc32(&out[start..]);
        out.extend_from_slice(&crc.to_le_bytes());
    }
}

/// File definition (§ 6): magic, version and a 20-byte file id (htslib: the file name,
/// NUL-padded).
pub(super) fn file_definition(major: u8, minor: u8, file_id: &[u8]) -> Vec<u8> {
    let mut v = b"CRAM".to_vec();
    v.push(major);
    v.push(minor);
    let mut id = [0u8; 20];
    let n = file_id.len().min(20);
    id[..n].copy_from_slice(&file_id[..n]);
    v.extend_from_slice(&id);
    v
}

/// The SAM header container as `cram_write_SAM_hdr` lays it out for CRAM 3: one FILE_HEADER
/// block (`int32` text length + text) and an uncompressed blank block of padding, so the header
/// can later be rewritten in place.
pub(super) fn header_container(text: &[u8], level: i32) -> Vec<u8> {
    let mut raw = Vec::with_capacity(4 + text.len());
    raw.extend_from_slice(&(text.len() as i32).to_le_bytes());
    raw.extend_from_slice(text);
    let (m, data) = if level == 0 {
        (method::RAW, raw.clone())
    } else {
        match gzip(&raw, level.clamp(1, 12)) {
            Some(z) if z.len() < raw.len() => (method::GZIP, z),
            _ => (method::RAW, raw.clone()),
        }
    };
    let mut blocks = Vec::new();
    put_block(
        &mut blocks,
        true,
        m,
        content_type::FILE_HEADER,
        0,
        raw.len(),
        &data,
    );
    let first = blocks.len();
    let pad = ((first as f64 * 0.5) as usize).min(10000);
    put_block(
        &mut blocks,
        true,
        method::RAW,
        content_type::FILE_HEADER,
        0,
        pad,
        &vec![0u8; pad],
    );
    let mut out = Vec::new();
    put_container_header(
        &mut out,
        true,
        &ContainerHeader {
            length: blocks.len() as i32,
            ref_id: 0,
            start: 0,
            span: 0,
            n_records: 0,
            record_counter: 0,
            bases: 0,
            n_blocks: 2,
            landmarks: vec![0, first as i32],
        },
    );
    out.extend_from_slice(&blocks);
    out
}

/// The SAM header container as `cram_write_SAM_hdr` lays it out for CRAM 2: one uncompressed
/// FILE_HEADER block (`int32` text length + text) padded with 10000 NULs, no CRC32s. (htslib
/// computes the container length from the unpadded block's size fields; the length here is
/// what is written, which is the same unless the sizes need longer ITF8s.)
pub(super) fn header_container_v2(text: &[u8]) -> Vec<u8> {
    let mut raw = Vec::with_capacity(4 + text.len() + 10000);
    raw.extend_from_slice(&(text.len() as i32).to_le_bytes());
    raw.extend_from_slice(text);
    raw.resize(raw.len() + 10000, 0);
    let mut block = Vec::new();
    put_block(
        &mut block,
        false,
        method::RAW,
        content_type::FILE_HEADER,
        0,
        raw.len(),
        &raw,
    );
    let mut out = Vec::new();
    put_container_header(
        &mut out,
        false,
        &ContainerHeader {
            length: block.len() as i32,
            ref_id: 0,
            start: 0,
            span: 0,
            n_records: 0,
            record_counter: 0,
            bases: 0,
            n_blocks: 1,
            landmarks: vec![0],
        },
    );
    out.extend_from_slice(&block);
    out
}

/// The CRAM 2 EOF container (CRAM 2.0 files have one too when htslib writes them).
pub(super) const EOF_V2: [u8; 30] = [
    0x0b, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00,
];

/// The CRAM 3 EOF container (§ 9).
pub(super) const EOF_V3: [u8; 38] = [
    0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00,
    0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
];

/// gzip with libdeflate (`None` on failure).
pub(super) fn gzip(src: &[u8], level: i32) -> Option<Vec<u8>> {
    use libdeflate_sys as sys;
    // SAFETY: plain allocation; null is checked and the compressor freed below.
    let c = unsafe { sys::libdeflate_alloc_compressor(level) };
    if c.is_null() {
        return None;
    }
    // SAFETY: `c` is a live compressor.
    let bound = unsafe { sys::libdeflate_gzip_compress_bound(c, src.len()) };
    let mut out = vec![0u8; bound];
    // SAFETY: the pointers and lengths describe live slices.
    let n = unsafe {
        sys::libdeflate_gzip_compress(
            c,
            src.as_ptr() as *const _,
            src.len(),
            out.as_mut_ptr() as *mut _,
            out.len(),
        )
    };
    // SAFETY: allocated above, freed once.
    unsafe { sys::libdeflate_free_compressor(c) };
    if n == 0 {
        return None;
    }
    out.truncate(n);
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn itf8_matches_spec_examples() {
        for (v, n) in [
            (0, 1),
            (1877, 2),
            (480665, 3),
            (123050342, 4),
            (1968805474, 5),
            (-1, 5),
        ] {
            let mut b = Vec::new();
            put_itf8(&mut b, v);
            assert_eq!(b.len(), n, "{v}");
            assert_eq!(itf8_len(v), n);
        }
        let mut b = Vec::new();
        put_itf8(&mut b, -1);
        assert_eq!(b, [0xff, 0xff, 0xff, 0xff, 0x0f]);
    }

    #[test]
    fn ltf8_round_trips_with_noodles_layout() {
        for v in [
            0i64,
            127,
            128,
            16383,
            16384,
            1 << 28,
            (1 << 35) - 1,
            1 << 40,
            i64::MAX,
            -1,
        ] {
            let mut b = Vec::new();
            put_ltf8(&mut b, v);
            // Decode (spec § 2.3).
            let first = b[0];
            let n = first.leading_ones() as usize + 1;
            let n = n.min(9);
            let mut u: u64 = if n == 9 {
                0
            } else {
                u64::from(first & (0xff >> n))
            };
            for &x in &b[1..n] {
                u = (u << 8) | u64::from(x);
            }
            assert_eq!(b.len(), n);
            assert_eq!(u as i64, v, "{v}");
        }
    }

    #[test]
    fn eof_container_crc_is_consistent() {
        // The container header is the first 19 bytes, then its CRC32.
        let crc = crc32(&EOF_V3[..19]);
        assert_eq!(&crc.to_le_bytes(), &EOF_V3[19..23]);
        let mut h = Vec::new();
        put_container_header(
            &mut h,
            true,
            &ContainerHeader {
                length: 15,
                ref_id: -1,
                start: 4542278,
                span: 0,
                n_records: 0,
                record_counter: 0,
                bases: 0,
                n_blocks: 1,
                landmarks: vec![],
            },
        );
        assert_eq!(h, EOF_V3[..23]);
        // CRAM 2: the same fields with an ITF8 counter and no CRC32s.
        let mut h = Vec::new();
        put_container_header(
            &mut h,
            false,
            &ContainerHeader {
                length: 11,
                ref_id: -1,
                start: 4542278,
                span: 0,
                n_records: 0,
                record_counter: 0,
                bases: 0,
                n_blocks: 1,
                landmarks: vec![],
            },
        );
        assert_eq!(h, EOF_V2[..19]);
        let mut b = Vec::new();
        put_block(&mut b, false, 0, 1, 0, 6, &[1, 0, 1, 0, 1, 0]);
        assert_eq!(b, EOF_V2[19..]);
    }
}
