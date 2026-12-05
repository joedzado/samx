//! A raw BAM record (the bytes after `block_size`, as `samx_core::raw` reads them) seen through
//! htslib's `bam1_t` accessors.

use samx_core::raw::RawRecord as _;

pub const BAM_FPAIRED: u16 = 1;
pub const BAM_FPROPER_PAIR: u16 = 2;
pub const BAM_FUNMAP: u16 = 4;
pub const BAM_FMUNMAP: u16 = 8;
pub const BAM_FREVERSE: u16 = 16;
pub const BAM_FMREVERSE: u16 = 32;
pub const BAM_FREAD1: u16 = 64;
pub const BAM_FREAD2: u16 = 128;
pub const BAM_FSECONDARY: u16 = 256;
pub const BAM_FQCFAIL: u16 = 512;
pub const BAM_FDUP: u16 = 1024;
pub const BAM_FSUPPLEMENTARY: u16 = 2048;

pub const BAM_CMATCH: u32 = 0;
pub const BAM_CINS: u32 = 1;
pub const BAM_CDEL: u32 = 2;
pub const BAM_CREF_SKIP: u32 = 3;
pub const BAM_CSOFT_CLIP: u32 = 4;
pub const BAM_CHARD_CLIP: u32 = 5;
pub const BAM_CPAD: u32 = 6;
pub const BAM_CEQUAL: u32 = 7;
pub const BAM_CDIFF: u32 = 8;

/// `bam_cigar_type`: bit 1 consumes the query, bit 2 the reference.
#[inline]
pub fn cigar_type(op: u32) -> u32 {
    (0x3C1A7u32 >> (op << 1)) & 3
}

#[derive(Clone, Copy)]
pub struct Rec<'a> {
    pub tid: i32,
    pub pos: i64,
    pub flag: u16,
    pub qual: u8,
    pub mtid: i32,
    pub mpos: i64,
    pub isize: i32,
    pub l_qseq: usize,
    /// `bam_get_qname` as a C string.
    pub qname: &'a [u8],
    /// The CIGAR htslib holds in memory (a `CG` tag's when the record has a placeholder).
    cigar: &'a [u8],
    /// 4-bit packed bases, `(l_qseq + 1) / 2` bytes.
    pub seq: &'a [u8],
    pub quals: &'a [u8],
    /// Aux data as htslib holds it (without a `CG` tag that became the CIGAR).
    pub aux: &'a [u8],
}

impl<'a> Rec<'a> {
    /// `raw` must have passed `from_bam_block` (or be built by the SAM parser to the same rules).
    pub fn new(raw: &'a [u8]) -> Self {
        let le32 = |o: usize| i32::from_le_bytes([raw[o], raw[o + 1], raw[o + 2], raw[o + 3]]);
        let l_qseq = raw.l_seq();
        let (cigar, aux) = samx_core::raw::mem_view(raw);
        let s = 32 + raw.l_read_name() + 4 * raw.n_cigar();
        let ls = l_qseq.div_ceil(2);
        Rec {
            tid: le32(0),
            pos: i64::from(le32(4)),
            flag: raw.flag(),
            qual: raw[9],
            mtid: le32(20),
            mpos: i64::from(le32(24)),
            isize: le32(28),
            l_qseq,
            qname: raw.qname(),
            cigar,
            seq: &raw[s..s + ls],
            quals: &raw[s + ls..s + ls + l_qseq],
            aux,
        }
    }

    #[inline]
    pub fn n_cigar(&self) -> usize {
        self.cigar.len() / 4
    }

    /// The CIGAR as htslib holds it, little-endian `u32`s.
    pub fn cigar_bytes(&self) -> &'a [u8] {
        self.cigar
    }

    #[inline]
    pub fn cigar(&self) -> impl Iterator<Item = (u32, u32)> + 'a {
        self.cigar.as_chunks::<4>().0.iter().map(|c| {
            let v = u32::from_le_bytes(*c);
            (v & 0xf, v >> 4)
        })
    }

    /// `bam_seqi`
    #[inline]
    pub fn base(&self, i: usize) -> u8 {
        (self.seq[i >> 1] >> ((!i & 1) << 2)) & 0xf
    }

    /// `bam_endpos`
    pub fn endpos(&self) -> i64 {
        let mut rlen = 0i64;
        if self.flag & BAM_FUNMAP == 0 {
            for (op, len) in self.cigar() {
                if cigar_type(op) & 2 != 0 {
                    rlen += i64::from(len);
                }
            }
        }
        self.pos + if rlen == 0 { 1 } else { rlen }
    }

    /// `bam_aux_get` of each of `tags` in one pass over the aux data: the value bytes starting
    /// at the type byte of each tag's first occurrence, `None` where `bam_aux_get` fails: a
    /// corrupt field ends the pass, and an unterminated Z/H value is not found.
    pub fn aux_scan<const N: usize>(&self, tags: &[[u8; 2]; N]) -> [Option<&'a [u8]>; N] {
        let aux = self.aux;
        let mut out = [None; N];
        let mut left = N;
        let mut s = 0usize;
        while left > 0 && aux.len().saturating_sub(s) >= 3 {
            let t = [aux[s], aux[s + 1]];
            // A corrupt field ends the search (absent from here on), as in `bam_aux_get`.
            let Some(e) = samx_core::sort::record::skip_aux(aux, s + 2) else {
                break;
            };
            // ... and an unterminated Z/H value is absent itself.
            let ok = !matches!(aux[s + 2], b'Z' | b'H') || aux[e - 1] == 0;
            for (k, want) in tags.iter().enumerate() {
                if *want == t && out[k].is_none() {
                    if ok {
                        out[k] = Some(&aux[s + 2..]);
                    }
                    left -= 1;
                }
            }
            s = e;
        }
        out
    }

    /// `bam_aux_get`, the value bytes starting at the type byte (corrupt aux reads as absent).
    pub fn aux_get(&self, tag: [u8; 2]) -> Option<&'a [u8]> {
        let aux = self.aux;
        samx_core::sort::record::aux_get(aux, tag)
            .ok()
            .flatten()
            .map(|i| &aux[i..])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A record with no CIGAR or sequence and the given aux bytes.
    fn raw(aux: &[u8]) -> Vec<u8> {
        let mut r = vec![0u8; 32];
        r[..4].copy_from_slice(&(-1i32).to_le_bytes());
        r[4..8].copy_from_slice(&(-1i32).to_le_bytes());
        r[8] = 2;
        r[14] = 4;
        r[20..24].copy_from_slice(&(-1i32).to_le_bytes());
        r[24..28].copy_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(b"r\0");
        r.extend_from_slice(aux);
        r
    }

    /// `aux_scan` finds what `bam_aux_get` finds, tag by tag.
    #[test]
    fn aux_scan_matches_aux_get() {
        let tags = [*b"NM", *b"RG", *b"XA"];
        for aux in [
            &b"NMC\x05RGZab\0XAAx"[..],
            b"NMi\x01\x00",
            b"NMC",
            b"RGZab",
            b"RGZab\0NMi\x01",
            b"XAAxNMC\x01NMC\x02",
            b"XYB",
        ] {
            let data = raw(aux);
            let r = Rec::new(&data);
            let got = r.aux_scan(&tags);
            for (k, t) in tags.iter().enumerate() {
                assert_eq!(got[k], r.aux_get(*t), "{t:?} in {aux:?}");
            }
        }
    }
}
