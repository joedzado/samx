//! An alignment record as htslib's `bam1_t` holds it in memory, for the pileup engine and the
//! per-record work of `mpileup` (BAQ, MAPQ capping, quality tweaks).
//!
//! `data` is the record in BAM form without `block_size`. A long CIGAR kept in a `CG` tag (more
//! than 65535 operations) is moved inline as `bam_tag2cigar` does, so `cigar` always holds the
//! real operations and the offsets below are computed from it, not from the 16-bit `n_cigar`
//! field.

use std::io;

use crate::sort::record::{RawRecord, aux_get, cg_cigar, skip_aux};

pub const BAM_FPAIRED: u16 = 1;
pub const BAM_FPROPER_PAIR: u16 = 2;
pub const BAM_FUNMAP: u16 = 4;
pub const BAM_FMUNMAP: u16 = 8;
pub const BAM_FREVERSE: u16 = 16;

pub const BAM_CMATCH: u32 = 0;
pub const BAM_CINS: u32 = 1;
pub const BAM_CDEL: u32 = 2;
pub const BAM_CREF_SKIP: u32 = 3;
pub const BAM_CSOFT_CLIP: u32 = 4;
pub const BAM_CHARD_CLIP: u32 = 5;
pub const BAM_CPAD: u32 = 6;
pub const BAM_CEQUAL: u32 = 7;
pub const BAM_CDIFF: u32 = 8;

/// `bam_cigar_type`: bit 0 = consumes query, bit 1 = consumes reference.
#[inline]
pub fn cigar_type(op: u32) -> u32 {
    (0x3C1A7 >> ((op & 0xf) << 1)) & 3
}

/// `seq_nt16_table`: IUPAC letter to 4-bit code.
pub static SEQ_NT16_TABLE: [u8; 256] = {
    let mut t = [15u8; 256];
    let codes: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
    let mut i = 0;
    while i < 16 {
        t[codes[i] as usize] = i as u8;
        t[codes[i].to_ascii_lowercase() as usize] = i as u8;
        i += 1;
    }
    t[b'u' as usize] = 8;
    t[b'U' as usize] = 8;
    t
};

/// `seq_nt16_str`
pub const SEQ_NT16_STR: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

/// `seq_nt16_int`: 4-bit code to 0..=3 (ACGT) or 4.
pub const SEQ_NT16_INT: [u8; 16] = [4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4];

#[derive(Default, Clone, Debug)]
pub struct Bam {
    pub data: Vec<u8>,
    pub cigar: Vec<u32>,
    l_qname: usize,
    /// Length of the read name up to its first NUL (what `bam_get_qname` prints).
    qname_len: usize,
    seq_off: usize,
    qual_off: usize,
    aux_off: usize,
    l_qseq: usize,
    /// `pos`, `mpos` and `isize` as 64-bit values (htslib's `hts_pos_t`): from `data` when
    /// parsed, or set by [`Bam::set_wide`] for a SAM/CRAM record whose positions do not fit
    /// the 32-bit fields of the BAM layout.
    pos: i64,
    mpos: i64,
    isize: i64,
}

#[inline]
fn le_i32(b: &[u8], at: usize) -> i32 {
    i32::from_le_bytes([b[at], b[at + 1], b[at + 2], b[at + 3]])
}

impl Bam {
    /// Take `data` (a record as `bam_read1` leaves it: checked, in written form) and compute the
    /// in-memory layout. Errors when the record is shorter than its own length fields say.
    pub fn load(&mut self, data: Vec<u8>) -> io::Result<()> {
        self.data = data;
        self.parse()
    }

    /// Recompute the layout after `data` changed.
    pub fn parse(&mut self) -> io::Result<()> {
        let bad = || io::Error::new(io::ErrorKind::InvalidData, "invalid BAM record");
        if self.data.len() < 32 {
            return Err(bad());
        }
        self.cigar.clear();
        let rec: &[u8] = &self.data;
        let l_qname = rec.l_read_name();
        let n_cigar = rec.n_cigar();
        let l_qseq = rec.l_seq();
        if let Some((cg_at, arr)) = cg_cigar(rec) {
            // bam_tag2cigar: the CG array becomes the CIGAR and the tag is dropped.
            self.cigar.extend(
                arr.as_chunks::<4>()
                    .0
                    .iter()
                    .map(|c| u32::from_le_bytes(*c)),
            );
            let cig_start = 32 + l_qname;
            let aux_start = cig_start + 4 * n_cigar + l_qseq.div_ceil(2) + l_qseq;
            let tag_at = aux_start + cg_at - 2;
            let tag_end = aux_start + cg_at + 6 + arr.len();
            let mut out = Vec::with_capacity(rec.len());
            out.extend_from_slice(&rec[..cig_start]);
            for c in &self.cigar {
                out.extend_from_slice(&c.to_le_bytes());
            }
            out.extend_from_slice(&rec[cig_start + 4 * n_cigar..tag_at]);
            out.extend_from_slice(&rec[tag_end..]);
            self.data = out;
        } else {
            let s = 32 + l_qname;
            let c = self.data.get(s..s + 4 * n_cigar).ok_or_else(bad)?;
            self.cigar
                .extend(c.as_chunks::<4>().0.iter().map(|w| u32::from_le_bytes(*w)));
        }
        self.l_qname = l_qname;
        self.l_qseq = l_qseq;
        self.seq_off = 32 + l_qname + 4 * self.cigar.len();
        self.qual_off = self.seq_off + l_qseq.div_ceil(2);
        self.aux_off = self.qual_off + l_qseq;
        if self.aux_off > self.data.len() {
            return Err(bad());
        }
        let q = &self.data[32..32 + l_qname];
        self.qname_len = q.iter().position(|&b| b == 0).unwrap_or(q.len());
        self.pos = i64::from(le_i32(&self.data, 4));
        self.mpos = i64::from(le_i32(&self.data, 24));
        self.isize = i64::from(le_i32(&self.data, 28));
        Ok(())
    }

    /// Positions past the BAM layout's 32 bits (the record's own fields hold placeholders).
    pub fn set_wide(&mut self, pos: i64, mpos: i64, isize: i64) {
        self.pos = pos;
        self.mpos = mpos;
        self.isize = isize;
    }

    #[inline]
    pub fn tid(&self) -> i32 {
        le_i32(&self.data, 0)
    }
    #[inline]
    pub fn pos(&self) -> i64 {
        self.pos
    }
    #[inline]
    pub fn mapq(&self) -> u8 {
        self.data[9]
    }
    #[inline]
    pub fn set_mapq(&mut self, q: u8) {
        self.data[9] = q;
    }
    #[inline]
    pub fn flag(&self) -> u16 {
        u16::from_le_bytes([self.data[14], self.data[15]])
    }
    #[inline]
    pub fn is_rev(&self) -> bool {
        self.flag() & BAM_FREVERSE != 0
    }
    #[inline]
    pub fn l_qseq(&self) -> usize {
        self.l_qseq
    }
    #[inline]
    pub fn mtid(&self) -> i32 {
        le_i32(&self.data, 20)
    }
    #[inline]
    pub fn mpos(&self) -> i64 {
        self.mpos
    }
    #[inline]
    pub fn isize(&self) -> i64 {
        self.isize
    }
    /// `bam_get_qname` up to its NUL.
    #[inline]
    pub fn qname(&self) -> &[u8] {
        &self.data[32..32 + self.qname_len]
    }
    /// `bam_seqi`. Like htslib, an index past the sequence reads whatever bytes follow
    /// (qualities, tags); past the record it gives 0.
    #[inline]
    pub fn seqi(&self, i: usize) -> u8 {
        match self.data.get(self.seq_off + (i >> 1)) {
            Some(&b) => (b >> ((!i & 1) << 2)) & 0xf,
            None => 0,
        }
    }
    /// The packed sequence bytes.
    #[inline]
    pub fn seq(&self) -> &[u8] {
        &self.data[self.seq_off..self.qual_off]
    }
    #[inline]
    pub fn qual(&self) -> &[u8] {
        &self.data[self.qual_off..self.aux_off]
    }
    #[inline]
    pub fn qual_mut(&mut self) -> &mut [u8] {
        &mut self.data[self.qual_off..self.aux_off]
    }
    /// Base quality at `i`, reading past the qualities like htslib's `bam_get_qual(b)[i]` does
    /// (into the tags; 0 past the record).
    #[inline]
    pub fn qual_at(&self, i: usize) -> u8 {
        self.data.get(self.qual_off + i).copied().unwrap_or(0)
    }
    /// Offset of the name's end in htslib's in-memory `b->data`, which pads the name with NULs
    /// to a multiple of 4 (`l_extranul`); `data` holds it unpadded after the 32-byte core.
    #[inline]
    fn c_shift(&self) -> i64 {
        let lq = self.l_qname as i64;
        ((lq + 3) & !3) - lq - 32
    }
    /// Byte `i` of htslib's `b->data` (index from the start of the name); 0 outside it.
    fn c_byte(&self, i: i64) -> u8 {
        let lq = self.l_qname as i64;
        let padded = (lq + 3) & !3;
        if i < 0 {
            0
        } else if i < lq {
            self.data[32 + i as usize]
        } else if i < padded {
            0
        } else {
            self.data
                .get((i - padded) as usize + 32 + self.l_qname)
                .copied()
                .unwrap_or(0)
        }
    }
    /// `bam_get_qual(b)[z]` with a C `int` index: a negative one reads the bytes before the
    /// qualities (sequence, CIGAR, name) as htslib does; outside the record it gives 0.
    #[inline]
    pub fn qual_at_c(&self, z: i32) -> u8 {
        self.c_byte(self.qual_off as i64 + self.c_shift() + i64::from(z))
    }
    /// The `z` range (as `i64`) for which [`Self::qual_at_c`] reads inside the record.
    pub fn qual_c_range(&self) -> (i64, i64) {
        let q = self.qual_off as i64 + self.c_shift();
        (-q, self.data.len() as i64 + self.c_shift() - q)
    }
    /// `bam_seqi(bam_get_seq(b), z)` with a C `int` index (see [`Self::qual_at_c`]).
    #[inline]
    pub fn seqi_c(&self, z: i32) -> u8 {
        let b = self.c_byte(self.seq_off as i64 + self.c_shift() + i64::from(z >> 1));
        (b >> ((!z & 1) << 2)) & 0xf
    }
    /// Write a quality byte at `i` (ignored past the record, where htslib would write into
    /// spare buffer space).
    #[inline]
    pub fn set_qual_at(&mut self, i: usize, q: u8) {
        if let Some(b) = self.data.get_mut(self.qual_off + i) {
            *b = q;
        }
    }
    #[inline]
    pub fn aux(&self) -> &[u8] {
        &self.data[self.aux_off..]
    }
    /// `bam_cigar2rlen`
    pub fn rlen(&self) -> i64 {
        self.cigar
            .iter()
            .filter(|&&c| cigar_type(c & 0xf) & 2 != 0)
            .map(|&c| i64::from(c >> 4))
            .sum()
    }
    /// `bam_endpos`
    pub fn endpos(&self) -> i64 {
        let rlen = if self.flag() & BAM_FUNMAP != 0 {
            0
        } else {
            self.rlen()
        };
        self.pos() + if rlen == 0 { 1 } else { rlen }
    }

    /// `bam_aux_get`: the value (type byte first) of `tag`, or `None` when absent or the tags
    /// are corrupt.
    pub fn aux_get(&self, tag: &[u8; 2]) -> Option<&[u8]> {
        let aux = self.aux();
        let s = aux_get(aux, *tag).ok()??;
        Some(&aux[s..])
    }

    /// Offset in `data` of the start (`tag[0]`) of tag `tag`, and of the end of its value.
    fn aux_span(&self, tag: &[u8; 2]) -> Option<(usize, usize)> {
        let aux = self.aux();
        let s = aux_get(aux, *tag).ok()??;
        let e = skip_aux(aux, s)?;
        Some((self.aux_off + s - 2, self.aux_off + e))
    }

    /// `bam_aux_del` of `tag` (if present).
    pub fn aux_del(&mut self, tag: &[u8; 2]) {
        if let Some((s, e)) = self.aux_span(tag) {
            self.data.drain(s..e);
        }
    }

    /// `bam_aux_append`
    pub fn aux_append(&mut self, tag: &[u8; 2], typ: u8, value: &[u8]) {
        self.data.extend_from_slice(tag);
        self.data.push(typ);
        self.data.extend_from_slice(value);
    }

    /// Change the type byte of `tag` (BQ <-> ZQ renaming in place, as `sam_prob_realn` does).
    pub fn aux_rename(&mut self, tag: &[u8; 2], new: &[u8; 2]) {
        if let Some((s, _)) = self.aux_span(tag) {
            self.data[s] = new[0];
            self.data[s + 1] = new[1];
        }
    }

    /// Offset of the value bytes (after the type byte) of a `Z` tag `tag`.
    pub fn aux_z_offset(&self, tag: &[u8; 2]) -> Option<usize> {
        let (s, _) = self.aux_span(tag)?;
        Some(s + 3)
    }
}
