//! A record as `bam2fq` holds it: the raw BAM bytes (as `from_bam_block` leaves them) in the
//! shape htslib keeps in memory. A CIGAR of more than 65535 operations is held aside (htslib
//! holds it inline and has no `CG` tag), so the aux data here is exactly htslib's.

use samx_core::sort::record::RawRecord;

pub use samx_core::sort::record::{BAM_FPAIRED, BAM_FREVERSE, BAM_FUNMAP};

pub const BAM_FREAD1: u16 = 64;
pub const BAM_FREAD2: u16 = 128;
pub const BAM_FSECONDARY: u16 = 256;
pub const BAM_FQCFAIL: u16 = 512;
pub const BAM_FSUPPLEMENTARY: u16 = 2048;

#[derive(Default, Clone)]
pub struct Rec {
    pub data: Vec<u8>,
    /// The real CIGAR when it is too long for the record's own field.
    pub long_cigar: Option<Vec<u32>>,
}

impl Rec {
    /// Take `raw` (written form) into memory form.
    pub fn load(&mut self, raw: &mut Vec<u8>) {
        std::mem::swap(&mut self.data, raw);
        self.fix_long_cigar();
    }

    /// Copy `raw` (written form) in, in memory form.
    pub fn load_from(&mut self, raw: &[u8]) {
        self.data.clear();
        self.data.extend_from_slice(raw);
        self.fix_long_cigar();
    }

    fn fix_long_cigar(&mut self) {
        self.long_cigar = None;
        if self.data.n_cigar() != 2 {
            return;
        }
        let full_aux = self.data.aux().len();
        let (cigar, aux) = samx_core::raw::mem_view(&self.data);
        if aux.len() == full_aux {
            return;
        }
        let ops = cigar
            .as_chunks::<4>()
            .0
            .iter()
            .map(|c| u32::from_le_bytes(*c))
            .collect();
        let keep = self.data.len() - full_aux + aux.len();
        self.long_cigar = Some(ops);
        self.data.truncate(keep);
    }

    #[inline]
    pub fn flag(&self) -> u16 {
        self.data.flag()
    }

    #[inline]
    pub fn l_seq(&self) -> usize {
        self.data.l_seq()
    }

    /// `bam_get_qname` as a C string.
    #[inline]
    pub fn qname(&self) -> &[u8] {
        self.data.qname()
    }

    #[inline]
    pub fn cigar_off(&self) -> usize {
        32 + self.data.l_read_name()
    }

    #[inline]
    pub fn seq_off(&self) -> usize {
        self.cigar_off() + 4 * self.data.n_cigar()
    }

    #[inline]
    pub fn qual_off(&self) -> usize {
        self.seq_off() + self.l_seq().div_ceil(2)
    }

    #[inline]
    pub fn aux_off(&self) -> usize {
        self.qual_off() + self.l_seq()
    }

    #[inline]
    pub fn seq_bytes(&self) -> &[u8] {
        let s = self.seq_off();
        &self.data[s..s + self.l_seq().div_ceil(2)]
    }

    #[inline]
    pub fn quals(&self) -> &[u8] {
        let s = self.qual_off();
        &self.data[s..s + self.l_seq()]
    }

    #[inline]
    pub fn quals_mut(&mut self) -> &mut [u8] {
        let s = self.qual_off();
        let l = self.l_seq();
        &mut self.data[s..s + l]
    }

    #[inline]
    pub fn aux(&self) -> &[u8] {
        &self.data[self.aux_off()..]
    }

    /// The CIGAR operations htslib holds.
    pub fn cigar(&self) -> Vec<u32> {
        match &self.long_cigar {
            Some(c) => c.clone(),
            None => self
                .data
                .cigar_bytes()
                .as_chunks::<4>()
                .0
                .iter()
                .map(|c| u32::from_le_bytes(*c))
                .collect(),
        }
    }

    /// `bam_get_qual(b)[0]`: the first quality, or what lies there when the read has no bases
    /// (the first aux byte; past the data htslib reads stale memory, taken as not 0xff).
    #[inline]
    pub fn first_qual_byte(&self) -> u8 {
        self.data.get(self.qual_off()).copied().unwrap_or(0)
    }

    /// htslib's `l_data` for this record (read name padded to 4 bytes, CIGAR inline).
    pub fn mem_len(&self) -> usize {
        let l_qname = self.data.l_read_name();
        let extranul = (4 - l_qname % 4) % 4;
        let cig_extra = self
            .long_cigar
            .as_ref()
            .map_or(0, |c| 4 * c.len() - 4 * self.data.n_cigar());
        self.data.len() - 32 + extranul + cig_extra
    }
}
