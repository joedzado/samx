//! `calmd -r` / `-C`: htslib's `sam_prob_realn` and `sam_cap_mapq` from the shared pileup
//! engine ([`samx_core::pileup::baq`]), on records in written form (a long CIGAR as a
//! placeholder plus a trailing `CG` tag).

use samx_core::pileup::Bam;
use samx_core::pileup::baq as core;

#[derive(Default)]
pub struct Baq {
    work: core::Baq,
    bam: Bam,
}

/// `bam_cigar2rlen`
fn ref_len(cigar: &[u32]) -> u32 {
    cigar
        .iter()
        .filter(|&&c| samx_core::pileup::bam::cigar_type(c & 0xf) & 2 != 0)
        .fold(0u32, |a, &c| a.wrapping_add(c >> 4))
}

impl Baq {
    /// Move `rec` into the in-memory form; `false` (with `rec` untouched) when it does not parse.
    fn load(&mut self, rec: &mut Vec<u8>) -> bool {
        if self.bam.load(std::mem::take(rec)).is_err() {
            *rec = std::mem::take(&mut self.bam.data);
            return false;
        }
        true
    }

    /// Back to written form: a CIGAR over 65535 operations goes to a `CG:B,I` tag at the end,
    /// with the `<l_qseq>S<rlen>N` placeholder inline (`bam_write1`).
    fn store(&mut self, rec: &mut Vec<u8>) {
        let data = std::mem::take(&mut self.bam.data);
        let n = self.bam.cigar.len();
        if n <= 0xffff {
            *rec = data;
            return;
        }
        let cig = 32 + data[8] as usize;
        let l_qseq = u32::from_le_bytes([data[16], data[17], data[18], data[19]]);
        rec.clear();
        rec.extend_from_slice(&data[..cig]);
        rec[12..14].copy_from_slice(&2u16.to_le_bytes());
        rec.extend_from_slice(&(l_qseq << 4 | 4).to_le_bytes());
        rec.extend_from_slice(&(ref_len(&self.bam.cigar) << 4 | 3).to_le_bytes());
        rec.extend_from_slice(&data[cig + 4 * n..]);
        rec.extend_from_slice(b"CGBI");
        rec.extend_from_slice(&(n as u32).to_le_bytes());
        for c in &self.bam.cigar {
            rec.extend_from_slice(&c.to_le_bytes());
        }
    }

    /// `sam_prob_realn(b, ref, len, flag)`; `rf` is the whole reference sequence.
    pub fn realn(&mut self, rec: &mut Vec<u8>, rf: &[u8], flag: i32) -> i32 {
        if !self.load(rec) {
            return -1;
        }
        let r = self.work.realn(&mut self.bam, rf, flag);
        self.store(rec);
        r
    }

    /// `sam_cap_mapq(b, ref, len, thres)`.
    pub fn cap_mapq(&mut self, rec: &mut Vec<u8>, rf: &[u8], thres: i32) -> i32 {
        if !self.load(rec) {
            return i32::MAX;
        }
        let q = core::cap_mapq(&self.bam, rf, thres);
        self.store(rec);
        q
    }
}
