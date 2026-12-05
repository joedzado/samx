//! `embed_ref=2`: a reference made from the reads of one slice, a port of htslib 1.25
//! `cram_generate_reference` (`cram/cram_encode.c`). Where a read has `MD:Z`, the reference bases
//! follow from it; elsewhere the majority base wins.
//!
//! The consensus decides which `MD`/`NM` tags the encoder can drop (htslib's decoder
//! regenerates those at the end of the tags), so it must match htslib's base for base,
//! including its quirks: a failed `MD` walk keeps the bases it wrote, `N` CIGAR operations do not
//! advance the `MD` walk, and the buffer starts out sized to the last read's position plus its
//! length.

use super::encode::{Consensus, cigar_and_aux};
use crate::sort::record::{RawRecord, aux_get};

/// Why no consensus could be made.
#[derive(Debug, PartialEq, Eq)]
pub(super) enum Fail {
    /// Logged by htslib as "Cannot build reference with unsorted data".
    Unsorted,
    Other,
}

type Hist = [u8; 6];

struct Buf {
    /// 0-based position of `refs[0]`.
    start: i64,
    /// One past the last position covered (0-based, htslib's `ref_end`).
    end: i64,
    /// Allocated end (`ref_end_alloc`).
    alloc: i64,
    refs: Vec<u8>,
    hist: Vec<Hist>,
}

impl Buf {
    /// `extend_ref`: make room for position `pos`; `Err` on failure.
    fn extend(&mut self, pos: i64) -> Result<(), ()> {
        if self.end < pos && pos < self.alloc {
            self.end = pos;
        }
        if pos < self.start {
            return Err(());
        }
        if pos < self.alloc {
            return Ok(());
        }
        if pos - self.start > u32::MAX as i64 {
            return Err(());
        }
        let new_end = self.start + (1000.0 + (pos - self.start) as f64 * 1.5) as i64;
        if new_end - self.start > (u32::MAX / 6 / 8) as i64 {
            return Err(());
        }
        let n = (new_end - self.start) as usize;
        // htslib leaves one more byte for the reference (zero here).
        self.refs.resize(n + 1, 0);
        self.hist.resize(n, [0; 6]);
        self.alloc = new_end;
        if self.end < pos {
            self.end = pos;
        }
        Ok(())
    }
}

const BAM_CMATCH: u32 = 0;
const BAM_CDEL: u32 = 2;
const BAM_CEQUAL: u32 = 7;
const BAM_CDIFF: u32 = 8;
/// `seq_nt16_str`
const NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
/// Operations the MD walk skips: I, N, S, H, P, B and the undefined ones.
const CIG_SKIP: [bool; 16] = [
    false, true, false, true, true, true, true, false, false, true, true, true, true, true, true,
    true,
];

fn consumes_query(op: u32) -> bool {
    (0x3C1A7u32 >> (op << 1)) & 1 != 0
}

#[inline]
fn seqi(seq: &[u8], i: usize) -> u8 {
    (seq[i >> 1] >> ((!i & 1) << 2)) & 0xf
}

/// `next_cigar_op`
struct CigarWalk<'a> {
    cigar: &'a [u32],
    ind: usize,
    op: u32,
    len: u32,
}

impl CigarWalk<'_> {
    fn next(&mut self, iseq: &mut i64) -> Option<u32> {
        loop {
            while self.len == 0 {
                if self.ind < self.cigar.len() {
                    self.op = self.cigar[self.ind] & 0xf;
                    self.len = self.cigar[self.ind] >> 4;
                    self.ind += 1;
                } else {
                    return None;
                }
            }
            if CIG_SKIP[self.op as usize] {
                if consumes_query(self.op) {
                    *iseq += i64::from(self.len);
                }
                self.len = 0;
                continue;
            }
            self.len -= 1;
            return Some(self.op);
        }
    }
}

/// `hts_str2uint(MD, &end, 31, &overflow)`: digits at `md[*i..]`.
fn str2uint31(md: &[u8], i: &mut usize) -> Option<i64> {
    let mut n: i64 = 0;
    let mut overflow = false;
    while *i < md.len() && md[*i].is_ascii_digit() {
        let d = i64::from(md[*i] - b'0');
        if !overflow && n * 10 + d <= i64::from(i32::MAX) {
            n = n * 10 + d;
        } else {
            overflow = true;
        }
        *i += 1;
    }
    (!overflow).then_some(n)
}

/// `cram_add_to_ref_MD`: `Ok` when the walk finished (whatever it wrote stays either way).
fn add_md(b: &[u8], cigar: &[u32], seq: &[u8], buf: &mut Buf, md: &[u8]) -> Result<(), ()> {
    let l_qseq = b.l_seq() as i64;
    let pos = b.pos() as i64;
    let rlen: i64 = cigar
        .iter()
        .filter(|&&c| (0x3C1A7u32 >> ((c & 0xf) << 1)) & 2 != 0)
        .map(|&c| i64::from(c >> 4))
        .sum();
    let rseq_end = pos + if rlen != 0 { rlen } else { l_qseq };
    if l_qseq == 0 {
        buf.extend(rseq_end)?;
    }
    let mut w = CigarWalk {
        cigar,
        ind: 0,
        op: 0,
        len: 0,
    };
    let mut iseq: i64 = 0;
    let mut iref = pos - buf.start;
    let mut i = 0usize;
    // The tag value ends at its NUL.
    let md = &md[..md.iter().position(|&c| c == 0).unwrap_or(md.len())];
    while iseq < l_qseq && i < md.len() {
        let c = md[i];
        if c.is_ascii_digit() {
            let mut len = str2uint31(md, &mut i).ok_or(())?;
            buf.extend(iref + buf.start + len)?;
            while iseq < l_qseq && len > 0 {
                let op = w.next(&mut iseq).ok_or(())?;
                if op != BAM_CMATCH && op != BAM_CEQUAL {
                    return Err(());
                }
                w.len += 1;
                loop {
                    w.len -= 1;
                    buf.refs[iref as usize] = NT16[seqi(seq, iseq as usize) as usize];
                    iref += 1;
                    iseq += 1;
                    len -= 1;
                    if !(w.len > 0 && iseq < l_qseq && len > 0) {
                        break;
                    }
                }
            }
            if len > 0 {
                return Err(());
            }
        } else if c == b'^' {
            i += 1;
            while i < md.len() && md[i].is_ascii_alphabetic() {
                buf.extend(iref + buf.start)?;
                if w.next(&mut iseq) != Some(BAM_CDEL) {
                    return Err(());
                }
                buf.refs[iref as usize] = md[i] & !0x20;
                iref += 1;
                i += 1;
            }
        } else {
            buf.extend(iref + buf.start)?;
            match w.next(&mut iseq) {
                Some(BAM_CMATCH) | Some(BAM_CDIFF) => {}
                _ => return Err(()),
            }
            buf.refs[iref as usize] = c & !0x20;
            iref += 1;
            i += 1;
            iseq += 1;
        }
    }
    Ok(())
}

/// `cram_add_to_ref`
fn add(b: &[u8], buf: &mut Buf) -> Result<(), ()> {
    let (cigar, aux) = cigar_and_aux(b);
    let l_qseq = b.l_seq() as i64;
    let seq_off = 32 + b.l_read_name() + 4 * b.n_cigar();
    let seq = &b[seq_off..seq_off + (l_qseq as usize).div_ceil(2)];
    if let Ok(Some(t)) = aux_get(&aux, *b"MD")
        && aux[t] == b'Z'
        && add_md(b, &cigar, seq, buf, &aux[t + 1..]).is_ok()
    {
        return Ok(());
    }
    // Majority vote from SEQ and CIGAR.
    const L16: [usize; 16] = [4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4];
    let mut iseq: i64 = 0;
    let mut iref = b.pos() as i64 - buf.start;
    for &c in &cigar {
        let len = i64::from(c >> 4);
        match c & 0xf {
            1 | 4 => iseq += len,
            0 | 7 | 8 => {
                buf.extend(iref + buf.start + len)?;
                if iseq + len <= l_qseq {
                    for _ in 0..len {
                        let h = &mut buf.hist[iref as usize];
                        if h[5] < u8::MAX {
                            h[5] += 1;
                            h[L16[seqi(seq, iseq as usize) as usize]] += 1;
                        }
                        iref += 1;
                        iseq += 1;
                    }
                } else {
                    iseq += len;
                    iref += len;
                }
            }
            2 | 3 => {
                buf.extend(iref + buf.start + len)?;
                iref += len;
            }
            _ => {}
        }
    }
    Ok(())
}

/// `cram_generate_reference` for the records of one slice, then the `ref_end` clamp to the
/// `@SQ` length `ln` (0 when unknown).
pub(super) fn generate(recs: &[&[u8]], ln: i64) -> Result<Consensus, Fail> {
    let (first, last) = match (recs.first(), recs.last()) {
        (Some(f), Some(l)) => (*f, *l),
        _ => return Err(Fail::Other),
    };
    let start = first.pos() as i64;
    if start < 0 {
        return Err(Fail::Other);
    }
    let mut buf = Buf {
        start,
        end: 0,
        alloc: 0,
        refs: Vec::new(),
        hist: Vec::new(),
    };
    buf.extend(last.pos() as i64 + last.l_seq() as i64)
        .map_err(|()| Fail::Other)?;
    let mut nbase: u64 = 0;
    let mut last_pos: i64 = -1;
    for &b in recs {
        let pos = b.pos() as i64;
        if pos < last_pos {
            return Err(Fail::Unsorted);
        }
        last_pos = pos;
        nbase += b.l_seq() as u64;
        add(b, &mut buf).map_err(|()| Fail::Other)?;
    }
    if (nbase as f64) < 0.01 * (buf.end - buf.start) as f64 {
        return Err(Fail::Other);
    }
    let n = (buf.end - buf.start).max(0) as usize;
    for i in 0..n {
        if buf.refs[i] == 0 {
            let h = &buf.hist[i];
            let (mut max_v, mut max_j) = (0u8, 4usize);
            for (j, &v) in h[..4].iter().enumerate() {
                if max_v < v {
                    max_v = v;
                    max_j = j;
                }
            }
            buf.refs[i] = b"ACGTN"[max_j];
        }
    }
    let mut end = buf.end + 1;
    if ln > 0 && end > ln {
        end = ln;
    }
    // Keep what htslib can read: the filled part and zeroes after it.
    buf.refs.truncate(n + 1);
    Ok(Consensus {
        seq: buf.refs,
        start: start + 1,
        end,
    })
}
