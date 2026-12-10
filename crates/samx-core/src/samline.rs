//! Fast path for SAM record lines: the fields `depth`, `coverage`, `flagstat` and `idxstats` use, straight from the
//! text, without building a noodles `RecordBuf` (most of the cost of reading SAM).
//!
//! The parser is deliberately strict: it accepts only lines it can prove noodles would accept
//! with the same values, including every optional field. Anything else (`B` arrays, unusual
//! numbers, unknown reference names, CR line ends, ...) returns `None` and the caller parses
//! that line with noodles, so behaviour, errors included, is exactly that of the noodles path.
//! The `sam_records` fuzz target checks the two against each other.

use std::collections::HashMap;

use crate::rawbam::{self, RefSeq};

/// The record fields `depth` and `coverage` use, in htslib's `bam1_core_t` terms.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Rec {
    pub tid: i32,
    /// 0-based; -1 when unset.
    pub pos: i64,
    pub flag: u16,
    /// 255 when unavailable, as BAM stores it.
    pub mapq: u8,
    pub mtid: i32,
    pub mpos: i64,
    pub l_qseq: usize,
    /// BAM-encoded operations (`len << 4 | op`).
    pub cigar: Vec<u32>,
    /// Base qualities (only filled when asked for); 0xFF for each base when the record has
    /// none, as htslib stores a `*` QUAL.
    pub qual: Vec<u8>,
    /// Read name (only filled when asked for).
    pub qname: Vec<u8>,
}

impl Rec {
    /// `bam_endpos`: 0-based exclusive end; unmapped or zero-length alignments span one base.
    pub fn endpos(&self) -> i64 {
        let rlen = if self.flag & 4 != 0 { 0 } else { self.rlen() };
        self.pos + if rlen == 0 { 1 } else { rlen }
    }

    /// `bam_cigar2rlen`.
    pub fn rlen(&self) -> i64 {
        self.cigar
            .iter()
            .filter(|&&c| rawbam::cigar_type(c & 0xf) & 2 != 0)
            .map(|&c| i64::from(c >> 4))
            .sum()
    }

    /// `bam_cigar2qlen`.
    pub fn qlen(&self) -> i64 {
        self.cigar
            .iter()
            .filter(|&&c| rawbam::cigar_type(c & 0xf) & 1 != 0)
            .map(|&c| i64::from(c >> 4))
            .sum()
    }
}

/// Which optional fields to fill.
#[derive(Clone, Copy, Debug, Default)]
pub struct Need {
    pub qual: bool,
    pub qname: bool,
}

pub struct SamParser {
    names: HashMap<Vec<u8>, i32>,
    /// The last reference name looked up (records come sorted, so mostly a hit).
    last: (Vec<u8>, i32),
}

/// QNAME characters, `[!-?A-~]`.
fn qname_ok(s: &[u8]) -> bool {
    s.iter().fold(true, |a, &c| {
        a & (c.wrapping_sub(b'!') <= b'?' - b'!' || c.wrapping_sub(b'A') <= b'~' - b'A')
    })
}

/// SEQ characters the fast path takes: letters and `=`.
fn seq_ok(s: &[u8]) -> bool {
    s.iter().fold(true, |a, &c| {
        a & ((c | 0x20).wrapping_sub(b'a') < 26 || c == b'=')
    })
}

/// Every byte in `lo..=hi`.
fn all_in(s: &[u8], lo: u8, hi: u8) -> bool {
    s.iter()
        .fold(true, |a, &c| a & (c.wrapping_sub(lo) <= hi - lo))
}

/// Unsigned decimal of at most 10 digits, no sign, `<= max`.
fn uint(s: &[u8], max: u64) -> Option<u64> {
    if s.is_empty() || s.len() > 10 {
        return None;
    }
    let mut v: u64 = 0;
    for &c in s {
        if !c.is_ascii_digit() {
            return None;
        }
        v = v * 10 + u64::from(c - b'0');
    }
    (v <= max).then_some(v)
}

/// Signed decimal in `i32` range (optional leading `-` only).
fn int32(s: &[u8]) -> bool {
    let (neg, d) = match s.split_first() {
        Some((b'-', d)) => (true, d),
        _ => (false, s),
    };
    let lim = if neg { 1u64 << 31 } else { (1u64 << 31) - 1 };
    uint(d, lim).is_some()
}

/// `-?D+(.D+)?([eE][-+]?D{1,2})?` with at most 10 mantissa digits: always a finite `f32`.
fn simple_float(s: &[u8]) -> bool {
    let mut i = usize::from(s.first() == Some(&b'-'));
    let digits = |i: &mut usize| {
        let st = *i;
        while *i < s.len() && s[*i].is_ascii_digit() {
            *i += 1;
        }
        *i - st
    };
    let mut n = digits(&mut i);
    if n == 0 {
        return false;
    }
    if i < s.len() && s[i] == b'.' {
        i += 1;
        let f = digits(&mut i);
        if f == 0 {
            return false;
        }
        n += f;
    }
    if n > 10 {
        return false;
    }
    if i < s.len() && (s[i] == b'e' || s[i] == b'E') {
        i += 1;
        if i < s.len() && (s[i] == b'-' || s[i] == b'+') {
            i += 1;
        }
        let e = digits(&mut i);
        if e == 0 || e > 2 {
            return false;
        }
        // 10 digits and e+29 stay below f32::MAX.
        let exp = &s[i - e..i];
        if s[i - e - 1] != b'-' && (exp.len() == 2 && exp > b"28".as_slice()) {
            return false;
        }
    }
    i == s.len()
}

/// One optional field `TG:T:VALUE` of a type the fast path handles.
fn aux_ok(f: &[u8]) -> Option<[u8; 2]> {
    if f.len() < 5 || f[2] != b':' || f[4] != b':' {
        return None;
    }
    if !f[0].is_ascii_alphabetic() || !f[1].is_ascii_alphanumeric() {
        return None;
    }
    let v = &f[5..];
    let ok = match f[3] {
        b'A' => v.len() == 1 && all_in(v, b'!', b'~'),
        b'i' => int32(v),
        b'f' => simple_float(v),
        b'Z' => !v.is_empty() && all_in(v, b' ', b'~'),
        b'H' => {
            !v.is_empty()
                && v.len().is_multiple_of(2)
                && v.iter()
                    .all(|c| c.is_ascii_digit() || (b'A'..=b'F').contains(c))
        }
        _ => false,
    };
    ok.then_some([f[0], f[1]])
}

fn cigar_code(c: u8) -> Option<u32> {
    Some(match c {
        b'M' => 0,
        b'I' => 1,
        b'D' => 2,
        b'N' => 3,
        b'S' => 4,
        b'H' => 5,
        b'P' => 6,
        b'=' => 7,
        b'X' => 8,
        _ => return None,
    })
}

/// Tab-separated fields, found with `memchr`.
struct Fields<'a> {
    s: &'a [u8],
    done: bool,
}

impl<'a> Iterator for Fields<'a> {
    type Item = &'a [u8];

    fn next(&mut self) -> Option<&'a [u8]> {
        if self.done {
            return None;
        }
        match memchr::memchr(b'\t', self.s) {
            Some(i) => {
                let f = &self.s[..i];
                self.s = &self.s[i + 1..];
                Some(f)
            }
            None => {
                self.done = true;
                Some(self.s)
            }
        }
    }
}

/// FLAG of a SAM line noodles accepted. noodles keeps only the 12 defined bits; htslib keeps
/// all 16, and so do `depth` and `coverage` filters.
pub fn text_flag(line: &[u8]) -> Option<u16> {
    let mut it = Fields {
        s: line,
        done: false,
    };
    it.next()?;
    sam_flag(it.next()?)
}

/// A whole FLAG field as htslib's `parse_sam_flag` reads it: decimal from `1`-`9`, and from a
/// leading `0` `strtoul(v, &end, 0)`, so octal (`016` is 14), or hex after `0x`/`0X`. `None`
/// where `sam_parse1` fails: a field it does not consume to the end (`09`), or over 16 bits.
#[inline]
pub fn sam_flag(s: &[u8]) -> Option<u16> {
    let digits = |d: &[u8], radix: u32| {
        let mut v: u32 = 0;
        for &c in d {
            v = v * radix + (c as char).to_digit(radix)?;
            if v > 0xffff {
                return None;
            }
        }
        Some(v)
    };
    let v = match s {
        [b'0'] => 0,
        [b'0', b'x' | b'X', d @ ..] if !d.is_empty() => digits(d, 16)?,
        [b'0', d @ ..] => digits(d, 8)?,
        _ => uint(s, 0xffff)? as u32,
    };
    u16::try_from(v).ok()
}

/// [`warn_fixups`]: `mapped query cannot have zero coordinate`.
pub const WARN_POS: u8 = 1;
/// [`warn_fixups`]: `mapped query must have a CIGAR`.
pub const WARN_CIGAR: u8 = 2;
/// [`warn_fixups`]: `mapped mate cannot have zero coordinate`.
pub const WARN_MPOS: u8 = 4;

/// htslib `sam_parse1`'s warnings for the repairs it makes to a line it reads (`warn`: the
/// `WARN_*` bits), in its order. For fast paths, once they take the line.
#[cold]
pub fn warn_fixups(warn: u8) {
    use noodles::sam::samx_log::log;
    if warn & WARN_POS != 0 {
        log(b"[W::sam_parse1] mapped query cannot have zero coordinate; treated as unmapped");
    }
    if warn & WARN_CIGAR != 0 {
        log(b"[W::sam_parse1] mapped query must have a CIGAR; treated as unmapped");
    }
    if warn & WARN_MPOS != 0 {
        log(b"[W::sam_parse1] mapped mate cannot have zero coordinate; treated as unmapped");
    }
}

impl SamParser {
    pub fn new(refs: &[RefSeq]) -> Self {
        let mut names = HashMap::with_capacity(refs.len());
        for (i, r) in refs.iter().enumerate() {
            names.entry(r.name.clone()).or_insert(i as i32);
        }
        Self {
            names,
            last: (Vec::new(), -1),
        }
    }

    fn tid(&mut self, name: &[u8]) -> Option<i32> {
        if name == b"*" {
            return Some(-1);
        }
        if name == self.last.0.as_slice() && !name.is_empty() {
            return Some(self.last.1);
        }
        let t = *self.names.get(name)?;
        self.last = (name.to_vec(), t);
        Some(t)
    }

    /// Parse `line` (no trailing newline) into `rec`; `None` means "let noodles do it".
    pub fn parse(&mut self, line: &[u8], need: Need, rec: &mut Rec) -> Option<()> {
        let mut it = Fields {
            s: line,
            done: false,
        };
        let qname = it.next()?;
        if qname.is_empty() || qname.len() > 254 || qname == b"*" || !qname_ok(qname) {
            return None;
        }
        let flag = sam_flag(it.next()?)?;
        let tid = self.tid(it.next()?)?;
        let pos = uint(it.next()?, i32::MAX as u64)? as i64 - 1;
        let mapq = uint(it.next()?, 255)? as u8;
        let cigar = it.next()?;
        let rnext = it.next()?;
        let mtid = if rnext == b"=" {
            if tid < 0 {
                return None;
            }
            tid
        } else {
            self.tid(rnext)?
        };
        let mpos = uint(it.next()?, i32::MAX as u64)? as i64 - 1;
        if !int32(it.next()?) {
            return None;
        }
        let seq = it.next()?;
        let qual = it.next()?;
        if seq.is_empty() || qual.is_empty() {
            return None;
        }
        let mut tags: [[u8; 2]; 32] = [[0; 2]; 32];
        for (n_tags, f) in it.enumerate() {
            let t = aux_ok(f)?;
            if n_tags == tags.len() || tags[..n_tags].contains(&t) {
                return None;
            }
            tags[n_tags] = t;
        }
        let l_qseq = if seq == b"*" {
            0
        } else {
            if !seq_ok(seq) {
                return None;
            }
            seq.len()
        };
        let has_qual = qual != b"*";
        if has_qual && (qual.len() != l_qseq || !all_in(qual, b'!', b'~')) {
            return None;
        }
        rec.cigar.clear();
        if cigar != b"*" {
            let mut len: u32 = 0;
            let mut nd = 0;
            let mut qlen = 0u64;
            for &c in cigar {
                if c.is_ascii_digit() {
                    nd += 1;
                    if nd > 9 {
                        return None;
                    }
                    len = len * 10 + u32::from(c - b'0');
                } else {
                    if nd == 0 || len >= 1 << 28 {
                        return None;
                    }
                    let op = cigar_code(c)?;
                    if matches!(op, 0 | 1 | 4 | 7 | 8) {
                        qlen += u64::from(len);
                    }
                    rec.cigar.push((len << 4) | op);
                    len = 0;
                    nd = 0;
                }
            }
            if nd != 0 || rec.cigar.is_empty() {
                return None;
            }
            // htslib fails the line (noodles reports it as htslib does).
            if l_qseq > 0 && qlen != l_qseq as u64 {
                return None;
            }
        }
        // htslib's repairs are the caller's; its warnings for them are written here.
        let mut warn = 0u8;
        let fixed_tid = if tid >= 0 && pos < 0 {
            warn |= WARN_POS;
            -1
        } else {
            tid
        };
        if rec.cigar.is_empty() && flag & 4 == 0 && fixed_tid >= 0 {
            warn |= WARN_CIGAR;
        }
        if mpos < 0 && (if rnext == b"=" { fixed_tid } else { mtid }) >= 0 {
            warn |= WARN_MPOS;
        }
        if warn != 0 {
            warn_fixups(warn);
        }
        rec.tid = tid;
        rec.pos = pos;
        rec.flag = flag;
        rec.mapq = mapq;
        rec.mtid = mtid;
        rec.mpos = mpos;
        rec.l_qseq = l_qseq;
        rec.qual.clear();
        if need.qual {
            if has_qual {
                rec.qual.extend(qual.iter().map(|&c| c - 33));
            } else {
                rec.qual.resize(l_qseq, 0xff);
            }
        }
        rec.qname.clear();
        if need.qname {
            rec.qname.extend_from_slice(qname);
        }
        Some(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn floats() {
        for ok in ["1", "-1.5", "3.25e10", "1E-30", "0.0001", "9999999999e28"] {
            assert!(simple_float(ok.as_bytes()), "{ok}");
        }
        for bad in [
            "", "-", "1.", ".5", "1e", "1e100", "1e29", "nan", "inf", "+1", "1.0.0",
        ] {
            assert!(!simple_float(bad.as_bytes()), "{bad}");
        }
    }

    #[test]
    fn line() {
        let refs = [RefSeq {
            name: b"chr1".to_vec(),
            len: 100,
        }];
        let mut p = SamParser::new(&refs);
        let need = Need {
            qual: true,
            qname: true,
        };
        let mut r = Rec::default();
        let l = b"r1\t99\tchr1\t5\t60\t2S3M1D2M\t=\t20\t30\tACGTACG\tIIIII#I\tNM:i:1\tXZ:Z:a b";
        assert!(p.parse(l, need, &mut r).is_some());
        assert_eq!((r.tid, r.pos, r.mtid, r.mpos, r.l_qseq), (0, 4, 0, 19, 7));
        assert_eq!(r.cigar, vec![(2 << 4) | 4, 3 << 4, (1 << 4) | 2, 2 << 4]);
        assert_eq!(r.qual[5], 2);
        assert!(
            p.parse(b"r1\t0\tchrX\t5\t60\t*\t*\t0\t0\t*\t*", need, &mut r)
                .is_none()
        );
        assert!(
            p.parse(
                b"r1\t0\tchr1\t5\t60\t*\t*\t0\t0\t*\t*\tXB:B:c,1",
                need,
                &mut r
            )
            .is_none()
        );
        assert!(
            p.parse(b"r1\t0\tchr1\t5\t60\t*\t*\t0\t0\t*\t*\r", need, &mut r)
                .is_none()
        );
    }
}
