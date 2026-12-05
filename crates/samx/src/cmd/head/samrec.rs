//! SAM record lines as htslib's `sam_parse1` reads them and `sam_format1` prints them.
//!
//! noodles parses the line (as everywhere else in samx), after htslib's lenient handling of
//! unknown reference names (treated as `*`, with a warning). Then htslib's repairs: a reference
//! without a position, or none at all, makes the read unmapped; so does a missing CIGAR; a mate
//! without a position has no reference. A CIGAR must agree with a non-empty SEQ, and FLAG keeps
//! all 16 bits (noodles keeps the 12 defined ones).

use noodles::sam;
use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record::Flags;
use samx_core::header::Header;

use crate::cmd::quickcheck::detect::NT16;

pub struct Parser {
    header: Header,
    n_targets: usize,
    rb: RecordBuf,
    scratch: Vec<u8>,
}

impl Parser {
    /// A parser for records against these references (name, length). `None` when noodles
    /// cannot represent them.
    pub fn new(refs: &[(Vec<u8>, i64)]) -> Option<Self> {
        let mut text = Vec::new();
        for (name, len) in refs {
            text.extend_from_slice(b"@SQ\tSN:");
            text.extend_from_slice(name);
            text.extend_from_slice(format!("\tLN:{len}\n").as_bytes());
        }
        let header = Header::from_text(text).ok()?;
        if header.parsed().reference_sequences().len() != refs.len() {
            return None;
        }
        Some(Self {
            header,
            n_targets: refs.len(),
            rb: RecordBuf::default(),
            scratch: Vec::new(),
        })
    }

    fn known(&self, name: &[u8]) -> bool {
        self.header
            .parsed()
            .reference_sequences()
            .contains_key(name)
    }

    /// Parse one line (without its newline) and append its SAM text (with `\n`) to `out`.
    pub fn format(&mut self, line: &[u8], out: &mut Vec<u8>) -> Result<(), String> {
        let bad = |m: &str| Err(format!("[E::sam_parse1] {m}"));
        let mut fields: Vec<&[u8]> = line.splitn(12, |&b| b == b'\t').collect();
        if fields.len() < 11 {
            return bad("missing SAM fields");
        }
        if fields[2] != b"*" {
            if self.n_targets == 0 {
                return bad("no SQ lines present in the header");
            }
            if !self.known(fields[2]) {
                eprintln!(
                    "[W::sam_parse1] unrecognized reference name \"{}\"; treated as unmapped",
                    String::from_utf8_lossy(fields[2])
                );
                fields[2] = b"*";
            }
        }
        if fields[6] != b"=" && fields[6] != b"*" && !self.known(fields[6]) {
            eprintln!(
                "[W::sam_parse1] unrecognized mate reference name \"{}\"; treated as unmapped",
                String::from_utf8_lossy(fields[6])
            );
            fields[6] = b"*";
        }
        self.scratch.clear();
        for (i, f) in fields.iter().enumerate() {
            if i > 0 {
                self.scratch.push(b'\t');
            }
            self.scratch.extend_from_slice(f);
        }
        let mut reader = sam::io::Reader::new(&self.scratch[..]);
        match reader.read_record_buf(self.header.parsed(), &mut self.rb) {
            Ok(0) => return bad("empty line"),
            Ok(_) => {}
            Err(e) => return bad(&e.to_string()),
        }
        let rb = &mut self.rb;
        let mut qlen = 0usize;
        for op in rb.cigar().as_ref() {
            // `parse_cigar`: an operation length must fit 28 bits.
            if op.len() >= 1 << 28 {
                return bad("CIGAR length too long");
            }
            if op.kind().consumes_read() {
                qlen += op.len();
            }
        }
        let l_seq = rb.sequence().len();
        if l_seq > 0 && !rb.cigar().as_ref().is_empty() && qlen != l_seq {
            return bad("CIGAR and query sequence are of different length");
        }
        if rb.reference_sequence_id().is_some() && rb.alignment_start().is_none() {
            *rb.reference_sequence_id_mut() = None;
        }
        let mut flags = rb.flags();
        if rb.reference_sequence_id().is_none() || rb.cigar().as_ref().is_empty() {
            flags |= Flags::UNMAPPED;
        }
        *rb.flags_mut() = flags;
        if rb.mate_reference_sequence_id().is_some() && rb.mate_alignment_start().is_none() {
            *rb.mate_reference_sequence_id_mut() = None;
        }
        // htslib stores SEQ as 4-bit codes: `U` reads back as `T`, unknown letters as `N`.
        const NT16_STR: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
        for b in rb.sequence_mut().as_mut().iter_mut() {
            *b = NT16_STR[usize::from(NT16[usize::from(*b)])];
        }
        let start = out.len();
        samx_core::format::format_record(&self.header, rb, out).map_err(|e| e.to_string())?;
        // The FLAG bits noodles dropped.
        if let Some(text_flag) = samx_core::samline::text_flag(&self.scratch) {
            let full = text_flag | flags.bits();
            if full != flags.bits() {
                let rest = &out[start..];
                if let Some(t1) = memchr::memchr(b'\t', rest)
                    && let Some(t2) = memchr::memchr(b'\t', &rest[t1 + 1..])
                {
                    let (a, b) = (start + t1 + 1, start + t1 + 1 + t2);
                    out.splice(a..b, full.to_string().into_bytes());
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fmt(refs: &[(&[u8], i64)], line: &[u8]) -> Result<String, String> {
        let refs: Vec<(Vec<u8>, i64)> = refs.iter().map(|(n, l)| (n.to_vec(), *l)).collect();
        let mut p = Parser::new(&refs).unwrap();
        let mut out = Vec::new();
        p.format(line, &mut out)?;
        Ok(String::from_utf8(out).unwrap())
    }

    #[test]
    fn repairs_like_htslib() {
        let r: &[(&[u8], i64)] = &[(b"c1", 100)];
        assert_eq!(
            fmt(r, b"r\t0\tc9\t5\t0\t2M\t*\t0\t0\tAC\t*").unwrap(),
            "r\t4\t*\t5\t0\t2M\t*\t0\t0\tAC\t*\n"
        );
        assert_eq!(
            fmt(r, b"r\t0\tc1\t0\t0\t2M\t*\t0\t0\tAC\t*").unwrap(),
            "r\t4\t*\t0\t0\t2M\t*\t0\t0\tAC\t*\n"
        );
        assert_eq!(
            fmt(r, b"r\t0\tc1\t5\t0\t*\t*\t0\t0\tAC\t*").unwrap(),
            "r\t4\tc1\t5\t0\t*\t*\t0\t0\tAC\t*\n"
        );
        assert_eq!(
            fmt(r, b"r\t4096\t*\t0\t0\t*\t*\t0\t0\tAC\t*").unwrap(),
            "r\t4100\t*\t0\t0\t*\t*\t0\t0\tAC\t*\n"
        );
        assert_eq!(
            fmt(r, b"r\t4\t*\t0\t0\t*\t*\t0\t0\tacgun.X\t*").unwrap(),
            "r\t4\t*\t0\t0\t*\t*\t0\t0\tACGTNNN\t*\n"
        );
        assert!(fmt(r, b"r\t0\tc1\t5\t0\t3M\t*\t0\t0\tAC\t*").is_err());
        assert!(fmt(&[], b"r\t0\tc1\t5\t0\t2M\t*\t0\t0\tAC\t*").is_err());
        assert!(fmt(r, b"bad line").is_err());
    }
}
