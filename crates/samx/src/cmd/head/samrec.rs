//! SAM record lines as htslib's `sam_parse1` reads them and `sam_format1` prints them.
//!
//! Most lines come back unchanged: [`Parser::verbatim`] accepts a line only when it can prove
//! htslib would print it exactly as written (canonical numbers, known reference names, bases
//! htslib keeps as they are, no repairs, and only `A`, `i` and `Z` tags in canonical form).
//! Every other line is parsed by noodles (as everywhere else in samx), after htslib's lenient
//! handling of reference names (an `AN` alternative means its `SN`; an unknown name is treated
//! as `*`, with a warning). Then htslib's repairs: a reference without a position, or none at
//! all, makes the read unmapped; so does a missing CIGAR; a mate without a position has no
//! reference. A CIGAR must agree with a non-empty SEQ, and FLAG keeps all 16 bits (noodles keeps
//! the 12 defined ones).

use noodles::sam;
use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record::Flags;
use samx_core::filter::RecordFilter;
use samx_core::header::Header;

use crate::cmd::quickcheck::detect::NT16;
use crate::cmd::quickcheck::samhdr::Names;

/// `seq_nt16_str`
const NT16_STR: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

/// Why [`Parser::format`] failed.
#[derive(Debug)]
pub enum FormatError {
    /// htslib's `sam_parse1` fails the line (its log lines are written).
    Parse,
    /// Anything else.
    Other,
}

pub struct Parser {
    /// Reference names by id.
    refs: Vec<Vec<u8>>,
    names: Names,
    /// The references as noodles holds them (`None` when it cannot represent them).
    header: Option<Header>,
    rb: RecordBuf,
    scratch: Vec<u8>,
    /// The raw BAM record a filter is evaluated on.
    raw: Vec<u8>,
}

/// A canonical unsigned decimal (no sign, no leading zeros) up to `max`.
fn canon_uint(f: &[u8], max: u64) -> Option<u64> {
    if f.is_empty() || f.len() > 19 || (f.len() > 1 && f[0] == b'0') {
        return None;
    }
    let mut v: u64 = 0;
    for &b in f {
        if !b.is_ascii_digit() {
            return None;
        }
        v = v * 10 + u64::from(b - b'0');
    }
    (v <= max).then_some(v)
}

/// A canonical signed decimal in `[-neg_max, max]`.
fn canon_int(f: &[u8], neg_max: u64, max: u64) -> bool {
    match f.strip_prefix(b"-") {
        Some(r) => r != b"0" && canon_uint(r, neg_max).is_some(),
        None => canon_uint(f, max).is_some(),
    }
}

impl Parser {
    /// A parser for records against these references (name, length) and names (with `AN`
    /// alternatives).
    pub fn new(refs: &[(Vec<u8>, i64)], names: Names) -> Self {
        let mut text = Vec::new();
        for (name, len) in refs {
            text.extend_from_slice(b"@SQ\tSN:");
            text.extend_from_slice(name);
            text.extend_from_slice(format!("\tLN:{len}\n").as_bytes());
        }
        let header = Header::from_text(text)
            .ok()
            .filter(|h| h.parsed().reference_sequences().len() == refs.len());
        Self {
            refs: refs.iter().map(|(n, _)| n.clone()).collect(),
            names,
            header,
            rb: RecordBuf::default(),
            scratch: Vec::new(),
            raw: Vec::new(),
        }
    }

    /// The reference id of a name, if it is the reference's own name (not an alternative).
    fn primary(&self, name: &[u8]) -> Option<usize> {
        self.names
            .get(name)
            .copied()
            .filter(|&i| self.refs[i] == name)
    }

    /// Whether htslib prints `line` back unchanged (see the module docs). `false` only means
    /// "not proven".
    pub fn verbatim(&self, line: &[u8]) -> bool {
        if memchr::memchr(0, line).is_some() {
            return false;
        }
        let mut it = line.splitn(12, |&b| b == b'\t');
        let mut next = || it.next();
        let (
            Some(qname),
            Some(flag),
            Some(rname),
            Some(pos),
            Some(mapq),
            Some(cigar),
            Some(rnext),
            Some(pnext),
            Some(tlen),
            Some(seq),
            Some(qual),
        ) = (
            next(),
            next(),
            next(),
            next(),
            next(),
            next(),
            next(),
            next(),
            next(),
            next(),
            next(),
        )
        else {
            return false;
        };
        let tags = it.next();
        if qname.is_empty() || qname.len() > 254 {
            return false;
        }
        let Some(flag) = canon_uint(flag, 0xffff) else {
            return false;
        };
        let tid = match rname {
            b"*" => None,
            n => match self.primary(n) {
                Some(i) => Some(i),
                None => return false,
            },
        };
        let (Some(pos), Some(_mapq), Some(pnext)) = (
            canon_uint(pos, i32::MAX as u64),
            canon_uint(mapq, 255),
            canon_uint(pnext, i32::MAX as u64),
        ) else {
            return false;
        };
        if !canon_int(tlen, 1 << 31, (1 << 31) - 1) {
            return false;
        }
        // CIGAR: canonical lengths below 2^28, htslib's operation letters.
        let mut n_ops = 0usize;
        let mut qlen = 0u64;
        if cigar != b"*" {
            let mut i = 0;
            while i < cigar.len() {
                let start = i;
                while i < cigar.len() && cigar[i].is_ascii_digit() {
                    i += 1;
                }
                let Some(len) = canon_uint(&cigar[start..i], (1 << 28) - 1) else {
                    return false;
                };
                match cigar.get(i) {
                    Some(b'M' | b'I' | b'S' | b'=' | b'X') => qlen += len,
                    Some(b'D' | b'N' | b'H' | b'P' | b'B') => {}
                    _ => return false,
                }
                i += 1;
                n_ops += 1;
            }
            if n_ops == 0 || n_ops > 0xffff {
                return false;
            }
        }
        let mtid = match rnext {
            b"*" => None,
            // `=` means RNAME, and prints as `=` only when RNAME is a reference.
            b"=" => match tid {
                Some(t) => Some(t),
                None => return false,
            },
            n => match self.primary(n) {
                // htslib prints the mate's reference as `=` when it is the read's own.
                Some(i) if Some(i) != tid => Some(i),
                _ => return false,
            },
        };
        let l_seq = if seq == b"*" {
            0
        } else {
            if !seq
                .iter()
                .all(|&b| NT16_STR[usize::from(NT16[usize::from(b)])] == b)
            {
                return false;
            }
            seq.len()
        };
        if qual != b"*"
            && (l_seq == 0 || qual.len() != l_seq || !qual.iter().all(|&b| (33..=126).contains(&b)))
        {
            return false;
        }
        if let Some(tags) = tags {
            for tag in tags.split(|&b| b == b'\t') {
                if tag.len() < 5
                    || !tag[0].is_ascii_alphabetic()
                    || !tag[1].is_ascii_alphanumeric()
                    || tag[2] != b':'
                    || tag[4] != b':'
                {
                    return false;
                }
                let v = &tag[5..];
                let ok = match tag[3] {
                    b'A' => v.len() == 1 && (33..=126).contains(&v[0]),
                    b'i' => canon_int(v, 1 << 31, u64::from(u32::MAX)),
                    b'Z' => true,
                    _ => false,
                };
                if !ok {
                    return false;
                }
            }
        }
        // No repairs: htslib would change these.
        let mapped = flag & 4 == 0;
        if (tid.is_none() && mapped)
            || (tid.is_some() && pos == 0)
            || (n_ops == 0 && mapped)
            || (mtid.is_some() && pnext == 0)
        {
            return false;
        }
        // Else `sam_parse1` fails.
        !(l_seq > 0 && n_ops > 0 && qlen != l_seq as u64)
    }

    /// Parse one line (without its newline) and append its SAM text (with `\n`) to `out`.
    pub fn format(&mut self, line: &[u8], out: &mut Vec<u8>) -> Result<(), FormatError> {
        if self.verbatim(line) {
            out.extend_from_slice(line);
            out.push(b'\n');
            return Ok(());
        }
        self.format_parsed(line, out)
    }

    /// [`Parser::format`] without the verbatim shortcut.
    fn format_parsed(&mut self, line: &[u8], out: &mut Vec<u8>) -> Result<(), FormatError> {
        self.parse(line)?;
        self.write_parsed(out)
    }

    /// `sam_read1` with `--input-fmt-option filter=`: parse `line` (htslib's log lines
    /// included), then evaluate `filter` on the record as htslib holds it (all 16 FLAG bits).
    /// [`Parser::format_passed`] then prints a record that passes.
    pub fn passes(&mut self, line: &[u8], filter: &RecordFilter) -> Result<bool, FormatError> {
        use noodles::sam::alignment::io::Write as _;
        self.parse(line)?;
        let header = self.header.as_ref().ok_or(FormatError::Other)?;
        self.raw.clear();
        let mut w = noodles::bam::io::Writer::from(std::mem::take(&mut self.raw));
        w.write_alignment_record(header.parsed(), &self.rb)
            .map_err(|_| FormatError::Other)?;
        let mut raw = w.into_inner();
        raw.drain(..4);
        if let Some(text_flag) = samx_core::samline::text_flag(&self.scratch) {
            let full = text_flag | self.rb.flags().bits();
            raw[14..16].copy_from_slice(&full.to_le_bytes());
        }
        let keep = filter.keep_raw(&raw).map_err(|_| FormatError::Other);
        self.raw = raw;
        keep
    }

    /// The SAM text of the line [`Parser::passes`] accepted (with `\n`) appended to `out`.
    pub fn format_passed(&mut self, line: &[u8], out: &mut Vec<u8>) -> Result<(), FormatError> {
        if self.verbatim(line) {
            out.extend_from_slice(line);
            out.push(b'\n');
            return Ok(());
        }
        self.write_parsed(out)
    }

    /// `sam_parse1` of one line into `self.rb` (htslib's repairs applied), the line with
    /// htslib's reference names in `self.scratch`.
    fn parse(&mut self, line: &[u8]) -> Result<(), FormatError> {
        // htslib's verdict and log lines, with its name lookup (an `AN` alternative included).
        let names = &self.names;
        sam::io::reader::record_buf::sam_parse1(line, self.refs.len(), &|n| names.get(n).copied())
            .map_err(|()| FormatError::Parse)?;
        let fields: Vec<&[u8]> = line.splitn(12, |&b| b == b'\t').collect();
        if fields.len() < 11 {
            return Err(FormatError::Other);
        }
        // Reference names as htslib resolves them: an alternative name means its reference,
        // an unknown one `*`.
        let rname = match fields[2] {
            b"*" => None,
            n => Some(names.get(n).copied()),
        };
        let rnext = match fields[6] {
            b"*" | b"=" => None,
            n => Some(names.get(n).copied()),
        };
        self.scratch.clear();
        for (i, f) in fields.iter().enumerate() {
            if i > 0 {
                self.scratch.push(b'\t');
            }
            let id = match i {
                2 => rname,
                6 => rnext,
                _ => None,
            };
            match id {
                Some(Some(id)) => self.scratch.extend_from_slice(&self.refs[id]),
                Some(None) => self.scratch.push(b'*'),
                None => self.scratch.extend_from_slice(f),
            }
        }
        let Some(header) = &self.header else {
            // Reference names samx cannot represent.
            return Err(FormatError::Other);
        };
        sam::io::reader::record_buf::parse_record_buf_unchecked(
            &self.scratch,
            header.parsed(),
            &mut self.rb,
        )
        .map_err(|_| FormatError::Other)?;
        let rb = &mut self.rb;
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
        for b in rb.sequence_mut().as_mut().iter_mut() {
            *b = NT16_STR[usize::from(NT16[usize::from(*b)])];
        }
        Ok(())
    }

    /// The SAM text of the record [`Parser::parse`] read, appended to `out`.
    fn write_parsed(&self, out: &mut Vec<u8>) -> Result<(), FormatError> {
        let header = self.header.as_ref().ok_or(FormatError::Other)?;
        let rb = &self.rb;
        let flags = rb.flags();
        let start = out.len();
        samx_core::format::format_record(header, rb, out).map_err(|_| FormatError::Other)?;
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

/// Fuzzing: every line of `data` that [`Parser::verbatim`] accepts must print unchanged through
/// the parsing path too, whenever that path reads it (references `c1` and `c2`, alternative
/// name `chr1` for `c1`).
pub fn fuzz_verbatim(data: &[u8]) {
    let refs = vec![(b"c1".to_vec(), 1000), (b"c2".to_vec(), 500)];
    let names: Names = [
        (b"c1".to_vec(), 0),
        (b"c2".to_vec(), 1),
        (b"chr1".to_vec(), 0),
    ]
    .into_iter()
    .collect();
    let mut p = Parser::new(&refs, names);
    let mut out = Vec::new();
    for line in data.split(|&b| b == b'\n') {
        if p.verbatim(line) {
            out.clear();
            if p.format_parsed(line, &mut out).is_ok() {
                let mut want = line.to_vec();
                want.push(b'\n');
                assert_eq!(
                    String::from_utf8_lossy(&out),
                    String::from_utf8_lossy(&want),
                    "verbatim line prints differently"
                );
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parser(refs: &[(&[u8], i64)]) -> Parser {
        let refs: Vec<(Vec<u8>, i64)> = refs.iter().map(|(n, l)| (n.to_vec(), *l)).collect();
        let names = refs
            .iter()
            .enumerate()
            .map(|(i, (n, _))| (n.clone(), i))
            .collect();
        Parser::new(&refs, names)
    }

    fn fmt(refs: &[(&[u8], i64)], line: &[u8]) -> Result<String, String> {
        let mut out = Vec::new();
        parser(refs)
            .format(line, &mut out)
            .map_err(|e| format!("{e:?}"))?;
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
        assert_eq!(
            fmt(r, b"r\t1\tc1\t5\t0\t2M\tc1\t9\t0\tAC\t*").unwrap(),
            "r\t1\tc1\t5\t0\t2M\t=\t9\t0\tAC\t*\n"
        );
        assert!(fmt(r, b"r\t0\tc1\t5\t0\t3M\t*\t0\t0\tAC\t*").is_err());
        assert!(fmt(&[], b"r\t0\tc1\t5\t0\t2M\t*\t0\t0\tAC\t*").is_err());
        assert!(fmt(r, b"bad line").is_err());
    }

    #[test]
    fn verbatim_only_when_unchanged() {
        let p = parser(&[(b"c1", 100), (b"c2", 100)]);
        for ok in [
            &b"r\t0\tc1\t5\t30\t2M\t*\t0\t0\tAC\tII"[..],
            b"r\t99\tc1\t5\t30\t1S1M\t=\t20\t-15\tAC\tII\tNM:i:-3\tXA:A:x\tXZ:Z:a b",
            b"r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*",
            b"r\t1\tc1\t5\t30\t2M\tc2\t9\t0\tAC\t*\tXI:i:4294967295",
        ] {
            assert!(p.verbatim(ok), "{}", String::from_utf8_lossy(ok));
        }
        for no in [
            &b"r\t0\tc1\t5\t30\t2M\t*\t0\t0\tac\tII"[..],
            b"r\t0\tc1\t05\t30\t2M\t*\t0\t0\tAC\tII",
            b"r\t0\tc1\t0\t30\t2M\t*\t0\t0\tAC\tII",
            b"r\t0\tc1\t5\t30\t*\t*\t0\t0\tAC\tII",
            b"r\t0\t*\t5\t30\t2M\t*\t0\t0\tAC\tII",
            b"r\t1\tc1\t5\t30\t2M\tc1\t9\t0\tAC\t*",
            b"r\t1\tc1\t5\t30\t2M\tc2\t0\t0\tAC\t*",
            b"r\t0\tc3\t5\t30\t2M\t*\t0\t0\tAC\tII",
            b"r\t0\tc1\t5\t30\t3M\t*\t0\t0\tAC\tII",
            b"r\t0\tc1\t5\t30\t2M\t*\t0\t0\tAC\tII\tXF:f:1.0",
            b"r\t0\tc1\t5\t30\t2M\t*\t0\t0\tAC\tII\tXI:i:+1",
            b"r\t0\tc1\t5\t30\t2M\t*\t0\t0\tAC\tII\t",
            b"r\t0\tc1\t5\t30\t2M\t*\t0\t0\tAC\tI",
            b"r\t0\tc1\t5\t30\t2M\t*\t0\t0\tAC",
        ] {
            assert!(!p.verbatim(no), "{}", String::from_utf8_lossy(no));
        }
    }

    #[test]
    fn alternative_names_resolve() {
        let refs = vec![(b"c1".to_vec(), 100)];
        let names = [(b"c1".to_vec(), 0), (b"chr1".to_vec(), 0)]
            .into_iter()
            .collect();
        let mut p = Parser::new(&refs, names);
        let mut out = Vec::new();
        p.format(b"r\t0\tchr1\t5\t0\t2M\t*\t0\t0\tAC\t*", &mut out)
            .unwrap();
        assert_eq!(out, b"r\t0\tc1\t5\t0\t2M\t*\t0\t0\tAC\t*\n");
    }

    #[test]
    fn verbatim_agrees_with_parsing() {
        fuzz_verbatim(
            b"r\t99\tc1\t5\t30\t1S1M\t=\t20\t-15\tAC\tII\tNM:i:-3\tXA:A:x\tXZ:Z:a b\n\
              r\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n\
              r\t1\tc1\t5\t30\t2M\tc2\t9\t0\tAC\t*\tXI:i:4294967295\tXJ:i:-2147483648\n",
        );
    }
}
