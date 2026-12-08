//! `-m`: combine checksum reports (`sums_parse` and `combine` in `bam_checksum.c`). A text parser
//! with C `sscanf` semantics, so every quirk of the format reading is kept.

use std::collections::HashMap;

use super::sums::{Crcs, Sums};
use super::{Opts, Version, bam_str2flag};

/// Why a file could not be combined (the message `fprintf(stderr, ...)` prints, when any).
pub struct ParseError(pub Option<String>);

fn fail<T>(msg: &str) -> Result<T, ParseError> {
    Err(ParseError(Some(msg.to_string())))
}

fn is_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// `sscanf(s, "%<max>s%n")`: skip white space, then up to `max` non-space bytes. Returns the
/// token and the bytes consumed.
fn scan_token(s: &[u8], max: usize) -> Option<(&[u8], usize)> {
    let mut i = 0;
    while i < s.len() && is_space(s[i]) {
        i += 1;
    }
    let start = i;
    while i < s.len() && !is_space(s[i]) && i - start < max {
        i += 1;
    }
    (i > start).then(|| (&s[start..i], i))
}

/// `sscanf(line, "# <w1> <w2>: %c%n")`: the offset of the first byte after the literal words and
/// white space, where `%c` read its character. A space in a format matches any amount of
/// white space, so the words need no separator.
fn scan_after_words(line: &[u8], words: [&[u8]; 2]) -> Option<usize> {
    let mut i = 0;
    let skip = |i: &mut usize| {
        while *i < line.len() && is_space(line[*i]) {
            *i += 1;
        }
    };
    if line.first() != Some(&b'#') {
        return None;
    }
    i += 1;
    for w in words {
        skip(&mut i);
        if !line[i..].starts_with(w) {
            return None;
        }
        i += w.len();
    }
    skip(&mut i);
    (i < line.len()).then_some(i)
}

/// `sscanf(line, "# Checksum %d.%d")`
fn scan_version(line: &[u8]) -> Option<(i32, i32)> {
    let mut i = "# Checksum".len();
    let int = |i: &mut usize| -> Option<i32> {
        while *i < line.len() && is_space(line[*i]) {
            *i += 1;
        }
        let start = *i;
        if *i < line.len() && (line[*i] == b'-' || line[*i] == b'+') {
            *i += 1;
        }
        let d = *i;
        let mut v: i64 = 0;
        while *i < line.len() && line[*i].is_ascii_digit() {
            v = v
                .saturating_mul(10)
                .saturating_add(i64::from(line[*i] - b'0'));
            *i += 1;
        }
        if *i == d {
            return None;
        }
        Some(if line[start] == b'-' {
            (-v) as i32
        } else {
            v as i32
        })
    };
    let major = int(&mut i)?;
    if line.get(i) != Some(&b'.') {
        return None;
    }
    i += 1;
    let minor = int(&mut i)?;
    Some((major, minor))
}

/// C `strtoul`/`strtoull` of a token: optional sign, `0x` for base 16, clamped on overflow.
fn strtoul(s: &[u8], base: u32) -> u64 {
    let mut i = 0;
    while i < s.len() && is_space(s[i]) {
        i += 1;
    }
    let mut neg = false;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        neg = s[i] == b'-';
        i += 1;
    }
    if base == 16
        && s.get(i) == Some(&b'0')
        && matches!(s.get(i + 1), Some(b'x' | b'X'))
        && s.get(i + 2).is_some_and(u8::is_ascii_hexdigit)
    {
        i += 2;
    }
    let mut v: u64 = 0;
    let mut over = false;
    while let Some(d) = s.get(i).and_then(|&c| (c as char).to_digit(base)) {
        match v
            .checked_mul(u64::from(base))
            .and_then(|x| x.checked_add(u64::from(d)))
        {
            Some(x) => v = x,
            None => over = true,
        }
        i += 1;
    }
    if over {
        return u64::MAX;
    }
    if neg { v.wrapping_neg() } else { v }
}

/// `kfgetline`: the next line, without `\n` or `\r\n`. `fgets` chunks are measured with
/// `strlen`, so a NUL ends a chunk early and the line continues on the next physical line.
fn next_line(data: &[u8], pos: &mut usize) -> Option<Vec<u8>> {
    let mut line: Vec<u8> = Vec::new();
    loop {
        if line.last() == Some(&b'\n') {
            break;
        }
        if *pos >= data.len() {
            break;
        }
        let rest = &data[*pos..];
        let chunk_len = rest
            .iter()
            .position(|&b| b == b'\n')
            .map_or(rest.len(), |p| p + 1);
        let chunk = &rest[..chunk_len];
        *pos += chunk_len;
        let eff = chunk.iter().position(|&b| b == 0).unwrap_or(chunk.len());
        line.extend_from_slice(&chunk[..eff]);
    }
    if line.is_empty() {
        return None;
    }
    if line.last() == Some(&b'\n') {
        line.pop();
        if line.last() == Some(&b'\r') {
            line.pop();
        }
    }
    Some(line)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Hdr {
    None,
    Sam,
    BamBam,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Col {
    Unset,
    Group,
    Qc,
    Count,
    Seq,
    Name,
    Qual,
    Aux,
    Pos,
    Cigar,
    Mate,
    Combined,
}

/// The groups seen so far: names in first-seen order and an index by name.
#[derive(Default)]
pub struct Groups {
    pub list: Vec<(Vec<u8>, Sums)>,
    index: HashMap<Vec<u8>, usize>,
}

impl Groups {
    pub fn get_or_add(&mut self, name: &[u8]) -> usize {
        if let Some(&i) = self.index.get(name) {
            return i;
        }
        self.list.push((name.to_vec(), Sums::default()));
        self.index.insert(name.to_vec(), self.list.len() - 1);
        self.list.len() - 1
    }
}

/// `sums_parse`: add the report in `data` to `sums`, `no_rg` and `groups`.
pub fn sums_parse(
    o: &mut Opts,
    ver: Version,
    data: &[u8],
    sums: &mut Sums,
    no_rg: &mut Sums,
    groups: &mut Groups,
) -> Result<(), ParseError> {
    let mut min_fields = 8;
    let mut hdr = Hdr::None;
    let mut header = [Col::Unset; 11];
    let mut nheader = 0usize;
    let mut crcs = Crcs::ONES;
    let mut pos = 0;

    while let Some(line) = next_line(data, &mut pos) {
        if line.starts_with(b"# Checksum") {
            if let Some((major, minor)) = scan_version(&line)
                && (major != ver.major || minor != ver.minor)
            {
                return fail(&format!(
                    "Not current checksum output version:found {major}.{minor}, expected {}.{}",
                    ver.major, ver.minor
                ));
            }
            continue;
        }

        if line.starts_with(b"# Group") {
            if hdr != Hdr::None {
                return fail("Invalid header, repeat of header line");
            }
            hdr = Hdr::Sam;
            let mut i = 0;
            let mut ptr = 2;
            while let Some((tok, used)) = scan_token(&line[ptr..], 19) {
                let col = match tok {
                    b"Group" => Col::Group,
                    b"QC" => Col::Qc,
                    b"count" => Col::Count,
                    b"flag+seq" => Col::Seq,
                    b"+name" => Col::Name,
                    b"+qual" => Col::Qual,
                    b"+aux" => Col::Aux,
                    b"+chr/pos" => {
                        o.check_pos = true;
                        Col::Pos
                    }
                    b"+cigar" => {
                        o.check_cigar = true;
                        Col::Cigar
                    }
                    b"+mate" => {
                        o.check_mate = true;
                        Col::Mate
                    }
                    b"combined" => Col::Combined,
                    _ => {
                        return fail(&format!(
                            "Unrecognised header token '{}'",
                            String::from_utf8_lossy(tok)
                        ));
                    }
                };
                if i >= header.len() {
                    // samtools writes past its array here
                    return Err(ParseError(None));
                }
                header[i] = col;
                i += 1;
                ptr += used;
            }
            nheader = i;
            continue;
        }

        if line.starts_with(b"# Aux") {
            if let Some(at) = scan_after_words(&line, [b"Aux", b"tags:"]) {
                let val = &line[at..];
                match &o.tag_str {
                    None => o.tag_str = Some(val.to_vec()),
                    Some(t) if t.as_slice() != val => {
                        return fail(&format!(
                            "Aux tag mismatch, {} - {}",
                            String::from_utf8_lossy(t),
                            String::from_utf8_lossy(val)
                        ));
                    }
                    Some(_) => {}
                }
            }
            continue;
        }

        if line.starts_with(b"# BAM") {
            if let Some(at) = scan_after_words(&line, [b"BAM", b"flags:"]) {
                o.flag_mask = bam_str2flag(&line[at..]);
            }
            continue;
        }

        if line.starts_with(b"###\t") {
            if hdr != Hdr::None {
                return fail("Invalid header, repeat of header line");
            }
            hdr = Hdr::BamBam;
            min_fields = 7;
            let mut i = 0;
            let mut ptr = 0;
            while let Some((tok, used)) = scan_token(&line[ptr..], 49) {
                let col = match tok {
                    b"###" => Col::Group,
                    b"set" => Col::Qc,
                    b"count" => Col::Count,
                    b"b_seq" => Col::Seq,
                    b"name_b_seq" => Col::Name,
                    b"b_seq_qual" => Col::Qual,
                    t if t.starts_with(b"b_seq_tags(") => {
                        // the tag list is what is inside the brackets: drop the last byte
                        let mut tag = t[11..].to_vec();
                        tag.pop();
                        match &o.tag_str {
                            None => o.tag_str = Some(tag),
                            Some(cur) if *cur != tag => {
                                return fail(&format!(
                                    "Aux tag mismatch, {} - {}",
                                    String::from_utf8_lossy(cur),
                                    String::from_utf8_lossy(&tag)
                                ));
                            }
                            Some(_) => {}
                        }
                        Col::Aux
                    }
                    _ => {
                        return fail(&format!(
                            "Unrecognised header token '{}'",
                            String::from_utf8_lossy(tok)
                        ));
                    }
                };
                if i >= header.len() {
                    return Err(ParseError(None));
                }
                header[i] = col;
                i += 1;
                ptr += used;
            }
            nheader = i;
            continue;
        }

        if line.is_empty() || line[0] == b'#' {
            continue;
        }

        // Header done. Now parse the data lines
        if line.starts_with(b"all ") || line.starts_with(b"all\t") {
            continue;
        }

        let mut cols: Vec<&[u8]> = Vec::with_capacity(11);
        let mut ptr = 0;
        let mut nf = 0;
        while nf < 11 {
            if nf == 0 && hdr == Hdr::BamBam && line.get(ptr) == Some(&b'\t') {
                // bambam's no read group: an empty first column
                cols.push(b"");
                nf += 1;
                continue;
            }
            let Some((tok, used)) = scan_token(&line[ptr..], 127) else {
                break;
            };
            if tok.len() == 127 {
                return fail("Field too long");
            }
            cols.push(tok);
            ptr += used;
            nf += 1;
        }

        if nf < min_fields || nf != nheader {
            return fail(&format!(
                "Incorrect number of columns in line: {}",
                String::from_utf8_lossy(&line)
            ));
        }

        let mut qc = 0usize;
        let mut count = 0u64;
        for (i, col) in cols.iter().enumerate() {
            match header[i] {
                Col::Qc => {
                    qc = match *col {
                        b"all" => 0,
                        b"pass" => 1,
                        b"fail" => 2,
                        _ => return Err(ParseError(None)),
                    }
                }
                Col::Count => count = strtoul(col, 10),
                Col::Seq => crcs.seq = strtoul(col, 16) as u32,
                Col::Name => crcs.name = strtoul(col, 16) as u32,
                Col::Qual => crcs.qual = strtoul(col, 16) as u32,
                Col::Aux => crcs.aux = strtoul(col, 16) as u32,
                Col::Pos => crcs.pos = strtoul(col, 16) as u32,
                Col::Cigar => crcs.cigar = strtoul(col, 16) as u32,
                Col::Mate => crcs.mate = strtoul(col, 16) as u32,
                _ => {}
            }
        }

        // Add group entry
        if cols[0] == b"-" || cols[0].is_empty() {
            no_rg.update_row(qc, &crcs, 0, count);
        } else {
            let g = groups.get_or_add(cols[0]);
            groups.list[g].1.update_row(qc, &crcs, 0, count);
        }
        // Add to global "all" stats
        sums.update_row(qc, &crcs, 0, count);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scanning() {
        assert_eq!(scan_token(b"  ab cd", 19), Some((&b"ab"[..], 4)));
        assert_eq!(scan_token(b"  ", 19), None);
        assert_eq!(scan_token(b"abcdef", 3), Some((&b"abc"[..], 3)));
        assert_eq!(scan_version(b"# Checksum 2.0 for file: x"), Some((2, 0)));
        assert_eq!(scan_version(b"# Checksum x"), None);
        assert_eq!(
            scan_after_words(b"# Aux tags:\t BC,FI", [b"Aux", b"tags:"]),
            Some(13)
        );
        assert_eq!(scan_after_words(b"# Aux tags:", [b"Aux", b"tags:"]), None);
        assert_eq!(strtoul(b"0x1f", 16), 31);
        assert_eq!(strtoul(b"1f", 16), 31);
        assert_eq!(strtoul(b"-1", 10), u64::MAX);
        assert_eq!(strtoul(b"99999999999999999999999", 10), u64::MAX);
    }

    #[test]
    fn lines() {
        let d = b"a\r\nb\n\nc";
        let mut p = 0;
        let got: Vec<_> = std::iter::from_fn(|| next_line(d, &mut p)).collect();
        assert_eq!(
            got,
            [b"a".to_vec(), b"b".to_vec(), b"".to_vec(), b"c".to_vec()]
        );
        // a NUL ends the chunk early: the line goes on with the next physical line
        let d = b"a\0b\nc\n";
        let mut p = 0;
        let got: Vec<_> = std::iter::from_fn(|| next_line(d, &mut p)).collect();
        assert_eq!(got, [b"ac".to_vec()]);
    }
}
