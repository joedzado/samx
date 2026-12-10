//! `.fai` index: building from FASTA/FASTQ (`fai_build_core`), reading (`fai_read`) and writing
//! (`fai_save`), ported from htslib 1.25 `faidx.c` including its quirks.

use std::collections::HashMap;
use std::io::Write;
use std::sync::atomic::{AtomicI32, Ordering};

use super::bgzf::ByteReader;

/// `HTS_POS_MAX`.
pub const POS_MAX: i64 = i64::MAX;

static VERBOSITY: AtomicI32 = AtomicI32::new(3);

/// Set htslib's `hts_verbose` (1 error, 3 warning, 4 info).
pub fn set_verbosity(v: i32) {
    VERBOSITY.store(v, Ordering::Relaxed);
}

pub fn log_error(func: &str, msg: impl std::fmt::Display) {
    if VERBOSITY.load(Ordering::Relaxed) >= 1 {
        eprintln!("[E::{func}] {msg}");
    }
}

/// `log_error` for a message holding raw bytes (a file name printed with `%s`).
pub fn log_error_bytes(func: &str, msg: &[u8]) {
    if VERBOSITY.load(Ordering::Relaxed) >= 1 {
        let mut e = std::io::stderr().lock();
        let _ = write!(e, "[E::{func}] ");
        let _ = e.write_all(msg);
        let _ = e.write_all(b"\n");
    }
}

pub fn log_warning(func: &str, msg: impl std::fmt::Display) {
    if VERBOSITY.load(Ordering::Relaxed) >= 3 {
        eprintln!("[W::{func}] {msg}");
    }
}

pub fn log_info(func: &str, msg: impl std::fmt::Display) {
    if VERBOSITY.load(Ordering::Relaxed) >= 4 {
        eprintln!("[M::{func}] {msg}");
    }
}

/// `enum fai_format_options`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    None,
    Fasta,
    Fastq,
}

/// One `faidx1_t`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Entry {
    pub name: Vec<u8>,
    pub len: u64,
    /// Bytes to skip at the end of each line (line terminator size).
    pub line_extra: u32,
    /// Bases per line.
    pub line_blen: u64,
    pub seq_offset: u64,
    pub qual_offset: u64,
}

#[derive(Debug, Default)]
pub struct Index {
    pub format: Option<Format>,
    pub entries: Vec<Entry>,
    map: HashMap<Vec<u8>, usize>,
}

impl Index {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn id(&self, name: &[u8]) -> Option<usize> {
        self.map.get(name).copied()
    }

    pub fn get(&self, name: &[u8]) -> Option<&Entry> {
        self.id(name).map(|i| &self.entries[i])
    }

    /// `fai_insert_index`. Duplicates are ignored with a warning.
    #[allow(clippy::too_many_arguments)]
    pub fn insert(
        &mut self,
        name: &[u8],
        len: u64,
        line_len: u64,
        line_blen: u64,
        seq_offset: u64,
        qual_offset: u64,
    ) -> Result<(), ()> {
        let max = POS_MAX as u64;
        if line_len > max || line_blen > max {
            log_error("fai_insert_index", "Malformed line: length out of bounds");
            return Err(());
        }
        if line_len < line_blen {
            log_error(
                "fai_insert_index",
                format!("Malformed line: width ({line_len}) less than base count ({line_blen})"),
            );
            return Err(());
        }
        if line_len - line_blen > u64::from(u32::MAX) {
            log_error(
                "fai_insert_index",
                format!(
                    "Malformed line: difference between width ({line_len}) and base count ({line_blen}) too large"
                ),
            );
            return Err(());
        }
        if self.map.contains_key(name) {
            log_warning(
                "fai_insert_index",
                format!(
                    "Ignoring duplicate sequence \"{}\" at byte offset {seq_offset}",
                    String::from_utf8_lossy(name)
                ),
            );
            return Ok(());
        }
        self.map.insert(name.to_vec(), self.entries.len());
        self.entries.push(Entry {
            name: name.to_vec(),
            len,
            line_extra: (line_len - line_blen) as u32,
            line_blen,
            seq_offset,
            qual_offset,
        });
        Ok(())
    }

    /// `fai_save`.
    pub fn save(&self, w: &mut impl Write, fasta: bool) -> std::io::Result<()> {
        for e in &self.entries {
            w.write_all(&e.name)?;
            let width = e.line_blen + u64::from(e.line_extra);
            if fasta {
                writeln!(
                    w,
                    "\t{}\t{}\t{}\t{}",
                    e.len, e.seq_offset, e.line_blen, width
                )?;
            } else {
                writeln!(
                    w,
                    "\t{}\t{}\t{}\t{}\t{}",
                    e.len, e.seq_offset, e.line_blen, width, e.qual_offset
                )?;
            }
        }
        Ok(())
    }
}

fn is_c_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// One `%lu` conversion of `sscanf`: skip whitespace, optional sign, decimal digits (saturating,
/// negative values wrap like `strtoull`). Returns the value and the rest.
fn scan_u64(s: &[u8]) -> Option<(u64, &[u8])> {
    let mut i = 0;
    while i < s.len() && is_c_space(s[i]) {
        i += 1;
    }
    let mut neg = false;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        neg = s[i] == b'-';
        i += 1;
    }
    let start = i;
    let mut v: u64 = 0;
    let mut overflow = false;
    while i < s.len() && s[i].is_ascii_digit() {
        match v
            .checked_mul(10)
            .and_then(|x| x.checked_add(u64::from(s[i] - b'0')))
        {
            Some(x) => v = x,
            None => overflow = true,
        }
        i += 1;
    }
    if i == start {
        return None;
    }
    if overflow {
        return Some((u64::MAX, &s[i..]));
    }
    Some((if neg { v.wrapping_neg() } else { v }, &s[i..]))
}

/// `fai_read`: parse the text of a `.fai`. `format` selects 4 or 5 numeric columns.
pub fn read_fai(data: &[u8], fname: &str, format: Format) -> Result<Index, ()> {
    let mut idx = Index::new();
    let mut lnum = 1usize;
    let mut rest = data;
    while !rest.is_empty() {
        // hgetln with a 64 KiB buffer: lines longer than that are split.
        let mut l = rest
            .iter()
            .position(|&b| b == b'\n')
            .map_or(rest.len(), |p| p + 1);
        l = l.min(0xffff);
        let line = &rest[..l];
        rest = &rest[l..];
        let mut p = 0;
        while p < line.len() && line[p] != 0 && !is_c_space(line[p]) {
            p += 1;
        }
        let name = &line[..p];
        let tail: &[u8] = if p < line.len() { &line[p + 1..] } else { &[] };
        let want = if format == Format::Fasta { 4 } else { 5 };
        let mut vals = [0u64; 5];
        let mut cur = tail;
        let mut n = 0;
        while n < want {
            match scan_u64(cur) {
                Some((v, r)) => {
                    vals[n] = v;
                    cur = r;
                    n += 1;
                }
                None => break,
            }
        }
        if format == Format::Fasta {
            if n != 4 {
                log_error(
                    "fai_read",
                    format!("Could not understand FASTA index {fname} line {lnum}"),
                );
                return Err(());
            }
        } else if n != 5 {
            if n == 4 {
                log_error(
                    "fai_read",
                    format!(
                        "Possibly this is a FASTA index, try using faidx.  Problem in {fname} line {lnum}"
                    ),
                );
            } else {
                log_error(
                    "fai_read",
                    format!("Could not understand FASTQ index {fname} line {lnum}"),
                );
            }
            return Err(());
        }
        // columns: len, seq_offset, line_blen, line_len[, qual_offset]
        if idx
            .insert(name, vals[0], vals[3], vals[2], vals[1], vals[4])
            .is_err()
        {
            return Err(());
        }
        if line.last() == Some(&b'\n') {
            lnum += 1;
        }
    }
    Ok(idx)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum State {
    OutRead,
    InName,
    InSeq,
    SeqEnd,
    InQual,
}

fn is_graph(c: u8) -> bool {
    c > b' ' && c <= b'~'
}

/// `fai_build_core`: index the file by reading it sequentially. Returns `Err(())` after logging.
pub fn build_core(r: &mut ByteReader) -> Result<Index, ()> {
    const F: &str = "fai_build_core";
    let mut idx = Index::new();
    let mut fmt = Format::None;
    let mut name: Vec<u8> = Vec::new();
    let mut state = State::OutRead;
    let mut read_done = false;
    let mut line_num: u64 = 1;
    let (mut seq_offset, mut qual_offset) = (0u64, 0u64);
    let (mut seq_len, mut qual_len) = (0u64, 0u64);
    let (mut char_len, mut line_len) = (0u64, 0u64);
    let name_s = |n: &[u8]| String::from_utf8_lossy(n).into_owned();

    while let Some(mut c) = r.getc() {
        match state {
            State::OutRead => match c {
                b'>' => {
                    if fmt == Format::Fastq {
                        log_error(
                            F,
                            format!("Found '>' in a FASTQ file, error at line {line_num}"),
                        );
                        return Err(());
                    }
                    fmt = Format::Fasta;
                    state = State::InName;
                }
                b'@' => {
                    if fmt == Format::Fasta {
                        log_error(
                            F,
                            format!("Found '@' in a FASTA file, error at line {line_num}"),
                        );
                        return Err(());
                    }
                    fmt = Format::Fastq;
                    state = State::InName;
                }
                b'\r' => {
                    if r.getc() == Some(b'\n') {
                        line_num += 1;
                    } else {
                        log_error(
                            F,
                            format!(
                                "Format error, carriage return not followed by new line at line {line_num}"
                            ),
                        );
                        return Err(());
                    }
                }
                b'\n' => line_num += 1,
                _ => {
                    let shown = if (0x20..0x7f).contains(&c) {
                        format!("\"{}\"", c as char)
                    } else {
                        "character".to_string()
                    };
                    log_error(
                        F,
                        format!("Format error, unexpected {shown} at line {line_num}"),
                    );
                    return Err(());
                }
            },
            State::InName => {
                if read_done {
                    idx.insert(&name, seq_len, line_len, char_len, seq_offset, qual_offset)?;
                    read_done = false;
                }
                name.clear();
                let mut eof = false;
                loop {
                    if !is_c_space(c) {
                        name.push(c);
                    } else if !name.is_empty() || c == b'\n' {
                        break;
                    }
                    match r.getc() {
                        Some(n) => c = n,
                        None => {
                            eof = true;
                            break;
                        }
                    }
                }
                if eof {
                    log_error(
                        F,
                        format!(
                            "The last entry '{}' has no sequence at line {line_num}",
                            name_s(&name)
                        ),
                    );
                    return Err(());
                }
                if c != b'\n' {
                    while let Some(n) = r.getc() {
                        if n == b'\n' {
                            break;
                        }
                    }
                }
                state = State::InSeq;
                seq_len = 0;
                qual_len = 0;
                char_len = 0;
                line_len = 0;
                seq_offset = r.utell();
                line_num += 1;
            }
            State::InSeq => {
                if fmt == Format::Fasta {
                    if c == b'\n' {
                        state = State::OutRead;
                        line_num += 1;
                        continue;
                    } else if c == b'>' {
                        state = State::InName;
                        continue;
                    }
                } else if fmt == Format::Fastq {
                    if c == b'+' {
                        state = State::InQual;
                        while let Some(n) = r.getc() {
                            if n == b'\n' {
                                break;
                            }
                        }
                        qual_offset = r.utell();
                        line_num += 1;
                        continue;
                    } else if c == b'\n' {
                        log_error(
                            F,
                            format!(
                                "Inlined empty line is not allowed in sequence '{}' at line {line_num}",
                                name_s(&name)
                            ),
                        );
                        return Err(());
                    }
                }
                let mut ll = 0u64;
                let mut cl = 0u64;
                if fmt == Format::Fasta {
                    read_done = true;
                }
                loop {
                    ll += 1;
                    if is_graph(c) {
                        cl += 1;
                    }
                    match r.getc() {
                        Some(b'\n') | None => break,
                        Some(n) => c = n,
                    }
                }
                ll += 1;
                seq_len += cl;
                if line_len == 0 {
                    line_len = ll;
                    char_len = cl;
                } else if line_len > ll {
                    state = if fmt == Format::Fasta {
                        State::OutRead
                    } else {
                        State::SeqEnd
                    };
                } else if line_len < ll {
                    log_error(
                        F,
                        format!(
                            "Different line length in sequence '{}' at line {line_num}",
                            name_s(&name)
                        ),
                    );
                    return Err(());
                }
                line_num += 1;
            }
            State::SeqEnd => {
                if c == b'+' {
                    state = State::InQual;
                    while let Some(n) = r.getc() {
                        if n == b'\n' {
                            break;
                        }
                    }
                    qual_offset = r.utell();
                    line_num += 1;
                } else {
                    log_error(
                        F,
                        format!(
                            "Format error, expecting '+', got '{}' at line {line_num}",
                            c as char
                        ),
                    );
                    return Err(());
                }
            }
            State::InQual => {
                if c == b'\n' {
                    if !read_done {
                        log_error(
                            F,
                            format!(
                                "Inlined empty line is not allowed in quality of sequence '{}' at line {line_num}",
                                name_s(&name)
                            ),
                        );
                        return Err(());
                    }
                    state = State::OutRead;
                    line_num += 1;
                    continue;
                } else if c == b'@' && read_done {
                    state = State::InName;
                    continue;
                }
                let mut ll = 0u64;
                let mut cl = 0u64;
                loop {
                    ll += 1;
                    if is_graph(c) {
                        cl += 1;
                    }
                    match r.getc() {
                        Some(b'\n') | None => break,
                        Some(n) => c = n,
                    }
                }
                ll += 1;
                qual_len += cl;
                if line_len < ll {
                    log_error(
                        F,
                        format!(
                            "Quality line length too long in '{}' at line {line_num}",
                            name_s(&name)
                        ),
                    );
                    return Err(());
                } else if qual_len == seq_len {
                    read_done = true;
                } else if qual_len > seq_len {
                    log_error(
                        F,
                        format!(
                            "Quality length longer than sequence in '{}' at line {line_num}",
                            name_s(&name)
                        ),
                    );
                    return Err(());
                } else if line_len > ll {
                    log_error(
                        F,
                        format!(
                            "Quality line length too short in '{}' at line {line_num}",
                            name_s(&name)
                        ),
                    );
                    return Err(());
                }
                line_num += 1;
            }
        }
    }

    if read_done {
        idx.insert(&name, seq_len, line_len, char_len, seq_offset, qual_offset)?;
    } else {
        log_error(F, format!("File truncated at line {line_num}"));
        return Err(());
    }
    idx.format = Some(fmt);
    Ok(idx)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scan_numbers() {
        assert_eq!(
            scan_u64(b" 12 7").map(|(v, r)| (v, r.to_vec())),
            Some((12, b" 7".to_vec()))
        );
        assert_eq!(scan_u64(b"-1").map(|x| x.0), Some(u64::MAX));
        assert_eq!(scan_u64(b"x"), None);
        assert_eq!(
            scan_u64(b"99999999999999999999999").map(|x| x.0),
            Some(u64::MAX)
        );
    }

    #[test]
    fn read_fai_basic() {
        let i = read_fai(b"chr1\t10\t6\t5\t6\nchr2 4 30 4 5\r\n", "x", Format::Fasta).unwrap();
        assert_eq!(i.entries.len(), 2);
        assert_eq!(i.entries[1].name, b"chr2");
        assert!(read_fai(b"chr1\t10\t6\t5\n", "x", Format::Fastq).is_err());
        assert!(read_fai(b"\n", "x", Format::Fasta).is_err());
        assert!(read_fai(b"a\t1\t2\t5\t3\n", "x", Format::Fasta).is_err()); // width < bases
    }
}
