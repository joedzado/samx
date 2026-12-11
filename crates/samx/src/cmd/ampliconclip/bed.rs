//! The primer BED reader of `ampliconclip` and `ampliconstats`: samtools 1.25
//! `load_bed_file_multi_ref` (`bam_ampliconclip.c`).
//!
//! This is not the BED reader of `view` (`bedidx.c`): samtools reads primer files with
//! `khgetline` and `sscanf("%1023s %ld %ld %1023s %1023s %c")`, keeps every entry (name, score,
//! strand) per reference in file order, optionally sorts each reference's entries by end, and
//! counts reads per entry. Both the line splitting (including `khgetline`'s handling of NUL
//! bytes) and the `sscanf` conversions are reproduced here.

use std::collections::HashMap;
use std::io::Read;

/// `bed_entry_t`
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Entry {
    pub left: i64,
    pub right: i64,
    /// The 4th column, if parsed (`NULL` prints as `(null)`).
    pub name: Option<Vec<u8>>,
    /// The 5th column, if parsed.
    pub score: Option<Vec<u8>>,
    /// Strand `-` (only set when strands were read).
    pub rev: bool,
    pub num_reads: i64,
}

/// `bed_entry_list_t`: one reference's entries.
#[derive(Clone, Debug, Default)]
pub struct List {
    pub bp: Vec<Entry>,
    pub longest: i64,
}

/// The primer entries per reference, references in order of first appearance.
#[derive(Debug, Default)]
pub struct Bed {
    pub refs: Vec<(Vec<u8>, List)>,
    index: HashMap<Vec<u8>, usize>,
}

impl Bed {
    /// `kh_get` by reference name: the index into [`Bed::refs`].
    pub fn find(&self, name: &[u8]) -> Option<usize> {
        self.index.get(name).copied()
    }
}

/// Why the file could not be loaded (the message samtools prints is [`LoadError::message`]).
#[derive(Debug)]
pub enum LoadError {
    /// `hopen` failed.
    Open(std::io::Error),
    /// Too few columns on a line.
    Columns { line: usize, parsed: i32, need: i32 },
    /// A strand other than `+` or `-`.
    Strand { line: usize, found: u8 },
    /// No entries at all.
    Empty,
}

impl LoadError {
    /// samtools' message for this error (`infile` as given).
    pub fn message(&self, infile: &str) -> String {
        match self {
            LoadError::Open(e) => format!(
                "samtools amplicon: unable to open file {infile}.: {}",
                samx_core::sort::errno_text(e)
            ),
            LoadError::Columns { line, parsed, need } => format!(
                "[amplicon] error: invalid bed file format in line {line} of {infile}.\n\
                 Parsed {parsed} columns, but need at least {need}\n\
                 (N.B. ref/chrom name limited to 1023 characters.)"
            ),
            LoadError::Strand { line, found } => format!(
                "[amplicon] error: bad strand value in line {line}, expecting '+' or '-', \
                 found '{}'.",
                char::from(*found)
            ),
            LoadError::Empty => String::new(),
        }
    }
}

/// Read `infile` (`-` is standard input) like `hopen` + `khgetline`.
pub fn load(infile: &str, get_strand: bool, sort_by_pos: bool) -> Result<Bed, LoadError> {
    let mut data = Vec::new();
    let res = if infile == "-" {
        std::io::stdin().lock().read_to_end(&mut data)
    } else {
        match samx_core::io::open_file(infile) {
            Ok(mut f) => f.read_to_end(&mut data),
            Err(e) => return Err(LoadError::Open(e)),
        }
    };
    // A read error (a directory, say) ends the lines like EOF does in `khgetline`.
    if res.is_err() {
        data.clear();
    }
    parse(&data, get_strand, sort_by_pos)
}

/// `isspace` in the C locale.
#[inline]
fn is_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// The lines `khgetline` returns for `data`, in order (`kgetline` with `hgets`: each `hgets`
/// call reads up to `m - l - 1` bytes or through a newline, and only the part before a NUL byte
/// is kept, so a NUL makes the rest of that chunk vanish and the next chunk join the line).
pub fn lines(data: &[u8]) -> Vec<Vec<u8>> {
    let mut out = Vec::new();
    let mut pos = 0;
    // The kstring's allocated size `m` persists across lines (`line.l = 0` only resets `l`).
    let mut m: usize = 0;
    loop {
        let mut line: Vec<u8> = Vec::new();
        while line.is_empty() || *line.last().expect("non-empty") != b'\n' {
            if m - line.len() < 200 {
                // ks_resize(s, s->m + 200)
                let size = m + 200;
                m = size + (size >> 1);
            }
            // hgets(buf, m - l, fp): at most m - l - 1 bytes, stopping after a newline.
            let room = m - line.len() - 1;
            if pos >= data.len() {
                break;
            }
            let avail = &data[pos..];
            let mut n = avail.len().min(room);
            if let Some(nl) = avail[..n].iter().position(|&b| b == b'\n') {
                n = nl + 1;
            }
            let chunk = &avail[..n];
            pos += n;
            // s->l += strlen(s->s + s->l)
            let keep = chunk.iter().position(|&b| b == 0).unwrap_or(n);
            line.extend_from_slice(&chunk[..keep]);
        }
        if line.is_empty() {
            // kgetline: `s->l == l0` is EOF, even when bytes were read (all after a NUL).
            break;
        }
        if line.last() == Some(&b'\n') {
            line.pop();
            if line.last() == Some(&b'\r') {
                line.pop();
            }
        }
        out.push(line);
    }
    out
}

/// What `sscanf(line, "%1023s %ld %ld %1023s %1023s %c", ...)` stored.
#[derive(Default, Debug)]
struct Scanned {
    /// The return value: conversions done, or -1 for an input failure before the first.
    cols: i32,
    rf: Vec<u8>,
    left: i64,
    right: i64,
    name: Vec<u8>,
    score: Vec<u8>,
    strand: u8,
}

/// A C string scanner over `s` (the line up to its first NUL).
struct Scan<'a> {
    s: &'a [u8],
    i: usize,
}

impl Scan<'_> {
    fn skip_ws(&mut self) {
        while self.i < self.s.len() && is_space(self.s[self.i]) {
            self.i += 1;
        }
    }

    fn at_end(&self) -> bool {
        self.i >= self.s.len()
    }

    /// `%1023s` after the whitespace skip: `None` at the end of input.
    fn word(&mut self) -> Option<Vec<u8>> {
        self.skip_ws();
        if self.at_end() {
            return None;
        }
        let st = self.i;
        while self.i < self.s.len() && !is_space(self.s[self.i]) && self.i - st < 1023 {
            self.i += 1;
        }
        Some(self.s[st..self.i].to_vec())
    }

    /// `%ld`: `Err(true)` for an input failure (end of input), `Err(false)` for a matching
    /// failure (no digits). Values out of range saturate as `strtol` does.
    fn num(&mut self) -> Result<i64, bool> {
        self.skip_ws();
        if self.at_end() {
            return Err(true);
        }
        let mut neg = false;
        if self.s[self.i] == b'+' || self.s[self.i] == b'-' {
            neg = self.s[self.i] == b'-';
            self.i += 1;
        }
        let st = self.i;
        let mut v: i128 = 0;
        while self.i < self.s.len() && self.s[self.i].is_ascii_digit() {
            if v <= i128::from(i64::MAX) + 1 {
                v = v * 10 + i128::from(self.s[self.i] - b'0');
            }
            self.i += 1;
        }
        if self.i == st {
            // A lone sign at the end of input is still a matching failure in glibc.
            return Err(false);
        }
        let v = if neg { -v } else { v };
        Ok(v.clamp(i128::from(i64::MIN), i128::from(i64::MAX)) as i64)
    }
}

fn scan_line(line: &[u8]) -> Scanned {
    let s = match line.iter().position(|&b| b == 0) {
        Some(p) => &line[..p],
        None => line,
    };
    let mut sc = Scan { s, i: 0 };
    let mut r = Scanned::default();
    macro_rules! fail_input {
        () => {{
            if r.cols == 0 {
                r.cols = -1;
            }
            return r;
        }};
    }
    match sc.word() {
        Some(w) => r.rf = w,
        None => fail_input!(),
    }
    r.cols = 1;
    match sc.num() {
        Ok(v) => r.left = v,
        Err(_) => return r,
    }
    r.cols = 2;
    match sc.num() {
        Ok(v) => r.right = v,
        Err(_) => return r,
    }
    r.cols = 3;
    match sc.word() {
        Some(w) => r.name = w,
        None => return r,
    }
    r.cols = 4;
    match sc.word() {
        Some(w) => r.score = w,
        None => return r,
    }
    r.cols = 5;
    sc.skip_ws();
    if sc.at_end() {
        return r;
    }
    r.strand = sc.s[sc.i];
    r.cols = 6;
    r
}

/// `load_bed_file_multi_ref` on the file's bytes.
pub fn parse(data: &[u8], get_strand: bool, sort_by_pos: bool) -> Result<Bed, LoadError> {
    let mut bed = Bed::default();
    let need = if get_strand { 6 } else { 3 };
    for (n, line) in lines(data).iter().enumerate() {
        let line_count = n + 1;
        if line.is_empty() || line[0] == b'#' {
            continue;
        }
        let cstr = match line.iter().position(|&b| b == 0) {
            Some(p) => &line[..p],
            None => &line[..],
        };
        if cstr.starts_with(b"track ") || cstr.starts_with(b"browser ") {
            continue;
        }
        let sc = scan_line(line);
        if sc.cols < need {
            return Err(LoadError::Columns {
                line: line_count,
                parsed: sc.cols,
                need,
            });
        }
        let idx = match bed.index.get(&sc.rf) {
            Some(&i) => i,
            None => {
                bed.refs.push((sc.rf.clone(), List::default()));
                bed.index.insert(sc.rf.clone(), bed.refs.len() - 1);
                bed.refs.len() - 1
            }
        };
        let list = &mut bed.refs[idx].1;
        let mut e = Entry {
            left: sc.left,
            right: sc.right,
            name: (sc.cols >= 4).then(|| sc.name.clone()),
            score: (sc.cols >= 5).then(|| sc.score.clone()),
            rev: false,
            num_reads: 0,
        };
        if get_strand {
            match sc.strand {
                b'+' => e.rev = false,
                b'-' => e.rev = true,
                found => {
                    return Err(LoadError::Strand {
                        line: line_count,
                        found,
                    });
                }
            }
        }
        let len = sc.right.wrapping_sub(sc.left);
        if len > list.longest {
            list.longest = len;
        }
        list.bp.push(e);
    }
    if sort_by_pos {
        for (_, list) in &mut bed.refs {
            // glibc qsort is a stable merge sort here; the comparator is consistent.
            list.bp.sort_by_key(|e| e.right);
        }
    }
    if bed.refs.is_empty() {
        return Err(LoadError::Empty);
    }
    Ok(bed)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ls(s: &[u8]) -> Vec<Vec<u8>> {
        lines(s)
    }

    #[test]
    fn line_splitting() {
        assert_eq!(
            ls(b"a\nb\r\n\nc"),
            vec![b"a".to_vec(), b"b".to_vec(), b"".to_vec(), b"c".to_vec()]
        );
        assert!(ls(b"").is_empty());
        // A NUL drops the rest of its chunk, and the next line joins this one.
        assert_eq!(ls(b"ab\0cd\nef\n"), vec![b"abef".to_vec()]);
        // A long line is read in chunks of 299, 450, ... bytes.
        let mut long = vec![b'x'; 1000];
        long[100] = 0;
        long.push(b'\n');
        long.extend_from_slice(b"y\n");
        let got = ls(&long);
        assert_eq!(got.len(), 2);
        assert_eq!(got[1], b"y");
        // Chunks of 299, 199, 450, 53 bytes: the first loses its 199 bytes from the NUL on.
        assert_eq!(got[0].len(), 1000 - 199);
    }

    #[test]
    fn scanning() {
        let s = scan_line(b"chr1 10 20");
        assert_eq!((s.cols, s.left, s.right), (3, 10, 20));
        assert_eq!(scan_line(b"   ").cols, -1);
        assert_eq!(scan_line(b"chr1 x").cols, 1);
        assert_eq!(scan_line(b"chr1 -").cols, 1);
        let s = scan_line(b"c\t1\t2\tn\t0\t-\textra");
        assert_eq!((s.cols, s.strand), (6, b'-'));
        let s = scan_line(b"c 99999999999999999999 -99999999999999999999");
        assert_eq!((s.left, s.right), (i64::MAX, i64::MIN));
        let s = scan_line(b"c 1 2 n s");
        assert_eq!(s.cols, 5);
    }

    #[test]
    fn sorted_and_grouped() {
        let bed = parse(b"b 5 9\na 1 7 n\nb 0 3\n# c\ntrack x\na 2 7\n", false, true).unwrap();
        assert_eq!(bed.refs[0].0, b"b");
        assert_eq!(
            bed.refs[0].1.bp.iter().map(|e| e.right).collect::<Vec<_>>(),
            vec![3, 9]
        );
        assert_eq!(bed.refs[1].1.bp[0].name.as_deref(), Some(&b"n"[..]));
        assert_eq!(bed.refs[1].1.bp[1].name, None);
        assert_eq!(bed.refs[1].1.longest, 6);
        assert!(matches!(
            parse(b"# only\n", false, true),
            Err(LoadError::Empty)
        ));
        assert!(matches!(
            parse(b"a 1 2 n 0 .\n", true, true),
            Err(LoadError::Strand {
                line: 1,
                found: b'.'
            })
        ));
    }
}
