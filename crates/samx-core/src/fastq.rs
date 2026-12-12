//! FASTQ and FASTA records as htslib 1.25 reads and writes them through `sam_read1` /
//! `sam_write1` (`fastq_parse1`, `fastq_format1` and the `fastq_*` format options in sam.c).
//!
//! Records are raw BAM records (the bytes `bam_write1` writes after `block_size`), so every
//! command that handles raw records can read FASTQ input and write FASTQ output. htslib works on
//! NUL-terminated C strings in places (read names, the UMI regex, `strchr` in the aux parser) and
//! on byte counts in others; both are kept here, so odd inputs (NUL bytes, `\r`, blank lines)
//! give what samtools gives.

use std::io::{self, BufRead};

use regex::bytes::{Regex, RegexBuilder};

use crate::sort::record::{RawRecord, skip_aux};

/// FASTQ (`@` names, quality lines) or FASTA (`>` names, no qualities).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Fastq,
    Fasta,
}

impl Kind {
    fn prefix(self) -> u8 {
        match self {
            Kind::Fastq => b'@',
            Kind::Fasta => b'>',
        }
    }
}

/// htslib's default Illumina UMI regex (`fastq_state_init`).
const DEFAULT_UMI_REGEX: &str = "^[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:([^:#/]+)";
const UMI_TAGS: usize = 5;

/// The `fastq_*` options of a FASTQ/FASTA file (`fastq_state`), set with
/// [`Opts::apply`] in the order htslib applies them (`hts_opt_apply`).
#[derive(Clone, Debug)]
pub struct Opts {
    pub casava: bool,
    pub aux: bool,
    /// `fastq_aux=TAG,TAG`: only these tags (as `tag[0] << 8 | tag[1]`); `None` = all.
    tags: Option<Vec<u16>>,
    /// Barcode tag: the first two bytes of the option value (`strncpy(x->BC, bc, 2)`).
    bc: [u8; 2],
    pub rnum: bool,
    pub name2: bool,
    /// UMI tags; a slot whose first byte is 0 is empty, and `umi[0][0] == 0` disables UMIs.
    umi: [[u8; 2]; UMI_TAGS],
    regex: Option<Regex>,
}

impl Default for Opts {
    fn default() -> Self {
        Self {
            casava: false,
            aux: false,
            tags: None,
            bc: *b"BC",
            rnum: false,
            name2: false,
            umi: [[0; 2]; UMI_TAGS],
            regex: None,
        }
    }
}

fn c_str(s: &[u8]) -> &[u8] {
    match s.iter().position(|&b| b == 0) {
        Some(i) => &s[..i],
        None => s,
    }
}

impl Opts {
    /// `fastq_state_set` for option `name` (`fastq_aux`, `fastq_barcode`, `fastq_rnum`,
    /// `fastq_casava`, `fastq_name2`, `fastq_umi`, `fastq_umi_regex`, lower or upper case) with
    /// its `hts_opt_add` value (`"1"` when given without `=`). Other names are ignored. `Err`
    /// holds htslib's message for a regex it cannot compile.
    pub fn apply(&mut self, name: &str, value: &str) -> Result<(), String> {
        let v = c_str(value.as_bytes());
        match name.to_ascii_lowercase().as_str() {
            "fastq_casava" => self.casava = true,
            "fastq_name2" => self.name2 = true,
            "fastq_rnum" => self.rnum = true,
            "fastq_aux" => {
                self.aux = true;
                if v != b"1" {
                    let tags = self.tags.get_or_insert_with(Vec::new);
                    let at = |i: usize| v.get(i).copied().unwrap_or(0);
                    let mut i = 0;
                    while i + 3 <= v.len() + 1 {
                        if at(i) == b','
                            || at(i + 1) == b','
                            || !(at(i + 2) == b',' || at(i + 2) == 0)
                        {
                            let end = (i + 3).min(v.len());
                            eprintln!(
                                "[W::fastq_state_set] Bad tag format '{}'; skipping option",
                                String::from_utf8_lossy(&v[i.min(end)..end])
                            );
                            break;
                        }
                        let t = u16::from(at(i)) << 8 | u16::from(at(i + 1));
                        if !tags.contains(&t) {
                            tags.push(t);
                        }
                        i += 3;
                    }
                }
            }
            "fastq_barcode" => {
                self.bc = [v.first().copied().unwrap_or(0), 0];
                if self.bc[0] != 0 {
                    self.bc[1] = v.get(1).copied().unwrap_or(0);
                }
            }
            "fastq_umi" => {
                let v: &[u8] = if v == b"1" { b"RX" } else { v };
                let mut n = 0;
                let mut p = 0;
                let at = |i: usize| v.get(i).copied().unwrap_or(0);
                let mut err = false;
                while at(p) != 0 && n < UMI_TAGS {
                    if !at(p).is_ascii_alphabetic() || !at(p + 1).is_ascii_alphanumeric() {
                        err = true;
                        break;
                    }
                    self.umi[n] = [at(p), at(p + 1)];
                    p += 2;
                    if at(p) != 0 && at(p) != b',' {
                        err = true;
                        break;
                    }
                    p += usize::from(at(p) == b',');
                    n += 1;
                }
                for slot in &mut self.umi[n..] {
                    *slot = [0; 2];
                }
                if err {
                    eprintln!(
                        "[W::fastq_state_set] Bad UMI tag list '{}'",
                        String::from_utf8_lossy(v)
                    );
                }
            }
            "fastq_umi_regex" => {
                let re = String::from_utf8_lossy(v);
                match RegexBuilder::new(&re).unicode(false).build() {
                    Ok(r) => self.regex = Some(r),
                    Err(_) => {
                        return Err(format!(
                            "[E::fastq_state_set] Regular expression '{re}' is not supported"
                        ));
                    }
                }
            }
            _ => {}
        }
        Ok(())
    }

    /// Apply every `fastq_*` entry of an `hts_opt` list (name, value), in order.
    pub fn apply_all<'a>(
        &mut self,
        list: impl IntoIterator<Item = (&'a str, &'a str)>,
    ) -> Result<(), String> {
        for (n, v) in list {
            self.apply(n, v)?;
        }
        Ok(())
    }

    fn umi_enabled(&self) -> bool {
        self.umi[0][0] != 0
    }

    fn umi_regex(&mut self) -> &Regex {
        self.regex.get_or_insert_with(|| {
            RegexBuilder::new(DEFAULT_UMI_REGEX)
                .unicode(false)
                .build()
                .expect("default UMI regex compiles")
        })
    }

    fn tag_wanted(&self, t: u16) -> bool {
        self.tags.as_ref().is_none_or(|l| l.contains(&t))
    }
}

/// `is_fastaq` on htslib's format-detection peek (up to 1024 bytes, decompressed for gzip):
/// a `>` or `@` first line of text only, then a line of base letters (or too short to tell).
pub fn detect(peek: &[u8]) -> Option<Kind> {
    let s = &peek[..peek.len().min(1024)];
    let kind = match s.first() {
        Some(b'>') => Kind::Fasta,
        Some(b'@') => Kind::Fastq,
        _ => return None,
    };
    // hts_detect_format2 tests these first: a fourth byte <= 4 (binary magic numbers) and SAM
    // header lines.
    if s.len() >= 4 && s[3] <= 4 {
        return None;
    }
    if kind == Kind::Fastq
        && s.len() >= 4
        && [b"@HD\t", b"@SQ\t", b"@RG\t", b"@PG\t", b"@CO\t"].contains(&&[s[0], s[1], s[2], s[3]])
    {
        return None;
    }
    let eol = s.iter().position(|&b| b == b'\n');
    let first = &s[..eol.unwrap_or(s.len())];
    if !first
        .iter()
        .all(|&b| b >= b' ' || b == b'\t' || b == b'\r' || b == b'\n')
    {
        return None;
    }
    let Some(eol) = eol else {
        return Some(kind);
    };
    let mut u = eol + 1;
    while u < s.len() && (NT16[s[u] as usize] != 15 || s[u].eq_ignore_ascii_case(&b'N')) {
        if s[u] == b'=' {
            return None;
        }
        u += 1;
    }
    (u == s.len() || s[u] == b'\r' || s[u] == b'\n').then_some(kind)
}

/// htslib `seq_nt16_table`.
pub const NT16: [u8; 256] = {
    let mut t = [15u8; 256];
    let codes = b"=ACMGRSVTWYHKDBN";
    let mut i = 0;
    while i < 16 {
        t[codes[i] as usize] = i as u8;
        t[codes[i].to_ascii_lowercase() as usize] = i as u8;
        i += 1;
    }
    t[b'U' as usize] = 8;
    t[b'u' as usize] = 8;
    // Digits 0-3 are the 1-bit codes of A, C, G, T.
    t[b'0' as usize] = 1;
    t[b'1' as usize] = 2;
    t[b'2' as usize] = 4;
    t[b'3' as usize] = 8;
    t
};

/// A FASTQ/FASTA parse failure (`sam_read1` returning -2), with htslib's log line if any.
#[derive(Debug)]
pub struct ParseError(pub Option<String>);

impl std::fmt::Display for ParseError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.0.as_deref().unwrap_or("FASTQ/FASTA parse error"))
    }
}

impl std::error::Error for ParseError {}

impl From<ParseError> for io::Error {
    fn from(e: ParseError) -> Self {
        io::Error::new(io::ErrorKind::InvalidData, e)
    }
}

/// Where a [`Reader`] gets its lines (`hts_getline`).
pub trait LineRead {
    /// The next line into `buf` (cleared first), without its `\n` and the `\r` htslib drops;
    /// `Ok(false)` at EOF (nothing read). `gz_lines`: the text came through BGZF/gzip
    /// (`bgzf_getline`: a trailing `\r` goes even without a `\n`), else `kgetline2` (only a
    /// `\r` before the `\n` goes).
    fn read_line_into(&mut self, buf: &mut Vec<u8>, gz_lines: bool) -> io::Result<bool>;
}

impl<T: BufRead + ?Sized> LineRead for T {
    fn read_line_into(&mut self, buf: &mut Vec<u8>, gz_lines: bool) -> io::Result<bool> {
        buf.clear();
        let n = self.read_until(b'\n', buf)?;
        if n == 0 {
            return Ok(false);
        }
        if buf.last() == Some(&b'\n') {
            buf.pop();
            if buf.last() == Some(&b'\r') {
                buf.pop();
            }
        } else if gz_lines && buf.last() == Some(&b'\r') {
            buf.pop();
        }
        Ok(true)
    }
}

/// Reads FASTQ/FASTA records (`fastq_parse1`) from text that has already been decompressed.
pub struct Reader<R> {
    inner: R,
    kind: Kind,
    /// Lines come through `bgzf_getline` (compressed input: a trailing `\r` goes even without
    /// a `\n`) instead of `kgetline2`.
    gz_lines: bool,
    opts: Opts,
    /// The name line, NUL-terminated (`x->name`).
    name: Vec<u8>,
    /// `fp->line`: for FASTA, the `>` line that ended the previous record.
    line: Vec<u8>,
    /// `fp->line.s` is set (FASTA: the next name line is already in `line`).
    have_line: bool,
    seq: Vec<u8>,
    qual: Vec<u8>,
    aux: Vec<u8>,
}

impl<R: LineRead> Reader<R> {
    pub fn new(inner: R, kind: Kind, compressed: bool) -> Self {
        Self {
            inner,
            kind,
            gz_lines: compressed,
            opts: Opts::default(),
            name: Vec::new(),
            line: Vec::new(),
            have_line: false,
            seq: Vec::new(),
            qual: Vec::new(),
            aux: Vec::new(),
        }
    }

    pub fn kind(&self) -> Kind {
        self.kind
    }

    pub fn opts_mut(&mut self) -> &mut Opts {
        &mut self.opts
    }

    /// `hts_getline` into `buf`: `Ok(false)` at EOF (nothing read).
    fn getline(&mut self, which: Which) -> io::Result<bool> {
        let buf = match which {
            Which::Name => &mut self.name,
            Which::Line => &mut self.line,
        };
        self.inner.read_line_into(buf, self.gz_lines)
    }

    /// The next record as a raw BAM record in `rec`: `Ok(true)`, or `Ok(false)` at the end
    /// (`sam_read1` -1). `Err` is a parse error (-2) or an I/O error.
    pub fn read(&mut self, rec: &mut Vec<u8>) -> io::Result<bool> {
        let bad = || -> io::Error { ParseError(None).into() };
        if self.kind == Kind::Fasta && self.have_line {
            if self.line.is_empty() {
                return Ok(false);
            }
            std::mem::swap(&mut self.name, &mut self.line);
            self.line.clear();
        } else if !self.getline(Which::Name)? {
            return Ok(false);
        }
        let nprefix = self.kind.prefix();
        // C string view: the line is NUL-terminated.
        let l_line = self.name.len();
        self.name.push(0);
        if self.name[0] != nprefix {
            return Err(bad());
        }
        let s = &mut self.name;

        // SRA names: the second field is the read name.
        let mut i = 0usize;
        let mut name_start = 1usize;
        if self.opts.name2 {
            let cs = c_str(s);
            if let Some(cp) = cs.iter().position(|&b| b == b' ' || b == b'\t') {
                let mut cp = cp;
                while s[cp] == b' ' || s[cp] == b'\t' {
                    cp += 1;
                }
                cp -= 1;
                s[cp] = b'@';
                i = cp;
                name_start = cp + 1;
            }
        }
        let mut name_l = l_line;
        while i < l_line && !is_space(s[i]) {
            i += 1;
        }
        if i < l_line {
            s[i] = 0;
            name_l = i;
            i += 1;
        }
        while i < l_line && is_space(s[i]) {
            i += 1;
        }
        let comment = i; // comment is s[comment..l_line]

        // Sequence lines.
        self.seq.clear();
        let stop = match self.kind {
            Kind::Fastq => b'+',
            Kind::Fasta => b'>',
        };
        loop {
            let got = self.getline(Which::Line)?;
            self.have_line = true;
            if !got {
                if self.kind == Kind::Fastq {
                    return Err(bad());
                }
                break;
            }
            if self.line.first() == Some(&stop) {
                break;
            }
            self.seq.extend_from_slice(&self.line);
        }
        // Quality lines.
        let has_qual = self.kind == Kind::Fastq;
        if has_qual {
            let mut remainder = self.seq.len();
            self.qual.clear();
            loop {
                if !self.getline(Which::Line)? {
                    return Err(bad());
                }
                if self.line.len() > remainder {
                    return Err(bad());
                }
                self.qual.extend_from_slice(&self.line);
                remainder -= self.line.len();
                if remainder == 0 {
                    break;
                }
            }
            for q in &mut self.qual {
                *q = q.wrapping_sub(b'!');
            }
        }

        let s = &mut self.name;
        let mut flag: u16 = 4;
        let pflag: u16 = 8 | 1;
        if name_l > 2 && s[name_l - 2] == b'/' && s[name_l - 1].is_ascii_digit() {
            flag |= match s[name_l - 1] {
                b'1' => 64 | pflag,
                b'2' => 128 | pflag,
                _ => 64 | 128 | pflag,
            };
            name_l -= 2;
            s[name_l] = 0;
        }

        // Illumina UMI in the read name.
        let mut umi: Vec<u8> = Vec::new();
        if self.opts.umi_enabled() {
            let caps = {
                let hay = c_str(&self.name);
                let re = self.opts.umi_regex();
                re.captures(hay)
                    .and_then(|c| c.get(1).map(|m| (m.start(), m.end())))
            };
            if let Some((so, eo)) = caps {
                let s = &mut self.name;
                let len = eo - so;
                if len > 255 {
                    return Err(ParseError(Some(
                        "[E::fastq_parse1] SAM read name is too long".into(),
                    ))
                    .into());
                }
                umi.extend(s[so..eo].iter().map(
                    |&b| {
                        if b.is_ascii_alphabetic() { b } else { b'-' }
                    },
                ));
                if len > 0 {
                    umi.push(0);
                    name_l = so;
                    if name_l > 0 && s[name_l - 1] == b':' {
                        name_l -= 1;
                    }
                    let mut cp = eo;
                    while s[cp] != 0 {
                        s[name_l] = s[cp];
                        name_l += 1;
                        cp += 1;
                    }
                    s[name_l] = 0;
                }
            }
        }

        // bam_set1
        let Some(l_name) = name_l.checked_sub(name_start) else {
            return Err(ParseError(Some("[E::bam_set1] Query name too long".into())).into());
        };
        if l_name > 254 {
            return Err(ParseError(Some("[E::bam_set1] Query name too long".into())).into());
        }
        let name = &self.name[name_start..name_start + l_name];
        build_unmapped(
            rec,
            name,
            flag,
            &self.seq,
            if has_qual { Some(&self.qual) } else { None },
        );
        let mut status = Ok(true);
        if !umi.is_empty() {
            aux_append(rec, self.opts.umi[0], b'Z', &umi);
        }

        // CASAVA comment: <read>:<is_filtered>:<control_bits>:<barcode>
        let s = &mut self.name;
        let kc = &s[comment..l_line];
        let mut barcode_len = 0usize;
        if self.opts.casava
            && kc.len() > 6
            && (kc[1] | kc[3]) == b':'
            && kc[0].is_ascii_digit()
            && let Some((v, end)) = strtol(&s[comment + 4..])
            && v >= 0
            && end != 0
            && s[comment + 4 + end] == b':'
        {
            let endptr = comment + 4 + end;
            let f = match s[comment] {
                b'1' => 64 | pflag,
                b'2' => 128 | pflag,
                _ => 64 | 128 | pflag,
            };
            or_flag(rec, f);
            if s[comment + 2] == b'Y' {
                or_flag(rec, 512);
            }
            if !s[endptr + 1].is_ascii_digit() {
                let barcode = endptr + 1;
                let mut i = barcode - comment;
                while i < l_line - comment {
                    if is_space(s[comment + i]) {
                        break;
                    }
                    i += 1;
                }
                s[comment + i] = 0;
                barcode_len = i + 1 - (barcode - comment);
                let bc = self.opts.bc;
                aux_append(rec, bc, b'Z', &s[barcode..barcode + barcode_len]);
            }
        }

        if !self.opts.aux {
            return status;
        }
        self.aux.clear();
        if aux_parse_lenient(
            &self.name,
            comment + barcode_len,
            l_line,
            &mut self.aux,
            &self.opts,
        )
        .is_err()
        {
            // htslib logged why (`sam_parse_B_vals_r`).
            status = Err(io::Error::new(
                io::ErrorKind::InvalidData,
                noodles::sam::samx_log::Reported,
            ));
        }
        rec.extend_from_slice(&self.aux);
        status
    }
}

#[derive(Clone, Copy)]
enum Which {
    Name,
    Line,
}

/// C `isspace` in the C locale.
fn is_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// A signed C `char` compared with `'\t'`: `*q > '\t'` (bytes >= 0x80 are negative).
fn gt_tab(b: u8) -> bool {
    (b as i8) > b'\t' as i8
}

/// C `strtol(s, &end, 10)` on a NUL-terminated buffer: the value (saturated) and the number of
/// bytes consumed, `None` when no digits were found.
fn strtol(s: &[u8]) -> Option<(i64, usize)> {
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    let mut i = 0;
    while is_space(at(i)) {
        i += 1;
    }
    let neg = at(i) == b'-';
    if at(i) == b'-' || at(i) == b'+' {
        i += 1;
    }
    let start = i;
    let mut v: i64 = 0;
    let mut over = false;
    while at(i).is_ascii_digit() {
        let d = i64::from(at(i) - b'0');
        match v.checked_mul(10).and_then(|x| x.checked_add(d)) {
            Some(x) => v = x,
            None => over = true,
        }
        i += 1;
    }
    if i == start {
        return None;
    }
    let v = if over {
        if neg { i64::MIN } else { i64::MAX }
    } else if neg {
        -v
    } else {
        v
    };
    Some((v, i))
}

fn or_flag(rec: &mut [u8], f: u16) {
    let v = u16::from_le_bytes([rec[14], rec[15]]) | f;
    rec[14..16].copy_from_slice(&v.to_le_bytes());
}

/// `bam_aux_append` (the value bytes as given; `Z` values include their NUL).
fn aux_append(rec: &mut Vec<u8>, tag: [u8; 2], ty: u8, data: &[u8]) {
    rec.extend_from_slice(&tag);
    rec.push(ty);
    rec.extend_from_slice(data);
}

/// `bam_set1` for an unmapped, unplaced read: raw record into `rec`. `name` is copied with
/// `strncpy` semantics (bytes after a NUL become NUL); an empty name is `*`. `qual` `None`
/// stores 0xFF qualities (`*`).
pub fn build_unmapped(rec: &mut Vec<u8>, name: &[u8], flag: u16, seq: &[u8], qual: Option<&[u8]>) {
    let name: &[u8] = if name.is_empty() { b"*" } else { name };
    rec.clear();
    // tid -1, pos -1, l_read_name, mapq 0, bin_mq_nl bin bam_reg2bin(-1, 0) = 4680, n_cigar 0,
    // flag, l_seq, mtid -1, mpos -1, tlen 0.
    let mut core = [0u8; 32];
    core[0..8].fill(0xff);
    core[8] = (name.len() + 1) as u8;
    core[10..12].copy_from_slice(&4680u16.to_le_bytes());
    core[14..16].copy_from_slice(&flag.to_le_bytes());
    core[16..20].copy_from_slice(&(seq.len() as u32).to_le_bytes());
    core[20..28].fill(0xff);
    rec.extend_from_slice(&core);
    let cut = name.iter().position(|&b| b == 0).unwrap_or(name.len());
    rec.extend_from_slice(&name[..cut]);
    rec.resize(rec.len() + (name.len() - cut) + 1, 0);
    let (pairs, rest) = seq.as_chunks::<2>();
    for &[a, b] in pairs {
        rec.push(NT16[a as usize] << 4 | NT16[b as usize]);
    }
    if let [b] = rest {
        rec.push(NT16[*b as usize] << 4);
    }
    match qual {
        Some(q) => rec.extend_from_slice(q),
        None => rec.resize(rec.len() + seq.len(), 0xff),
    }
}

/// htslib's lenient `aux_parse` (FASTQ comments): SAM-style `TG:T:VALUE` fields in
/// `buf[start..end]` (`buf[end]` is a NUL) appended to `out`. `Err` is the one failure lenient
/// mode keeps: a malformed `B` array.
fn aux_parse_lenient(
    buf: &[u8],
    start: usize,
    end: usize,
    out: &mut Vec<u8>,
    opts: &Opts,
) -> Result<(), ()> {
    let at = |i: usize| buf.get(i).copied().unwrap_or(0);
    let mut q = start;
    let p = end;
    // Lenient error recovery: skip the word and following spaces, drop the partial field.
    let skip_word = |q: &mut usize| {
        while *q < p && !is_space(at(*q)) {
            *q += 1;
        }
        while *q < p && is_space(at(*q)) {
            *q += 1;
        }
    };
    loop {
        let checkpoint = out.len();
        if q >= p || p - q < 5 {
            break;
        }
        // `q[0] < '!'` on signed chars.
        if (at(q) as i8) < b'!' as i8 || (at(q + 1) as i8) < b'!' as i8 {
            skip_word(&mut q);
            out.truncate(checkpoint);
            continue;
        }
        if (at(q + 2) | at(q + 4)) != b':' {
            skip_word(&mut q);
            continue;
        }
        let tt = u16::from(at(q)) << 8 | u16::from(at(q + 1));
        if !opts.tag_wanted(tt) {
            while q < p && at(q) != b'\t' {
                q += 1;
            }
            continue;
        }
        out.extend_from_slice(&[at(q), at(q + 1)]);
        q += 3;
        let ty = at(q);
        q += 2;
        if ty != b'Z' && ty != b'H' && !gt_tab(at(q)) {
            skip_word(&mut q);
            out.truncate(checkpoint);
            continue;
        }
        match ty {
            b'A' | b'a' | b'c' | b'C' => {
                out.push(b'A');
                out.push(at(q));
                q += 1;
            }
            b'i' | b'I' => {
                let mut over = false;
                if at(q) == b'-' {
                    let (x, e) = str2int(buf, q, 32, &mut over);
                    q = e;
                    let x = x as i32;
                    if x >= i32::from(i8::MIN) {
                        out.push(b'c');
                        out.push(x as u8);
                    } else if x >= i32::from(i16::MIN) {
                        out.push(b's');
                        out.extend_from_slice(&(x as i16).to_le_bytes());
                    } else {
                        out.push(b'i');
                        out.extend_from_slice(&x.to_le_bytes());
                    }
                } else {
                    let (x, e) = str2uint(buf, q, 32, &mut over);
                    q = e;
                    let x = x as u32;
                    if x <= u32::from(u8::MAX) {
                        out.push(b'C');
                        out.push(x as u8);
                    } else if x <= u32::from(u16::MAX) {
                        out.push(b'S');
                        out.extend_from_slice(&(x as u16).to_le_bytes());
                    } else {
                        out.push(b'I');
                        out.extend_from_slice(&x.to_le_bytes());
                    }
                }
            }
            b'f' => {
                let (v, e) = strtod(buf, q);
                q = e;
                out.push(b'f');
                out.extend_from_slice(&(v as f32).to_le_bytes());
            }
            b'd' => {
                let (v, e) = strtod(buf, q);
                q = e;
                out.push(b'd');
                out.extend_from_slice(&v.to_le_bytes());
            }
            b'Z' | b'H' => {
                let mut e = q;
                while at(e) != 0 && at(e) != b'\t' {
                    e += 1;
                }
                if ty == b'H' && (e - q) & 1 != 0 {
                    skip_word(&mut q);
                    out.truncate(checkpoint);
                    continue;
                }
                out.push(ty);
                out.extend_from_slice(&buf[q.min(buf.len())..e.min(buf.len())]);
                out.push(0);
                q = e;
            }
            b'B' => {
                let sub = at(q);
                q += 1;
                if at(q) != 0 && at(q) != b',' && at(q) != b'\t' {
                    skip_word(&mut q);
                    out.truncate(checkpoint);
                    continue;
                }
                q = parse_b_array(buf, sub, q, out, 0)?;
            }
            _ => {
                skip_word(&mut q);
                out.truncate(checkpoint);
                continue;
            }
        }
        while gt_tab(at(q)) {
            q += 1;
        }
        q += 1;
    }
    Ok(())
}

/// `skip_to_comma_`
fn skip_to_comma(buf: &[u8], mut q: usize) -> usize {
    let at = |i: usize| buf.get(i).copied().unwrap_or(0);
    while gt_tab(at(q)) && at(q) != b',' {
        q += 1;
    }
    q
}

/// `sam_parse_B_vals_r`: `q` points at the first `,`; returns the index after the values.
fn parse_b_array(buf: &[u8], ty: u8, q0: usize, out: &mut Vec<u8>, ctr: u32) -> Result<usize, ()> {
    if ctr + 1 > 2 {
        b_error(b"Malformed data in B:", ty, b" array");
        return Err(());
    }
    let at = |i: usize| buf.get(i).copied().unwrap_or(0);
    let size = match ty {
        b'A' | b'c' | b'C' => 1,
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        _ => {
            b_error(b"Unrecognized type B:", ty, b"");
            return Err(());
        }
    };
    let orig = out.len();
    out.push(b'B');
    out.push(ty);
    let len_at = out.len();
    out.extend_from_slice(&[0; 4]);
    let mut q = q0;
    let mut n: u32 = 0;
    let mut over = false;
    let signed = matches!(ty, b'c' | b's' | b'i');
    if matches!(ty, b'c' | b'C' | b's' | b'S' | b'i' | b'I' | b'f') {
        while at(q) == b',' {
            n += 1;
            if ty == b'f' {
                let (v, e) = strtod(buf, q + 1);
                q = e;
                out.extend_from_slice(&(v as f32).to_le_bytes());
                continue;
            }
            let bits = size * 8;
            if signed {
                let (v, e) = str2int(buf, q + 1, bits, &mut over);
                q = e;
                out.extend_from_slice(&v.to_le_bytes()[..size as usize]);
            } else if at(q + 1) != b'-' {
                let (v, e) = str2uint(buf, q + 1, bits, &mut over);
                q = e;
                out.extend_from_slice(&v.to_le_bytes()[..size as usize]);
            } else {
                over = true;
                q = skip_to_comma(buf, q + 1);
            }
        }
    }
    if at(q) != b'\t' && at(q) != 0 {
        b_error(b"Malformed B:", ty, b"");
        return Err(());
    }
    out[len_at..len_at + 4].copy_from_slice(&n.to_le_bytes());
    if !over {
        return Ok(q);
    }
    // The given type was too small: pick one that fits every value and parse again.
    let r = q;
    let mut q = q0;
    let (mut max, mut min) = (0i64, 0i64);
    let mut over = false;
    out.truncate(orig);
    while q < r {
        let (v, e) = str2int(buf, q + 1, 64, &mut over);
        q = skip_to_comma(buf, e);
        max = max.max(v);
        min = min.min(v);
    }
    if !over {
        let t = if min < 0 {
            if min >= i64::from(i8::MIN) && max <= i64::from(i8::MAX) {
                Some(b'c')
            } else if min >= i64::from(i16::MIN) && max <= i64::from(i16::MAX) {
                Some(b's')
            } else if min >= i64::from(i32::MIN) && max <= i64::from(i32::MAX) {
                Some(b'i')
            } else {
                None
            }
        } else if max < i64::from(u8::MAX) {
            Some(b'C')
        } else if max <= i64::from(u16::MAX) {
            Some(b'S')
        } else if max <= i64::from(u32::MAX) {
            Some(b'I')
        } else {
            None
        };
        if let Some(t) = t {
            return parse_b_array(buf, t, q0, out, ctr + 1);
        }
    }
    noodles::sam::samx_log::log(
        b"[E::sam_parse_B_vals_r] Numeric value in B array out of allowed range",
    );
    Err(())
}

/// `[E::sam_parse_B_vals_r] <pre><ty><post>`, as htslib logs a bad `B` array.
#[cold]
fn b_error(pre: &[u8], ty: u8, post: &[u8]) {
    let mut l = b"[E::sam_parse_B_vals_r] ".to_vec();
    l.extend_from_slice(pre);
    l.push(ty);
    l.extend_from_slice(post);
    noodles::sam::samx_log::log(&l);
}

/// htslib `hts_str2int` (signed, `bits` wide): value and end index; sets `failed` on overflow.
fn str2int(buf: &[u8], q: usize, bits: u32, failed: &mut bool) -> (i64, usize) {
    let at = |i: usize| buf.get(i).copied().unwrap_or(0);
    let mut v = q;
    let mut limit: u64 = (1u64 << (bits - 1)) - 1;
    let neg = at(v) == b'-';
    if neg {
        limit += 1;
        v += 1;
    } else if at(v) == b'+' {
        v += 1;
    }
    let mut n: u64 = 0;
    while at(v).is_ascii_digit() {
        let d = u64::from(at(v) - b'0');
        if n < limit / 10 || (n == limit / 10 && d <= limit % 10) {
            n = n * 10 + d;
            v += 1;
        } else {
            while at(v).is_ascii_digit() {
                v += 1;
            }
            n = limit;
            *failed = true;
            break;
        }
    }
    (
        if neg {
            (n as i64).wrapping_neg()
        } else {
            n as i64
        },
        v,
    )
}

/// htslib `hts_str2uint`.
fn str2uint(buf: &[u8], q: usize, bits: u32, failed: &mut bool) -> (u64, usize) {
    let at = |i: usize| buf.get(i).copied().unwrap_or(0);
    let mut v = q;
    let limit: u64 = if bits < 64 {
        (1u64 << bits) - 1
    } else {
        u64::MAX
    };
    if at(v) == b'+' {
        v += 1;
    }
    let mut n: u64 = 0;
    while at(v).is_ascii_digit() {
        let d = u64::from(at(v) - b'0');
        if n < limit / 10 || (n == limit / 10 && d <= limit % 10) {
            n = n * 10 + d;
            v += 1;
        } else {
            while at(v).is_ascii_digit() {
                v += 1;
            }
            n = limit;
            *failed = true;
            break;
        }
    }
    (n, v)
}

/// C `strtod` on a NUL-terminated buffer from index `q`: value and end index (`q` itself when
/// nothing converts). Decimal, hexadecimal, `inf`/`infinity` and `nan[(...)]` forms.
pub fn strtod(buf: &[u8], q: usize) -> (f64, usize) {
    let at = |i: usize| buf.get(i).copied().unwrap_or(0);
    let mut i = q;
    while is_space(at(i)) {
        i += 1;
    }
    let neg = at(i) == b'-';
    if at(i) == b'-' || at(i) == b'+' {
        i += 1;
    }
    let sign = |v: f64| if neg { -v } else { v };
    let lower = |k: usize| at(k).to_ascii_lowercase();
    // inf / infinity / nan
    if lower(i) == b'i' && lower(i + 1) == b'n' && lower(i + 2) == b'f' {
        let mut e = i + 3;
        if (0..5).all(|k| lower(e + k) == b"inity"[k]) {
            e += 5;
        }
        return (sign(f64::INFINITY), e);
    }
    if lower(i) == b'n' && lower(i + 1) == b'a' && lower(i + 2) == b'n' {
        let mut e = i + 3;
        if at(e) == b'(' {
            let mut k = e + 1;
            while at(k).is_ascii_alphanumeric() || at(k) == b'_' {
                k += 1;
            }
            if at(k) == b')' {
                e = k + 1;
            }
        }
        return (sign(f64::NAN), e);
    }
    // Hexadecimal
    if at(i) == b'0' && lower(i + 1) == b'x' {
        let mut k = i + 2;
        let mut mant: f64 = 0.0;
        let mut digits = 0;
        let mut exp: i64 = 0;
        while at(k).is_ascii_hexdigit() {
            mant = mant * 16.0 + f64::from((at(k) as char).to_digit(16).unwrap_or(0));
            digits += 1;
            k += 1;
        }
        if at(k) == b'.' {
            k += 1;
            while at(k).is_ascii_hexdigit() {
                mant = mant * 16.0 + f64::from((at(k) as char).to_digit(16).unwrap_or(0));
                exp -= 4;
                digits += 1;
                k += 1;
            }
        }
        if digits == 0 {
            // "0x" with no digits: just the "0".
            return (sign(0.0), i + 1);
        }
        if lower(k) == b'p' {
            let mut e = k + 1;
            let eneg = at(e) == b'-';
            if at(e) == b'-' || at(e) == b'+' {
                e += 1;
            }
            if at(e).is_ascii_digit() {
                let mut x: i64 = 0;
                while at(e).is_ascii_digit() {
                    x = (x * 10 + i64::from(at(e) - b'0')).min(1 << 20);
                    e += 1;
                }
                exp += if eneg { -x } else { x };
                k = e;
            }
        }
        return (sign(mant * 2f64.powi(exp.clamp(-2000, 2000) as i32)), k);
    }
    // Decimal
    let mut k = i;
    let mut text = String::new();
    while at(k).is_ascii_digit() {
        text.push(at(k) as char);
        k += 1;
    }
    let int_digits = text.len();
    let mut frac_digits = 0;
    if at(k) == b'.' {
        let mut f = k + 1;
        let mut frac = String::new();
        while at(f).is_ascii_digit() {
            frac.push(at(f) as char);
            f += 1;
        }
        frac_digits = frac.len();
        if int_digits + frac_digits > 0 {
            text.push('.');
            text.push_str(&frac);
            k = f;
        }
    }
    if int_digits + frac_digits == 0 {
        return (0.0, q);
    }
    if lower(k) == b'e' {
        let mut e = k + 1;
        let mut et = String::from("e");
        if at(e) == b'-' || at(e) == b'+' {
            et.push(at(e) as char);
            e += 1;
        }
        if at(e).is_ascii_digit() {
            while at(e).is_ascii_digit() {
                et.push(at(e) as char);
                e += 1;
            }
            text.push_str(&et);
            k = e;
        }
    }
    if text.starts_with('.') {
        text.insert(0, '0');
    }
    (sign(text.parse::<f64>().unwrap_or(0.0)), k)
}

/// `fastq_format1`: the FASTQ (`kind` Fastq) or FASTA text of raw record `rec` into `out`.
/// `Err` when the aux data is corrupt (`sam_format_aux1` fails).
#[allow(clippy::result_unit_err)]
pub fn format_record(opts: &Opts, kind: Kind, rec: &[u8], out: &mut Vec<u8>) -> Result<(), ()> {
    if rec.len() < 32 {
        return Err(());
    }
    let flag = rec.flag();
    let len = rec.l_seq();
    let seq_off = 32 + rec.l_read_name() + 4 * rec.n_cigar();
    if rec.len() < seq_off || rec.len() - seq_off < len.div_ceil(2) + len {
        return Err(());
    }
    // htslib holds a long CIGAR in the record and no CG tag.
    let aux = crate::raw::mem_view(rec).1;
    out.push(kind.prefix());
    let name_at = out.len();
    out.extend_from_slice(rec.qname());

    if opts.umi_enabled() {
        // Temporarily take off a trailing '#num'.
        let mut l = out.len() - name_at + 1; // index in "<prefix><name>" of the C string end
        let s = |i: usize, out: &Vec<u8>| -> u8 { out.get(name_at - 1 + i).copied().unwrap_or(0) };
        while l > 0 && s(l, out) != b':' && s(l, out) != b'#' {
            l -= 1;
        }
        let total = out.len() - (name_at - 1);
        let mut plex: Vec<u8> = Vec::new();
        if s(l, out) == b'#' && total - l < 255 {
            plex.extend_from_slice(&out[name_at - 1 + l..]);
            out.truncate(name_at - 1 + l);
        }
        let mut bc = None;
        for t in &opts.umi {
            if let Some(i) = aux_find(aux, *t) {
                bc = Some(i);
                break;
            }
        }
        if let Some(i) = bc
            && aux[i] == b'Z'
        {
            out.push(b':');
            for &c in c_str(&aux[i + 1..]) {
                out.push(if c.is_ascii_alphabetic() {
                    c.to_ascii_uppercase()
                } else {
                    b'+'
                });
            }
        }
        out.extend_from_slice(&plex);
    }

    if opts.rnum && flag & 1 != 0 {
        match flag & (64 | 128) {
            64 => out.extend_from_slice(b"/1"),
            128 => out.extend_from_slice(b"/2"),
            _ => {}
        }
    }

    if opts.casava {
        let rnum = if flag & 64 != 0 {
            1
        } else if flag & 128 != 0 {
            2
        } else {
            0
        };
        let filtered = if flag & 512 != 0 { b'Y' } else { b'N' };
        out.extend_from_slice(format!(" {rnum}:").as_bytes());
        out.push(filtered);
        out.extend_from_slice(b":0:");
        match aux_find(aux, opts.bc) {
            None => out.push(b'0'),
            Some(i) => {
                let val = c_str(&aux[i + 1..]);
                let ok = aux[i] == b'Z' && val.first().is_some_and(u8::is_ascii_alphabetic);
                if ok {
                    for &c in val {
                        out.push(if !c.is_ascii_alphabetic() {
                            b'+'
                        } else {
                            c.to_ascii_uppercase()
                        });
                    }
                } else {
                    eprintln!("[W::fastq_format1] BC tag starts with non-sequence base; using '0'");
                    out.push(b'0');
                }
            }
        }
    }

    if opts.aux {
        let mut s = 0usize;
        while aux.len().saturating_sub(s) >= 4 {
            let tt = u16::from(aux[s]) << 8 | u16::from(aux[s + 1]);
            if opts.tag_wanted(tt) {
                out.push(b'\t');
                s = crate::raw::sam::format_aux1(aux, s, out).ok_or(())?;
            } else {
                match skip_aux(aux, s + 2) {
                    Some(n) => s = n,
                    None => break,
                }
            }
        }
    }

    out.push(b'\n');
    let seq = &rec[seq_off..];
    let rev = flag & 16 != 0;
    // Two bases per packed byte; the reverse strand is complemented here and reversed below.
    let pairs = if rev { &PAIRS_COMP } else { &PAIRS };
    let at = out.len();
    out.resize(at + len, 0);
    let dst = &mut out[at..];
    let (two, last) = dst.as_chunks_mut::<2>();
    for (d, &b) in two.iter_mut().zip(seq) {
        *d = pairs[usize::from(b)];
    }
    if let [l] = last {
        *l = pairs[usize::from(seq[len / 2])][0];
    }
    if rev {
        dst.reverse();
    }
    if kind == Kind::Fastq {
        out.extend_from_slice(b"\n+\n");
        let qual = &seq[len.div_ceil(2)..];
        if qual.first() == Some(&0xff) {
            out.resize(out.len() + len, b'B');
        } else {
            let at = out.len();
            out.extend_from_slice(&qual[..len]);
            let dst = &mut out[at..];
            for q in dst.iter_mut() {
                *q = q.wrapping_add(33);
            }
            if rev {
                dst.reverse();
            }
        }
    }
    out.push(b'\n');
    Ok(())
}

/// The two bases of a packed sequence byte (`seq_nt16_str`), and their complements as
/// `fastq_format1` prints a reverse-strand read (code 0, `=`, becomes `!`).
const PAIRS: [[u8; 2]; 256] = pair_table(b"=ACMGRSVTWYHKDBN");
const PAIRS_COMP: [[u8; 2]; 256] = pair_table(b"!TGKCYSBAWRDMHVN");

const fn pair_table(chars: &[u8; 16]) -> [[u8; 2]; 256] {
    let mut t = [[0u8; 2]; 256];
    let mut b = 0;
    while b < 256 {
        t[b] = [chars[b >> 4], chars[b & 15]];
        b += 1;
    }
    t
}

/// `bam_aux_get` without validation of later fields: index of the type byte of `tag`.
fn aux_find(aux: &[u8], tag: [u8; 2]) -> Option<usize> {
    let mut s = 0usize;
    while aux.len().saturating_sub(s) >= 3 {
        if aux[s] == tag[0] && aux[s + 1] == tag[1] {
            return Some(s + 2);
        }
        s = skip_aux(aux, s + 2)?;
    }
    None
}

/// Total size of a raw record's aux block helper for tests.
#[cfg(test)]
fn l_aux(rec: &[u8]) -> usize {
    rec.aux().len()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read_all(text: &[u8], kind: Kind, opts: &[(&str, &str)]) -> Vec<Result<Vec<u8>, ()>> {
        let mut r = Reader::new(text, kind, false);
        for (n, v) in opts {
            r.opts_mut().apply(n, v).unwrap();
        }
        let mut out = Vec::new();
        loop {
            let mut rec = Vec::new();
            match r.read(&mut rec) {
                Ok(true) => out.push(Ok(rec)),
                Ok(false) => break,
                Err(_) => {
                    out.push(Err(()));
                    break;
                }
            }
        }
        out
    }

    fn fq(rec: &[u8], kind: Kind, opts: &Opts) -> String {
        let mut o = Vec::new();
        format_record(opts, kind, rec, &mut o).unwrap();
        String::from_utf8(o).unwrap()
    }

    #[test]
    fn roundtrip_fastq() {
        let recs = read_all(
            b"@r1/1 x\nACGTN\n+\nIIII#\n@r2\nAC\nGT\n+\n!!\n!!\n",
            Kind::Fastq,
            &[],
        );
        assert_eq!(recs.len(), 2);
        let r1 = recs[0].as_ref().unwrap();
        assert_eq!(r1.qname(), b"r1");
        assert_eq!(r1.flag(), 4 | 8 | 1 | 64);
        assert_eq!(l_aux(r1), 0);
        let o = Opts::default();
        assert_eq!(fq(r1, Kind::Fastq, &o), "@r1\nACGTN\n+\nIIII#\n");
        let r2 = recs[1].as_ref().unwrap();
        assert_eq!(fq(r2, Kind::Fastq, &o), "@r2\nACGT\n+\n!!!!\n");
        assert_eq!(fq(r2, Kind::Fasta, &o), ">r2\nACGT\n");
    }

    #[test]
    fn fasta_and_errors() {
        let recs = read_all(b">a desc\nAC\nGT\n>b\n\n>c\nT", Kind::Fasta, &[]);
        assert_eq!(recs.len(), 3);
        assert_eq!(recs[0].as_ref().unwrap().l_seq(), 4);
        assert_eq!(recs[1].as_ref().unwrap().l_seq(), 0);
        assert_eq!(recs[2].as_ref().unwrap().l_seq(), 1);
        assert!(read_all(b"@a\nACG\n+\nII\n", Kind::Fastq, &[])[0].is_err());
        assert!(read_all(b"@a\nACG\n", Kind::Fastq, &[])[0].is_err());
        assert!(read_all(b"\n@a\nA\n+\nI\n", Kind::Fastq, &[])[0].is_err());
    }

    #[test]
    fn casava_and_aux() {
        let recs = read_all(
            b"@r 2:Y:0:ACGT\tXX:i:5\nA\n+\nI\n@s 1:N:0:ACGT\nA\n+\nI\n",
            Kind::Fastq,
            &[("fastq_casava", "1"), ("fastq_aux", "1")],
        );
        let r = recs[0].as_ref().unwrap();
        assert_eq!(r.flag(), 4 | 8 | 1 | 128 | 512);
        let mut o = Opts::default();
        o.apply("fastq_casava", "1").unwrap();
        o.apply("fastq_aux", "1").unwrap();
        assert_eq!(
            fq(r, Kind::Fastq, &o),
            "@r 2:Y:0:ACGT\tBC:Z:ACGT\nA\n+\nI\n"
        );
    }

    #[test]
    fn umi() {
        let recs = read_all(
            b"@a:b:c:d:e:f:g:ACG+TT#1/2\nA\n+\nI\n",
            Kind::Fastq,
            &[("fastq_umi", "1")],
        );
        let r = recs[0].as_ref().unwrap();
        assert_eq!(r.qname(), b"a:b:c:d:e:f:g#1");
        let mut o = Opts::default();
        o.apply("fastq_umi", "1").unwrap();
        assert_eq!(fq(r, Kind::Fasta, &o), ">a:b:c:d:e:f:g:ACG+TT#1\nA\n");
    }

    #[test]
    fn detection() {
        assert_eq!(detect(b"@r1\nACGT\n+\nIIII\n"), Some(Kind::Fastq));
        assert_eq!(detect(b">chr1\nACGT\n"), Some(Kind::Fasta));
        assert_eq!(detect(b"@HD\tVN:1.6\n"), None);
        assert_eq!(detect(b"@r1\nAC=T\n"), None);
        assert_eq!(detect(b"@r1"), Some(Kind::Fastq));
    }

    #[test]
    fn numbers() {
        let mut f = false;
        assert_eq!(str2int(b"-129,", 0, 8, &mut f), (-128, 4));
        assert!(f);
        assert_eq!(strtod(b"1.5e3x", 0), (1500.0, 5));
        assert_eq!(strtod(b"1e", 0), (1.0, 1));
        assert_eq!(strtod(b"x", 0).1, 0);
        assert_eq!(strtod(b"0x1p3", 0), (8.0, 5));
    }
}
