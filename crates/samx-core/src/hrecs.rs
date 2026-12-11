//! htslib 1.25's SAM header records (`header.c`, `sam.c`): which header texts `sam_hdr_read`,
//! `sam_hdr_add_lines` and the first header lookup reject, the text they keep, the references
//! they see, and what they log on the way (`sam_hrecs_error`, `sam_hrecs_update_hashes`,
//! `sam_hdr_build_from_sam_file`, `sam_hdr_sanitise`, `sam_hdr_link_pg`).
//!
//! * SAM files: `sam_hdr_build_from_sam_file` (line by line, [`SamFileHeader`]).
//! * BAM/CRAM header text and added lines: `sam_hrecs_parse_lines` ([`parse_lines`],
//!   [`Hashes`]).
//! * BAM: `sam_hdr_sanitise` ([`sanitise`]).
//!
//! Failures are `Err(())`: htslib's `-1`, already logged.
#![allow(clippy::result_unit_err)]

use std::collections::{HashMap, HashSet};
use std::path::Path;

use noodles::sam::samx_log;

/// Reference names and lengths, in header order.
pub type Refs = Vec<(Vec<u8>, i64)>;

/// One parsed header line (`sam_hrec_type_t`): the two-letter type and its tag strings
/// (`XX:value`; a `@CO` line has one tag, the comment).
#[derive(Clone, Debug)]
pub struct Line {
    pub typ: [u8; 2],
    pub tags: Vec<Vec<u8>>,
}

impl Line {
    /// The value of the first `key` tag (`sam_hrecs_find_key`).
    fn find(&self, key: &[u8; 2]) -> Option<&[u8]> {
        self.tags
            .iter()
            .find(|t| t.len() >= 3 && &t[..2] == key)
            .map(|t| &t[3..])
    }
}

fn at(b: &[u8], i: usize) -> u8 {
    b.get(i).copied().unwrap_or(0)
}

fn log2(a: &[u8], b: &[u8]) {
    let mut l = Vec::with_capacity(a.len() + b.len());
    l.extend_from_slice(a);
    l.extend_from_slice(b);
    samx_log::log(&l);
}

/// `[E::sam_hrecs_error] <msg> at line <lno>: "<line>"`: up to 320 bytes of `line`, cut at its
/// first `\n` (and at a NUL, as `%.*s` stops there).
fn hrecs_error(msg: &str, line: &[u8], lno: usize) {
    let line = &line[..line.len().min(320)];
    let j = line
        .iter()
        .position(|&b| b == b'\n' || b == 0)
        .unwrap_or(line.len());
    let mut l = format!("[E::sam_hrecs_error] {msg} at line {lno}: \"").into_bytes();
    l.extend_from_slice(&line[..j]);
    l.push(b'"');
    samx_log::log(&l);
}

fn contains(hay: &[u8], needle: &[u8]) -> bool {
    memchr::memmem::find(hay, needle).is_some()
}

/// `warn_if_known_stderr`: advice when a line looks like an aligner's log message.
fn warn_if_known_stderr(line: &[u8]) {
    let known = |tool: &str, advice: &str| {
        samx_log::log(
            format!("[W::known_stderr] SAM file corrupted by embedded {tool} error/log message")
                .as_bytes(),
        );
        samx_log::log(format!("[W::known_stderr] {advice}").as_bytes());
    };
    let line = &line[..line.len().min(i32::MAX as usize)];
    if contains(line, b"M::bwa_idx_load_from_disk") {
        known(
            "bwa",
            "Use `bwa mem -o file.sam ...` or `bwa sampe -f file.sam ...` instead of `bwa ... > file.sam`",
        );
    } else if contains(line, b"M::mem_pestat") {
        known(
            "bwa",
            "Use `bwa mem -o file.sam ...` instead of `bwa mem ... > file.sam`",
        );
    } else if contains(line, b"loaded/built the index") {
        known(
            "minimap2",
            "Use `minimap2 -o file.sam ...` instead of `minimap2 ... > file.sam`",
        );
    }
}

/// `sam_hrecs_parse_single_line` on `hdr` (the line, and for header text whatever follows it):
/// the line and the length of its text (excluding the terminating `\n`/NUL), or `Err` when
/// htslib rejects it (logging why, with `lno` as the line number).
fn parse_single_line(hdr: &[u8], lno: usize) -> Result<(Line, usize), ()> {
    if at(hdr, 0) != b'@' {
        hrecs_error("Header line does not start with '@'", hdr, lno);
        return Err(());
    }
    if !at(hdr, 1).is_ascii_alphabetic() || !at(hdr, 2).is_ascii_alphabetic() {
        hrecs_error("Header line does not have a two character key", hdr, lno);
        return Err(());
    }
    let len = hdr.len();
    if len < 3 || at(hdr, 3) == b'\n' {
        return Err(());
    }
    let typ = [hdr[1], hdr[2]];
    let h = &hdr[3..];
    let hl = len - 3;
    let mut tags = Vec::new();
    let used = if typ == *b"CO" {
        if hl == 0 || h[0] != b'\t' {
            hrecs_error("Missing tab", h, lno);
            warn_if_known_stderr(h);
            return Err(());
        }
        let mut j = 1;
        while j < hl && h[j] != 0 && h[j] != b'\n' {
            j += 1;
        }
        tags.push(h[1..j].to_vec());
        j
    } else {
        let mut i = 0;
        loop {
            if i == hl || h[i] != b'\t' {
                hrecs_error("Missing tab", h, lno);
                warn_if_known_stderr(h);
                return Err(());
            }
            i += 1;
            let mut j = i;
            while j < hl && !matches!(h[j], 0 | b'\n' | b'\t') {
                j += 1;
            }
            if j - i < 3 || h[i + 2] != b':' {
                hrecs_error("Malformed key:value pair", h, lno);
                warn_if_known_stderr(h);
                return Err(());
            }
            tags.push(h[i..j].to_vec());
            i = j;
            if !(i < hl && h[i] != 0 && h[i] != b'\n') {
                break;
            }
        }
        i
    };
    Ok((Line { typ, tags }, used + 3))
}

/// C `strtoll(s, NULL, 10)`.
pub fn strtoll(s: &[u8]) -> i64 {
    let mut i = 0;
    while i < s.len() && matches!(s[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let neg = i < s.len() && s[i] == b'-';
    if i < s.len() && (s[i] == b'-' || s[i] == b'+') {
        i += 1;
    }
    let mut v: i128 = 0;
    while i < s.len() && s[i].is_ascii_digit() {
        v = (v * 10 + i128::from(s[i] - b'0')).min(i128::from(i64::MAX) + 1);
        i += 1;
    }
    let v = if neg { -v } else { v };
    v.clamp(i128::from(i64::MIN), i128::from(i64::MAX)) as i64
}

/// The bytes of a C string: up to the first NUL.
fn cstr(b: &[u8]) -> &[u8] {
    &b[..memchr::memchr(0, b).unwrap_or(b.len())]
}

/// Reference ids by name (`SN`, and `AN` alternatives that don't shadow a name), as `bam_name2id`
/// looks them up.
pub type Names = HashMap<Vec<u8>, usize>;

struct Sq {
    name: Vec<u8>,
    len: i64,
    /// An `@SQ` line is attached (htslib's `ty != NULL`); `false` for a stub from the binary
    /// reference list.
    linked: bool,
}

/// The hash tables `sam_hrecs_update_hashes` keeps: references, read groups and programs.
#[derive(Default)]
pub struct Hashes {
    refs: Vec<Sq>,
    ref_hash: Names,
    rg_hash: HashSet<Vec<u8>>,
    /// Each `@PG` with an ID: its (first) ID and its first `PP` value.
    pgs: Vec<(Vec<u8>, Option<Vec<u8>>)>,
    pg_hash: HashMap<Vec<u8>, usize>,
}

impl Hashes {
    /// `sam_hrecs_refs_from_targets_array`: stub references from a binary reference list (BAM),
    /// which the text's `@SQ` lines then attach to.
    pub fn with_targets<'a>(
        targets: impl IntoIterator<Item = (&'a [u8], i64)>,
    ) -> Result<Self, ()> {
        let mut h = Self::default();
        for (name, len) in targets {
            let name = cstr(name);
            if h.ref_hash.contains_key(name) {
                log2(
                    b"[E::sam_hrecs_refs_from_targets_array] Duplicate entry \"",
                    &[name, b"\" in target list"].concat(),
                );
                return Err(());
            }
            h.ref_hash.insert(name.to_vec(), h.refs.len());
            h.refs.push(Sq {
                name: name.to_vec(),
                len,
                linked: false,
            });
        }
        Ok(h)
    }

    fn add_ref_altnames(&mut self, nref: usize, list: Option<&[u8]>) {
        let Some(list) = list else { return };
        for tok in list.split(|&b| b == b',').filter(|t| !t.is_empty()) {
            match self.ref_hash.get(tok) {
                None => {
                    self.ref_hash.insert(tok.to_vec(), nref);
                }
                Some(&v) if v != nref => log2(
                    b"[W::sam_hrecs_add_ref_altnames] Duplicate entry AN:\"",
                    &[tok, b"\" in sam header"].concat(),
                ),
                Some(_) => {}
            }
        }
    }

    /// `sam_hrecs_update_hashes` for one new line: `Err` where htslib fails (`@SQ` without SN or
    /// a positive LN, conflicting LNs, a repeated SN; `@RG` or `@PG` without ID).
    pub fn update(&mut self, l: &Line) -> Result<(), ()> {
        match &l.typ {
            b"SQ" => self.update_sq(l),
            b"RG" => {
                let Some(id) = l.find(b"ID") else {
                    samx_log::log(
                        b"[E::sam_hrecs_update_hashes] Header includes @RG line with no ID: tag",
                    );
                    return Err(());
                };
                let id = cstr(id);
                if self.rg_hash.contains(id) {
                    log2(
                        b"[W::sam_hrecs_update_hashes] Duplicate entry \"",
                        &[id, b"\" in sam header"].concat(),
                    );
                } else {
                    self.rg_hash.insert(id.to_vec());
                }
                Ok(())
            }
            b"PG" => {
                let mut name: Option<&[u8]> = None;
                let mut pp: Option<&[u8]> = None;
                for t in &l.tags {
                    match &t[..2] {
                        b"ID" => match name {
                            None => name = Some(cstr(&t[3..])),
                            Some(first) => log2(
                                b"[W::sam_hrecs_update_hashes] PG line with multiple ID tags. The first encountered was preferred - ID:",
                                first,
                            ),
                        },
                        b"PP" if pp.is_none() => pp = Some(cstr(&t[3..])),
                        _ => {}
                    }
                }
                let name = name.ok_or(())?;
                self.pg_hash.insert(name.to_vec(), self.pgs.len());
                self.pgs.push((name.to_vec(), pp.map(<[u8]>::to_vec)));
                Ok(())
            }
            _ => Ok(()),
        }
    }

    fn update_sq(&mut self, l: &Line) -> Result<(), ()> {
        let mut name: Option<&[u8]> = None;
        let mut len: i64 = -1;
        let mut inv = false;
        let mut alt: Option<&[u8]> = None;
        for t in &l.tags {
            match &t[..2] {
                b"SN" => name = Some(cstr(&t[3..])),
                b"LN" => {
                    let prev = len;
                    len = strtoll(cstr(&t[3..]));
                    if prev != -1 && prev != len {
                        inv = true;
                    }
                }
                b"AN" => alt = Some(cstr(&t[3..])),
                _ => {}
            }
        }
        let Some(name) = name else {
            samx_log::log(b"[E::sam_hrecs_update_hashes] Header includes @SQ line with no SN: tag");
            return Err(());
        };
        if len <= 0 {
            log2(
                b"[E::sam_hrecs_update_hashes] Header includes @SQ line \"",
                &[name, b"\" with invalid or no LN: tag"].concat(),
            );
            return Err(());
        }
        if inv {
            log2(
                b"[E::sam_hrecs_update_hashes] Header includes @SQ line \"",
                &[name, b"\" with multiple LN: tag with different values."].concat(),
            );
            return Err(());
        }
        let mut nref = self.refs.len();
        if let Some(&k) = self.ref_hash.get(name) {
            if !self.refs[k].linked {
                // A stub from the binary list: the line attaches to it (its LN gives way).
                self.refs[k].linked = true;
                self.add_ref_altnames(k, alt);
                return Ok(());
            }
            if self.refs[k].name == name {
                log2(
                    b"[E::sam_hrecs_update_hashes] Duplicate entry \"",
                    &[name, b"\" in sam header"].concat(),
                );
                return Err(());
            }
            log2(
                b"[W::sam_hrecs_update_hashes] Ref name SN:\"",
                &[name, b"\" is a duplicate of an existing AN key"].concat(),
            );
            nref = self.refs.len();
        }
        self.refs.push(Sq {
            name: name.to_vec(),
            len,
            linked: true,
        });
        self.ref_hash.insert(name.to_vec(), nref);
        self.add_ref_altnames(nref, alt);
        Ok(())
    }

    /// The references, in order.
    pub fn refs(&self) -> Refs {
        self.refs.iter().map(|r| (r.name.clone(), r.len)).collect()
    }

    /// The reference name lookup.
    pub fn names(&self) -> &Names {
        &self.ref_hash
    }

    /// Whether a read group of this ID is in the header.
    pub fn has_rg(&self, id: &[u8]) -> bool {
        self.rg_hash.contains(id)
    }

    /// `sam_hdr_remove_line_id(h, "RG", "ID", id)`: the ID leaves the read-group hash.
    pub fn remove_rg(&mut self, id: &[u8]) {
        self.rg_hash.remove(id);
    }

    /// The tables of a header after its first lookup (`sam_hdr_fill_hrecs`): stubs from the
    /// reference list, then the text's lines, logging what htslib logs. `None` where htslib
    /// fails.
    pub fn fill<'a>(
        targets: impl IntoIterator<Item = (&'a [u8], i64)>,
        text: &[u8],
    ) -> Option<Self> {
        let mut h = Self::with_targets(targets).ok()?;
        parse_lines_into(&mut h, text).ok()?;
        Some(h)
    }

    /// `sam_hdr_link_pg`'s warnings (after `@PG` lines changed, e.g. `sam_hdr_add_pg`): a `PP`
    /// naming no program, or its own line.
    pub fn link_pg(&self) {
        for (i, (name, pp)) in self.pgs.iter().enumerate() {
            let Some(pp) = pp else { continue };
            match self.pg_hash.get(pp.as_slice()) {
                None => {
                    let mut l = b"[W::sam_hdr_link_pg] PG line with ID:".to_vec();
                    l.extend_from_slice(name);
                    l.extend_from_slice(b" has a PP link to missing program '");
                    l.extend_from_slice(pp);
                    l.push(b'\'');
                    samx_log::log(&l);
                }
                Some(&j) if j == i => log2(
                    b"[W::sam_hdr_link_pg] PG line with ID:",
                    &[name.as_slice(), b" has a PP link to itself"].concat(),
                ),
                Some(_) => {}
            }
        }
    }
}

/// `sam_hrecs_update_hashes` over every line: the `(SN, LN)` of each `@SQ`, or `Err` where
/// htslib fails (see [`Hashes::update`]).
pub fn update_hashes(lines: &[Line]) -> Result<Refs, ()> {
    hashes(lines).map(|(refs, _)| refs)
}

/// [`update_hashes`] with the name lookup.
pub fn hashes(lines: &[Line]) -> Result<(Refs, Names), ()> {
    let mut h = Hashes::default();
    for l in lines {
        h.update(l)?;
    }
    let refs = h.refs();
    Ok((refs, h.ref_hash))
}

/// `valid_sam_header_type` (SAM files only accept the five standard line types).
fn valid_type(s: &[u8]) -> bool {
    match at(s, 1) {
        b'H' => at(s, 2) == b'D' && at(s, 3) == b'\t',
        b'S' => at(s, 2) == b'Q' && at(s, 3) == b'\t',
        b'R' | b'P' => at(s, 2) == b'G' && at(s, 3) == b'\t',
        b'C' => at(s, 2) == b'O',
        _ => false,
    }
}

/// A SAM file header as `sam_hdr_build_from_sam_file` reads it, one `@` line at a time.
#[derive(Default)]
pub struct SamFileHeader {
    pub text: Vec<u8>,
    lines: Vec<Line>,
    sq_count: usize,
    /// Lines read so far (htslib's `lno`).
    lno: usize,
}

impl SamFileHeader {
    /// Add one header line (it starts with `@`; no line terminator). `Err` = htslib rejects it
    /// (logged).
    pub fn add_line(&mut self, line: &[u8]) -> Result<(), ()> {
        self.lno += 1;
        if line.len() < 3 || !line[1].is_ascii_alphabetic() || !line[2].is_ascii_alphabetic() {
            hrecs_error(
                "Header line does not have a two character key",
                line,
                self.lno,
            );
            return Err(());
        }
        // An untabbed `@CO` is accepted as an empty comment.
        let l: &[u8] = if line == b"@CO" { b"@CO\t" } else { line };
        if !valid_type(l) {
            samx_log::log(
                b"[E::sam_hdr_build_from_sam_file] Invalid header line: must start with @HD/@SQ/@RG/@PG/@CO",
            );
            warn_if_known_stderr(l);
            return Err(());
        }
        let (rec, _) = parse_single_line(l, self.lno)?;
        if rec.typ == *b"SQ" {
            self.sq_count += 1;
        }
        self.lines.push(rec);
        self.text.extend_from_slice(l);
        self.text.push(b'\n');
        Ok(())
    }

    /// The line after the header (the first record) was read too (it counts in `lno`).
    pub fn read_past(&mut self) {
        self.lno += 1;
    }

    pub fn has_sq(&self) -> bool {
        self.sq_count > 0
    }

    /// No `@SQ` lines and a reference file (`fn_aux`, `--reference`): `@SQ` lines come from the
    /// tab-separated lines of that file (htslib opens the name as given, or the part after
    /// `##idx##`; a FASTA has no tabs, so it adds nothing). `Err` when the file can't be read.
    pub fn add_fai(&mut self, fn_aux: &str) -> Result<(), ()> {
        let path = fn_aux.split_once("##idx##").map_or(fn_aux, |(_, i)| i);
        self.add_fai_path(Path::new(path))
    }

    /// [`Self::add_fai`] on the file itself.
    pub fn add_fai_path(&mut self, path: &Path) -> Result<(), ()> {
        let data = crate::io::read_file(path).map_err(|_| ())?;
        let mut rest = &data[..];
        while !rest.is_empty() {
            // `khgetline`: the `\r` of a `\r\n` goes with the `\n`.
            let (mut line, next, had_nl) = match memchr::memchr(b'\n', rest) {
                Some(p) => (&rest[..p], &rest[p + 1..], true),
                None => (rest, &rest[rest.len()..], false),
            };
            rest = next;
            if had_nl && line.last() == Some(&b'\r') {
                line = &line[..line.len() - 1];
            }
            let line = cstr(line);
            let Some(tab) = memchr::memchr(b'\t', line) else {
                continue;
            };
            let ln = strtoll(&line[tab..]);
            let mut sq = b"@SQ\tSN:".to_vec();
            sq.extend_from_slice(&line[..tab]);
            sq.extend_from_slice(format!("\tLN:{ln}\n").as_bytes());
            let (rec, _) = parse_single_line(&sq, self.lno)?;
            self.sq_count += 1;
            self.lines.push(rec);
            self.text.extend_from_slice(&sq);
        }
        Ok(())
    }

    /// The hash checks after all lines: `(text, references)`.
    pub fn finish(self) -> Result<(Vec<u8>, Refs), ()> {
        let refs = update_hashes(&self.lines)?;
        Ok((self.text, refs))
    }

    /// [`SamFileHeader::finish`] with the reference name lookup.
    pub fn finish_with_names(self) -> Result<(Vec<u8>, Refs, Names), ()> {
        let (refs, names) = hashes(&self.lines)?;
        Ok((self.text, refs, names))
    }
}

/// `sam_hdr_build_from_sam_file`'s checks on the header text of a SAM file as read (its `@`
/// lines, each ending in `\n` or `\r\n`), with `@SQ` lines from `fai` when it has none.
/// `Err` (logged) where `sam_hdr_read` fails.
pub fn check_sam_file(text: &[u8], fai: Option<&Path>) -> Result<(), ()> {
    let mut h = SamFileHeader::default();
    let mut rest = text;
    while !rest.is_empty() {
        let (mut line, next) = match memchr::memchr(b'\n', rest) {
            Some(p) => (&rest[..p], &rest[p + 1..]),
            None => (rest, &rest[rest.len()..]),
        };
        rest = next;
        if line.last() == Some(&b'\r') {
            line = &line[..line.len() - 1];
        }
        h.add_line(line)?;
    }
    if !h.has_sq()
        && let Some(fai) = fai
    {
        h.read_past();
        h.add_fai_path(fai)?;
    }
    h.finish().map(|_| ())
}

/// `sam_hrecs_parse_lines` on header text: the lines in htslib's order (the first `@HD` moves
/// to the top), or `Err` (logged) where htslib fails.
pub fn parse_lines(hdr: &[u8]) -> Result<Vec<Line>, ()> {
    parse_lines_into(&mut Hashes::default(), hdr)
}

/// [`parse_lines`] into existing tables (`sam_hdr_add_lines`, or the first lookup in a BAM
/// header after [`Hashes::with_targets`]).
pub fn parse_lines_into(hashes: &mut Hashes, hdr: &[u8]) -> Result<Vec<Line>, ()> {
    let len = hdr.len();
    let mut out: Vec<Line> = Vec::new();
    if len < 3 {
        if len == 0 || hdr[0] == 0 {
            return Ok(out);
        }
        hrecs_error("Header line too short", hdr, 1);
        return Err(());
    }
    let mut i = 0;
    let mut lno = 1;
    while i < len - 3 && hdr[i] != 0 {
        let (line, used) = parse_single_line(&hdr[i..], lno)?;
        i += used + 1;
        lno += 1;
        if line.typ == *b"HD" && out.first().is_some_and(|f| f.typ != *b"HD") {
            out.insert(0, line);
        } else {
            out.push(line);
        }
    }
    for l in &out {
        hashes.update(l)?;
    }
    Ok(out)
}

/// `sam_hrecs_rebuild_text`
pub fn rebuild(lines: &[Line]) -> Vec<u8> {
    let mut t = Vec::new();
    for l in lines {
        t.push(b'@');
        t.extend_from_slice(&l.typ);
        for tag in &l.tags {
            t.push(b'\t');
            t.extend_from_slice(tag);
        }
        t.push(b'\n');
    }
    t
}

/// `sam_hdr_sanitise` on a BAM/CRAM header text: the text as htslib then holds it (`fputs`
/// prints it up to the first NUL). Lines must start with `@`, up to the first NUL. If the last
/// character before that NUL (or the end) is not `\n`, a `\n` replaces the NUL (so text after it
/// becomes visible) or is appended. `Err` when a line does not start with `@`. Logs as htslib.
pub fn sanitise(text: &[u8]) -> Result<Vec<u8>, ()> {
    let mut out = text.to_vec();
    if text.is_empty() {
        return Ok(out);
    }
    let mut last = b'\n';
    let mut lnum = 0u32;
    let mut i = 0;
    while i < text.len() && text[i] != 0 {
        if last == b'\n' {
            lnum = lnum.wrapping_add(1);
            if text[i] != b'@' {
                samx_log::log(
                    format!("[E::sam_hdr_sanitise] Malformed SAM header at line {lnum}").as_bytes(),
                );
                return Err(());
            }
        }
        last = text[i];
        i += 1;
    }
    if text[i..].iter().any(|&b| b != 0) {
        samx_log::log(
            b"[W::sam_hdr_sanitise] Unexpected NUL character in header. Possibly truncated",
        );
    }
    if last != b'\n' {
        samx_log::log(
            b"[W::sam_hdr_sanitise] Missing trailing newline on SAM header. Possibly truncated",
        );
        if i < out.len() {
            out[i] = b'\n';
        } else {
            out.push(b'\n');
        }
    }
    Ok(out)
}

/// The binary header of a BAM file (`bam_hdr_read`).
pub struct BamHeader {
    pub text: Vec<u8>,
    /// Reference names (up to their first NUL) and lengths.
    pub refs: Vec<(Vec<u8>, u32)>,
}

/// Read exactly `n` bytes (growing the buffer as data arrives, so a corrupt length cannot
/// force a huge allocation); `None` on a short read or an error.
fn read_n(read: &mut dyn FnMut(&mut [u8]) -> Result<usize, ()>, n: usize) -> Option<Vec<u8>> {
    let mut v = Vec::new();
    while v.len() < n {
        let have = v.len();
        let step = (n - have).min(1 << 20);
        v.resize(have + step, 0);
        let got = read(&mut v[have..]).ok()?;
        if got < step {
            return None;
        }
    }
    Some(v)
}

/// `bam_hdr_read` over a decompressed stream (`read` behaves like `bgzf_read`). `None` where
/// htslib fails: bad magic, a short read, a negative reference count or a name length <= 0.
pub fn bam_hdr_read(read: &mut dyn FnMut(&mut [u8]) -> Result<usize, ()>) -> Option<BamHeader> {
    let magic = read_n(read, 4)?;
    if magic != b"BAM\x01" {
        return None;
    }
    let l_text = u32::from_le_bytes(read_n(read, 4)?.try_into().ok()?);
    let text = read_n(read, l_text as usize)?;
    let n_targets = i32::from_le_bytes(read_n(read, 4)?.try_into().ok()?);
    if n_targets < 0 {
        return None;
    }
    let mut refs = Vec::new();
    for _ in 0..n_targets {
        let name_len = i32::from_le_bytes(read_n(read, 4)?.try_into().ok()?);
        if name_len <= 0 {
            return None;
        }
        let name = read_n(read, name_len as usize)?;
        let l_ref = u32::from_le_bytes(read_n(read, 4)?.try_into().ok()?);
        refs.push((cstr(&name).to_vec(), l_ref));
    }
    Some(BamHeader { text, refs })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sam(lines: &[&[u8]]) -> Result<usize, ()> {
        let mut h = SamFileHeader::default();
        for l in lines {
            h.add_line(l)?;
        }
        h.finish().map(|(_, r)| r.len())
    }

    fn logged(f: impl FnOnce()) -> String {
        samx_log::capture();
        f();
        String::from_utf8(samx_log::take()).unwrap()
    }

    #[test]
    fn sam_file_rules() {
        assert_eq!(sam(&[b"@HD\tVN:1.6", b"@SQ\tSN:a\tLN:5", b"@CO"]), Ok(1));
        assert!(sam(&[b"@XY\tAB:c"]).is_err());
        assert!(sam(&[b"@HD"]).is_err());
        assert!(sam(&[b"@CObad"]).is_err());
        assert!(sam(&[b"@SQ\tSN:a"]).is_err());
        assert!(sam(&[b"@SQ\tSN:a\tLN:0"]).is_err());
        assert!(sam(&[b"@SQ\tSN:a\tLN:5\tLN:6"]).is_err());
        assert_eq!(sam(&[b"@SQ\tSN:a\tLN:5\tLN:5"]), Ok(1));
        assert!(sam(&[b"@SQ\tSN:a\tLN:5", b"@SQ\tSN:a\tLN:5"]).is_err());
        assert_eq!(sam(&[b"@SQ\tSN:a\tLN:5\tAN:b", b"@SQ\tSN:b\tLN:5"]), Ok(2));
        assert!(sam(&[b"@SQ\tSN:a\tLN:5\t"]).is_err());
        assert!(sam(&[b"@RG\tSM:x"]).is_err());
        assert!(sam(&[b"@PG\tPN:x"]).is_err());
        assert!(sam(&[b"@SQ\tSN:a\tLN:5x"]).is_ok());
    }

    #[test]
    fn messages() {
        let m = logged(|| {
            let _ = check_sam_file(b"@HD\tVN:1.6\n@RG\tID:x\n@RG\tID:x\n", None);
        });
        assert_eq!(
            m,
            "[W::sam_hrecs_update_hashes] Duplicate entry \"x\" in sam header\n"
        );
        let m = logged(|| {
            let _ = check_sam_file(b"@HD\tVN:1.6\n@SQ\tSN:a\tLN\n", None);
        });
        assert_eq!(
            m,
            "[E::sam_hrecs_error] Malformed key:value pair at line 2: \"\tSN:a\tLN\"\n"
        );
        let m = logged(|| {
            let _ = check_sam_file(b"@sq\tSN:a\n", None);
        });
        assert!(m.starts_with("[E::sam_hdr_build_from_sam_file] Invalid header line"));
        let m = logged(|| {
            let _ = parse_lines(b"@SQ\tSN:a\tLN:5\tAN:b\n@SQ\tSN:b\tLN:5\n@SQ\tSN:c\tLN:1\tAN:a\n");
        });
        assert_eq!(
            m,
            "[W::sam_hrecs_update_hashes] Ref name SN:\"b\" is a duplicate of an existing AN key\n\
             [W::sam_hrecs_add_ref_altnames] Duplicate entry AN:\"a\" in sam header\n"
        );
    }

    #[test]
    fn cram_lines_and_rebuild() {
        let l = parse_lines(b"@SQ\tSN:a\tLN:5\n@HD\tVN:1.6\n@CO\thi there\n").unwrap();
        assert_eq!(
            rebuild(&l),
            b"@HD\tVN:1.6\n@SQ\tSN:a\tLN:5\n@CO\thi there\n"
        );
        assert!(parse_lines(b"@CO\n@SQ\tSN:a\tLN:5\n").is_err());
        assert!(parse_lines(b"@XY\tAB:c\n").is_ok());
        assert_eq!(parse_lines(b"").unwrap().len(), 0);
        assert!(parse_lines(b"@H").is_err());
    }

    #[test]
    fn sanitising() {
        assert_eq!(sanitise(b"@HD\tVN:1.6\0\0").unwrap(), b"@HD\tVN:1.6\n\0");
        assert_eq!(sanitise(b"@HD\0@CO\tx\n").unwrap(), b"@HD\n@CO\tx\n");
        assert_eq!(sanitise(b"@HD\n\0junk").unwrap(), b"@HD\n\0junk");
        assert_eq!(sanitise(b"@HD").unwrap(), b"@HD\n");
        assert_eq!(sanitise(b"").unwrap(), b"");
        assert_eq!(sanitise(b"\0\0").unwrap(), b"\0\0");
        assert!(sanitise(b"@HD\n\n").is_err());
        assert!(sanitise(b"x").is_err());
    }

    #[test]
    fn strtoll_like_c() {
        assert_eq!(strtoll(b" +12x"), 12);
        assert_eq!(strtoll(b"-3"), -3);
        assert_eq!(strtoll(b"abc"), 0);
        assert_eq!(strtoll(b"99999999999999999999"), i64::MAX);
    }
}
