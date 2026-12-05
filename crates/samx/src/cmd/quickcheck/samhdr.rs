//! htslib 1.25's SAM header checks (header.c, sam.c): which header texts `sam_hdr_read` /
//! `cram_dopen` reject, the text they keep, and how many references (`sam_hdr_nref`) they see.
//!
//! * SAM files: `sam_hdr_build_from_sam_file` (line by line, [`SamFileHeader`]).
//! * CRAM: `sam_hdr_add_lines` on the header block text, then `sam_hdr_dup`, which rebuilds the
//!   text from the parsed lines ([`parse_lines`]).
//! * BAM: only `sam_hdr_sanitise` ([`sanitise`]); the binary reference list counts.

use std::collections::HashMap;

/// Reference names and lengths, in header order.
pub type Refs = Vec<(Vec<u8>, i64)>;

/// One parsed header line (`sam_hrec_type_t`): the two-letter type and its tag strings
/// (`XX:value`; a `@CO` line has one tag, the comment).
#[derive(Clone, Debug)]
pub struct Line {
    pub typ: [u8; 2],
    pub tags: Vec<Vec<u8>>,
}

fn at(b: &[u8], i: usize) -> u8 {
    b.get(i).copied().unwrap_or(0)
}

/// `sam_hrecs_parse_single_line`: the line and the length of its text (excluding the
/// terminating `\n`/NUL), or `None` when htslib rejects it.
fn parse_single_line(hdr: &[u8]) -> Option<(Line, usize)> {
    if at(hdr, 0) != b'@' || !at(hdr, 1).is_ascii_alphabetic() || !at(hdr, 2).is_ascii_alphabetic()
    {
        return None;
    }
    let len = hdr.len();
    if len < 3 || at(hdr, 3) == b'\n' {
        return None;
    }
    let typ = [hdr[1], hdr[2]];
    let h = &hdr[3..];
    let hl = len - 3;
    let mut tags = Vec::new();
    let used = if typ == *b"CO" {
        if hl == 0 || h[0] != b'\t' {
            return None;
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
                return None;
            }
            i += 1;
            let mut j = i;
            while j < hl && !matches!(h[j], 0 | b'\n' | b'\t') {
                j += 1;
            }
            if j - i < 3 || h[i + 2] != b':' {
                return None;
            }
            tags.push(h[i..j].to_vec());
            i = j;
            if !(i < hl && h[i] != 0 && h[i] != b'\n') {
                break;
            }
        }
        i
    };
    Some((Line { typ, tags }, used + 3))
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

/// `sam_hrecs_update_hashes` over every line: the `(SN, LN)` of each `@SQ`, or `Err` where
/// htslib fails (`@SQ` without SN or a positive LN, conflicting LNs, a repeated SN; `@RG` or
/// `@PG` without ID).
pub fn update_hashes(lines: &[Line]) -> Result<Refs, ()> {
    hashes(lines).map(|(refs, _)| refs)
}

/// Reference ids by name (`SN`, and `AN` alternatives that don't shadow a name), as `bam_name2id`
/// looks them up.
pub type Names = HashMap<Vec<u8>, usize>;

/// [`update_hashes`] with the name lookup.
pub fn hashes(lines: &[Line]) -> Result<(Refs, Names), ()> {
    let mut refs: Vec<(Vec<u8>, i64)> = Vec::new();
    let mut hash: HashMap<Vec<u8>, usize> = HashMap::new();
    for l in lines {
        match &l.typ {
            b"SQ" => {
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
                    return Err(());
                };
                if len <= 0 || inv {
                    return Err(());
                }
                if let Some(&k) = hash.get(name)
                    && refs[k].0 == name
                {
                    return Err(());
                }
                let idx = refs.len();
                refs.push((name.to_vec(), len));
                hash.insert(name.to_vec(), idx);
                if let Some(alt) = alt {
                    for tok in alt.split(|&b| b == b',').filter(|t| !t.is_empty()) {
                        hash.entry(tok.to_vec()).or_insert(idx);
                    }
                }
            }
            b"RG" | b"PG" if !l.tags.iter().any(|t| &t[..2] == b"ID") => return Err(()),
            _ => {}
        }
    }
    Ok((refs, hash))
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
}

impl SamFileHeader {
    /// Add one header line (it starts with `@`; no line terminator). `Err` = htslib rejects it.
    pub fn add_line(&mut self, line: &[u8]) -> Result<(), ()> {
        if line.len() < 3 || !line[1].is_ascii_alphabetic() || !line[2].is_ascii_alphabetic() {
            return Err(());
        }
        // An untabbed `@CO` is accepted as an empty comment.
        let l: &[u8] = if line == b"@CO" { b"@CO\t" } else { line };
        if !valid_type(l) {
            return Err(());
        }
        let (rec, _) = parse_single_line(l).ok_or(())?;
        if rec.typ == *b"SQ" {
            self.sq_count += 1;
        }
        self.lines.push(rec);
        self.text.extend_from_slice(l);
        self.text.push(b'\n');
        Ok(())
    }

    pub fn has_sq(&self) -> bool {
        self.sq_count > 0
    }

    /// No `@SQ` lines and a reference file (`fn_aux`, `--reference`): `@SQ` lines come from the
    /// tab-separated lines of that file (htslib opens the name as given, or the part after
    /// `##idx##`; a FASTA has no tabs, so it adds nothing). `Err` when the file can't be read.
    pub fn add_fai(&mut self, fn_aux: &str) -> Result<(), ()> {
        let path = fn_aux.split_once("##idx##").map_or(fn_aux, |(_, i)| i);
        let data = std::fs::read(path).map_err(|_| ())?;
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
            sq.extend_from_slice(format!("\tLN:{ln}").as_bytes());
            let (rec, _) = parse_single_line(&sq).ok_or(())?;
            self.sq_count += 1;
            self.lines.push(rec);
            self.text.extend_from_slice(&sq);
            self.text.push(b'\n');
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

/// `sam_hrecs_parse_lines` on a CRAM header text: the lines in htslib's order (the first
/// `@HD` moves to the top), or `Err` where `cram_dopen` fails.
pub fn parse_lines(hdr: &[u8]) -> Result<Vec<Line>, ()> {
    let len = hdr.len();
    let mut out: Vec<Line> = Vec::new();
    if len < 3 {
        return if len == 0 || hdr[0] == 0 {
            Ok(out)
        } else {
            Err(())
        };
    }
    let mut i = 0;
    while i < len - 3 && hdr[i] != 0 {
        let (line, used) = parse_single_line(&hdr[i..]).ok_or(())?;
        i += used + 1;
        if line.typ == *b"HD" && out.first().is_some_and(|f| f.typ != *b"HD") {
            out.insert(0, line);
        } else {
            out.push(line);
        }
    }
    update_hashes(&out)?;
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
/// becomes visible) or is appended. `Err` when a line does not start with `@`.
pub fn sanitise(text: &[u8]) -> Result<Vec<u8>, ()> {
    let mut out = text.to_vec();
    if text.is_empty() {
        return Ok(out);
    }
    let mut last = b'\n';
    let mut i = 0;
    while i < text.len() && text[i] != 0 {
        if last == b'\n' && text[i] != b'@' {
            return Err(());
        }
        last = text[i];
        i += 1;
    }
    if last != b'\n' {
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
