//! SAM header kept as **raw text** plus a parsed copy.
//!
//! samtools (htslib) passes header text through unchanged apart from explicit edits (e.g. adding
//! `@PG`), keeping tag order and unknown tags. noodles' `sam::Header` re-serialises in its own order
//! (`ID` first), so samx writes `text` and uses `parsed` only for record encoding/decoding.

use std::io;

use noodles::sam;

/// A header as raw SAM text (`@`-lines, each ending in `\n`) and its parsed form.
///
/// A BAM header has two text forms in htslib. `bam_hdr_read` keeps the `l_text` bytes as they
/// are (NUL padding included) and writes them back unchanged while nothing parses them
/// (`h->hrecs` is NULL). The first edit parses them (`sam_hdr_fill_hrecs`): parsing stops at
/// the padding, the binary reference list wins (an `@SQ` line's `LN` is corrected to the binary
/// length, and a binary reference without an `@SQ` line gets one), and from then on the text is
/// rebuilt from the parsed lines. `text` is the parsed form; `bam_text` the untouched bytes,
/// written until the first edit.
#[derive(Clone, Debug)]
pub struct Header {
    text: Vec<u8>,
    parsed: sam::Header,
    /// htslib `hrecs->ID_cnt`: suffix counter for `@PG` ID collisions, starts at 1.
    pg_id_counter: u32,
    /// The BAM header text exactly as read (`l_text` bytes), while the header is unedited.
    bam_text: Option<Vec<u8>>,
    /// A BAM header whose text htslib has not parsed yet: the first lookup or edit does
    /// (`sam_hdr_fill_hrecs`), logging what it logs ([`Self::fill`]).
    unparsed: bool,
}

fn parse(text: &[u8]) -> io::Result<sam::Header> {
    let mut parser = sam::header::Parser::default();
    for line in text.split(|&b| b == b'\n') {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if line.is_empty() {
            continue;
        }
        // htslib accepts header lines noodles rejects (e.g. a bare `@CO`). The raw text is what
        // samx writes, so a line noodles can't parse is only left out of the parsed copy.
        let _ = parser.parse_partial(line);
    }
    let mut header = parser.finish();
    // Reference ids must follow the `@SQ` lines even when noodles rejects one (e.g. an empty
    // `DS:`), or every later id shifts. htslib only needs SN and LN, so rebuild from those.
    let lenient = lenient_refs(text);
    let names_match = lenient.len() == header.reference_sequences().len()
        && lenient
            .iter()
            .zip(header.reference_sequences().keys())
            .all(|((n, _), k)| n.as_slice() == k.as_slice());
    if !names_match {
        *header.reference_sequences_mut() = lenient
            .into_iter()
            .map(|(n, len)| {
                (
                    n.into(),
                    sam::header::record::value::Map::<
                        sam::header::record::value::map::ReferenceSequence,
                    >::new(len),
                )
            })
            .collect();
    }
    Ok(header)
}

/// `(SN, LN)` of every `@SQ` line with a name and a positive length, in order.
fn lenient_refs(text: &[u8]) -> Vec<(Vec<u8>, std::num::NonZero<usize>)> {
    lines(text)
        .filter(|l| l.starts_with(b"@SQ\t"))
        .filter_map(|l| {
            let l = l.strip_suffix(b"\r").unwrap_or(l);
            let name = line_tag(l, b"SN")?;
            let len = std::str::from_utf8(line_tag(l, b"LN")?)
                .ok()?
                .parse::<usize>()
                .ok()?;
            Some((name.to_vec(), std::num::NonZero::new(len)?))
        })
        .collect()
}

/// `text` with each `@SQ` `LN` that differs from `refs` (by name) set to the length in `refs`,
/// in place (htslib `sam_hrecs_update`). Unchanged when every length agrees.
fn sync_ln(text: Vec<u8>, refs: &sam::header::ReferenceSequences) -> Vec<u8> {
    let differs = |l: &[u8]| -> Option<usize> {
        let len = usize::from(refs.get(line_tag(l, b"SN")?)?.length());
        let ln = line_tag(l, b"LN")?;
        // htslib compares the `strtoll(.., 10)` value (leading digits).
        let digits = ln.iter().take_while(|b| b.is_ascii_digit());
        let v = digits.fold(0u64, |v, &b| {
            v.saturating_mul(10).saturating_add(u64::from(b - b'0'))
        });
        (v != len as u64).then_some(len)
    };
    if refs.is_empty() || !lines(&text).any(|l| l.starts_with(b"@SQ\t") && differs(l).is_some()) {
        return text;
    }
    let mut out = Vec::with_capacity(text.len() + 16);
    for l in text.split_inclusive(|&b| b == b'\n') {
        let body = l.strip_suffix(b"\n").unwrap_or(l);
        match differs(body).filter(|_| body.starts_with(b"@SQ\t")) {
            Some(len) => {
                for (i, f) in body.split(|&b| b == b'\t').enumerate() {
                    if i > 0 {
                        out.push(b'\t');
                    }
                    if i > 0 && f.starts_with(b"LN:") {
                        out.extend_from_slice(format!("LN:{len}").as_bytes());
                    } else {
                        out.extend_from_slice(f);
                    }
                }
                out.extend_from_slice(&l[body.len()..]);
            }
            None => out.extend_from_slice(l),
        }
    }
    out
}

/// The BAM header text as `sam_hdr_fill_hrecs` leaves it, given the binary references `refs`
/// (`sam_hrecs_refs_from_targets_array`, `sam_hrecs_update_hashes`, `add_stub_ref_sq_lines`):
/// the first `@SQ` line naming a binary reference gets that reference's length as its `LN`
/// (in place) when the two differ, and each binary reference no `@SQ` line names gets
/// `@SQ\tSN:<name>\tLN:<len>`, in reference order, after the last `@SQ` line (or at the end).
fn with_binary_refs(text: &[u8], refs: &sam::header::ReferenceSequences) -> Vec<u8> {
    let index: std::collections::HashMap<&[u8], usize> = refs
        .keys()
        .enumerate()
        .map(|(i, n)| (n.as_slice(), i))
        .collect();
    let lens: Vec<usize> = refs.values().map(|m| usize::from(m.length())).collect();
    let mut linked = vec![false; refs.len()];
    let mut out = Vec::with_capacity(text.len() + 32 * refs.len());
    let mut after_sq = None;
    for line in text.split_inclusive(|&b| b == b'\n') {
        let l = line.strip_suffix(b"\n").unwrap_or(line);
        if !l.starts_with(b"@SQ\t") {
            out.extend_from_slice(line);
            continue;
        }
        let target = line_tag(l, b"SN").and_then(|n| index.get(n).copied());
        match target {
            Some(i) if !linked[i] => {
                linked[i] = true;
                out.extend_from_slice(&fix_ln(l, lens[i]));
                if line.ends_with(b"\n") {
                    out.push(b'\n');
                }
            }
            _ => out.extend_from_slice(line),
        }
        after_sq = Some(out.len());
    }
    if linked.iter().all(|&l| l) {
        return out;
    }
    if !out.is_empty() && !out.ends_with(b"\n") {
        let sq_last = after_sq == Some(out.len());
        out.push(b'\n');
        if sq_last {
            after_sq = Some(out.len());
        }
    }
    let mut stubs = Vec::new();
    for ((name, _), (&done, len)) in refs.iter().zip(linked.iter().zip(&lens)) {
        if !done {
            stubs.extend_from_slice(b"@SQ\tSN:");
            stubs.extend_from_slice(name);
            stubs.extend_from_slice(format!("\tLN:{len}\n").as_bytes());
        }
    }
    let at = after_sq.unwrap_or(out.len());
    out.splice(at..at, stubs);
    out
}

/// `sam_hrecs_update(..., "LN", len)` when the line's first `LN` (read like `strtoll`) differs
/// from `len`: that tag's value replaced, the rest of the line unchanged.
fn fix_ln(line: &[u8], len: usize) -> std::borrow::Cow<'_, [u8]> {
    let mut start = 0;
    for f in line.split(|&b| b == b'\t') {
        if start > 0 && f.len() >= 3 && f.starts_with(b"LN:") {
            if strtoll(&f[3..]) == Some(len as i64) {
                break;
            }
            let mut out = line[..start + 3].to_vec();
            out.extend_from_slice(len.to_string().as_bytes());
            out.extend_from_slice(&line[start + f.len()..]);
            return std::borrow::Cow::Owned(out);
        }
        start += f.len() + 1;
    }
    std::borrow::Cow::Borrowed(line)
}

/// `strtoll(s, NULL, 10)` (leading white space, a sign, digits; `None` when it overflows).
fn strtoll(s: &[u8]) -> Option<i64> {
    let s = s.trim_ascii_start();
    let (neg, digits) = match s.first() {
        Some(b'-') => (true, &s[1..]),
        Some(b'+') => (false, &s[1..]),
        _ => (false, s),
    };
    let mut v: i64 = 0;
    for &d in digits.iter().take_while(|d| d.is_ascii_digit()) {
        v = v.checked_mul(10)?.checked_add(i64::from(d - b'0'))?;
    }
    Some(if neg { -v } else { v })
}

/// Iterate `(type, line)` for each header line; `line` excludes the trailing `\n`.
fn lines(text: &[u8]) -> impl Iterator<Item = &[u8]> {
    text.split_inclusive(|&b| b == b'\n')
        .map(|l| l.strip_suffix(b"\n").unwrap_or(l))
}

/// Value of tag `tag` (e.g. `b"ID"`) in a tab-separated header line.
pub fn line_tag<'a>(line: &'a [u8], tag: &[u8; 2]) -> Option<&'a [u8]> {
    line.split(|&b| b == b'\t')
        .skip(1)
        .find(|f| f.len() >= 3 && &f[..2] == tag && f[2] == b':')
        .map(|f| &f[3..])
}

/// `sam_hdr_link_pg`'s warnings, as `sam_hdr_add_pg` links the `@PG` lines `(ID, PP)` before
/// adding its own: a `PP` naming no program (htslib's ID hash: the last line of an ID wins), or
/// its own line.
fn link_pg_warnings(pgs: &[(Vec<u8>, Option<Vec<u8>>)]) {
    let ids: std::collections::HashMap<&[u8], usize> = pgs
        .iter()
        .enumerate()
        .map(|(i, (id, _))| (id.as_slice(), i))
        .collect();
    for (i, (id, pp)) in pgs.iter().enumerate() {
        let Some(pp) = pp else { continue };
        let tail: Vec<u8> = match ids.get(pp.as_slice()) {
            None => [b" has a PP link to missing program '", pp.as_slice(), b"'"].concat(),
            Some(&j) if j == i => b" has a PP link to itself".to_vec(),
            Some(_) => continue,
        };
        let mut l = b"[W::sam_hdr_link_pg] PG line with ID:".to_vec();
        l.extend_from_slice(id);
        l.extend_from_slice(&tail);
        sam::samx_log::log(&l);
    }
}

impl Header {
    /// Build from raw header text. Trailing NUL padding (allowed in BAM `l_text`) is dropped,
    /// and CRLF line ends become LF (htslib reads SAM lines without the `\r`).
    pub fn from_text(mut text: Vec<u8>) -> io::Result<Self> {
        while text.last() == Some(&0) {
            text.pop();
        }
        if text.contains(&b'\r') {
            let mut out = Vec::with_capacity(text.len());
            let mut it = text.iter().peekable();
            while let Some(&b) = it.next() {
                if b == b'\r' && it.peek() == Some(&&b'\n') {
                    continue;
                }
                out.push(b);
            }
            text = out;
        }
        // htslib stores a bare `@CO` line as an empty comment and writes it back as `@CO\t`.
        if text.starts_with(b"@CO\n") || text.windows(5).any(|w| w == b"\n@CO\n") {
            let mut out = Vec::with_capacity(text.len() + 8);
            for line in text.split_inclusive(|&b| b == b'\n') {
                if line == b"@CO\n" || line == b"@CO" {
                    out.extend_from_slice(b"@CO\t");
                    out.extend_from_slice(&line[3..]);
                } else {
                    out.extend_from_slice(line);
                }
            }
            text = out;
        }
        let parsed = parse(&text)?;
        Ok(Self {
            text,
            parsed,
            pg_id_counter: 1,
            bam_text: None,
            unparsed: false,
        })
    }

    /// Build from a BAM header: the `l_text` bytes as read plus the binary reference list. The
    /// binary list is the one records use, whatever the text says (with no binary references,
    /// the text's `@SQ` lines are). [`Self::text`] is the text as htslib parses it (see
    /// [`Header`]); the bytes as read are written until the first edit.
    pub fn from_text_and_refs(
        text: Vec<u8>,
        refs: sam::header::ReferenceSequences,
    ) -> io::Result<Self> {
        let raw = text.clone();
        let mut h = Self::from_text(text)?;
        if !refs.is_empty() {
            h.text = with_binary_refs(&h.text, &refs);
            *h.parsed.reference_sequences_mut() = refs;
        }
        h.bam_text = Some(raw);
        Ok(h)
    }

    /// [`Self::from_text_and_refs`] for a BAM file's header (`bam_hdr_read`), whose text htslib
    /// parses at the first lookup ([`Self::fill`]).
    pub fn from_bam(text: Vec<u8>, refs: sam::header::ReferenceSequences) -> io::Result<Self> {
        let mut h = Self::from_text_and_refs(text, refs)?;
        h.unparsed = true;
        Ok(h)
    }

    /// `sam_hdr_fill_hrecs` on a BAM header not parsed yet: the messages htslib logs while
    /// parsing its text (`sam_hrecs_update_hashes` and friends). Edits and lookups do this.
    pub fn fill(&mut self) {
        if !std::mem::take(&mut self.unparsed) {
            return;
        }
        let targets: Vec<(Vec<u8>, i64)> = self
            .parsed
            .reference_sequences()
            .iter()
            .map(|(n, r)| (n.to_vec(), usize::from(r.length()) as i64))
            .collect();
        let text = self.bam_text.as_deref().unwrap_or(&self.text);
        let _ = crate::hrecs::Hashes::fill(targets.iter().map(|(n, l)| (n.as_slice(), *l)), text);
    }

    /// The text `sam_hdr_write` writes to SAM: the BAM text as read while the header is unedited
    /// (NUL padding included), followed by an `@SQ` line per binary reference when that text has
    /// none (`no_sq`); otherwise the parsed text.
    pub fn sam_text(&self) -> std::borrow::Cow<'_, [u8]> {
        let Some(raw) = &self.bam_text else {
            return std::borrow::Cow::Borrowed(&self.text);
        };
        // `strstr(text, "@SQ\t")` at the start of a line: a C string, so the search ends at
        // the first NUL.
        let c_str = &raw[..memchr::memchr(0, raw).unwrap_or(raw.len())];
        let has_sq =
            c_str.starts_with(b"@SQ\t") || memchr::memmem::find(c_str, b"\n@SQ\t").is_some();
        if has_sq {
            return std::borrow::Cow::Borrowed(raw);
        }
        let mut out = raw.clone();
        for (name, map) in self.parsed.reference_sequences() {
            out.extend_from_slice(b"@SQ\tSN:");
            out.extend_from_slice(name);
            out.extend_from_slice(format!("\tLN:{}\n", usize::from(map.length())).as_bytes());
        }
        std::borrow::Cow::Owned(out)
    }

    /// A header that has only a parsed form (e.g. synthesised): text is noodles' serialisation.
    pub fn from_parsed(parsed: sam::Header) -> io::Result<Self> {
        let mut w = sam::io::Writer::new(Vec::new());
        w.write_header(&parsed)?;
        Ok(Self {
            text: w.into_inner(),
            parsed,
            pg_id_counter: 1,
            bam_text: None,
            unparsed: false,
        })
    }

    pub fn text(&self) -> &[u8] {
        &self.text
    }

    pub fn parsed(&self) -> &sam::Header {
        &self.parsed
    }

    /// Replace the text (after an edit) and re-parse.
    pub fn set_text(&mut self, text: Vec<u8>) -> io::Result<()> {
        self.fill();
        let refs = self.parsed.reference_sequences().clone();
        // An edit makes htslib build its header records from the reference list first
        // (`sam_hrecs_refs_from_targets_array`): an `@SQ` whose `LN` differs from the list
        // (a CRAM length `-T` corrected, a BAM's binary list) gets the list's length.
        let text = sync_ln(text, &refs);
        let parsed = parse(&text)?;
        self.text = text;
        self.parsed = parsed;
        self.bam_text = None;
        // Text edits (`@PG`, `@RG`, `UR` removal) never change the reference list; keep the one
        // established at read time (it may come from BAM binary refs or a `-t` list).
        if !refs.is_empty() {
            *self.parsed.reference_sequences_mut() = refs;
        }
        Ok(())
    }

    /// htslib `sam_hdr_fill_hrecs`, run by the first lookup in a header (e.g.
    /// `sam_hdr_find_tag_hd`): the records are built from the reference list first, so an `@SQ`
    /// whose `LN` differs from the list gets the list's length, as on an edit ([`Self::set_text`]).
    /// No re-parse when every length agrees.
    pub fn sync_ln(&mut self) -> io::Result<()> {
        self.fill();
        let text = sync_ln(self.text.clone(), self.parsed.reference_sequences());
        if text != self.text {
            return self.set_text(text);
        }
        // A BAM/CRAM header still written as read ([`Self::from_text_and_refs`] already put the
        // list's lengths and stub `@SQ` lines into the parsed text): when it needed either,
        // htslib's records are now dirty, so `sam_hdr_write` writes the rebuilt text.
        if let Some(raw) = &self.bam_text
            && with_binary_refs(raw, self.parsed.reference_sequences()) != *raw
        {
            self.bam_text = None;
        }
        Ok(())
    }

    /// Keep only lines for which `keep(line)` is true (`line` without `\n`).
    pub fn retain_lines<F: FnMut(&[u8]) -> bool>(&mut self, mut keep: F) -> io::Result<()> {
        let mut out = Vec::with_capacity(self.text.len());
        for l in lines(&self.text) {
            if keep(l) {
                out.extend_from_slice(l);
                out.push(b'\n');
            }
        }
        self.set_text(out)
    }

    /// Rewrite lines: `f` returns `None` to keep a line unchanged or `Some(new)` (without `\n`).
    pub fn map_lines<F: FnMut(&[u8]) -> Option<Vec<u8>>>(&mut self, mut f: F) -> io::Result<()> {
        let mut out = Vec::with_capacity(self.text.len());
        for l in lines(&self.text) {
            match f(l) {
                Some(new) => out.extend_from_slice(&new),
                None => out.extend_from_slice(l),
            }
            out.push(b'\n');
        }
        self.set_text(out)
    }

    /// Insert `line` (without `\n`) the way htslib adds a record of a type: directly after the
    /// last existing line of the same type (`@XX`), or at the end if there is none.
    pub fn add_line(&mut self, line: &[u8]) -> io::Result<()> {
        let mut block = line.to_vec();
        block.push(b'\n');
        self.insert_block(&line[..3.min(line.len())], block)
    }

    /// Insert `block` (whole lines, each ending in `\n`) after the last `kind` line, or at the end.
    fn insert_block(&mut self, kind: &[u8], block: Vec<u8>) -> io::Result<()> {
        let mut insert_at = None;
        let mut offset = 0;
        for l in self.text.split_inclusive(|&b| b == b'\n') {
            offset += l.len();
            if l.starts_with(kind) && l.get(3) == Some(&b'\t') {
                insert_at = Some(offset);
            }
        }
        let mut text = self.text.clone();
        if !text.is_empty() && !text.ends_with(b"\n") {
            text.push(b'\n');
        }
        let at = insert_at.unwrap_or(text.len());
        text.splice(at..at, block);
        self.set_text(text)
    }

    /// htslib `sam_hdr_pg_id`: `name` if unused, else `name.N` with a per-header counter.
    fn pg_id(&mut self, name: &str, ids: &[Vec<u8>]) -> String {
        if !ids.iter().any(|i| i == name.as_bytes()) {
            return name.to_string();
        }
        loop {
            let id = format!("{name}.{}", self.pg_id_counter);
            self.pg_id_counter += 1;
            if !ids.iter().any(|i| i == id.as_bytes()) {
                return id;
            }
        }
    }

    /// Add samx `@PG` lines like htslib `sam_hdr_add_pg` / samtools `samtools_add_pg_line`.
    /// Chain ends follow `sam_hdr_link_pg`: an `@PG` with a valid `PP` link that no other line
    /// points at. Lines with no (valid) `PP` are not ends, unless no line qualifies, in which case
    /// the last unreferenced `@PG` is the only end. One new line per end, in header order, all
    /// placed after the last `@PG` (or at the end). Tag order: ID, PN, PP, VN, CL.
    pub fn add_pg(&mut self, command_line: &str) -> io::Result<()> {
        self.fill();
        let pgs: Vec<(Vec<u8>, Option<Vec<u8>>)> = lines(&self.text)
            .filter(|l| l.starts_with(b"@PG\t"))
            .filter_map(|l| {
                line_tag(l, b"ID").map(|id| (id.to_vec(), line_tag(l, b"PP").map(<[u8]>::to_vec)))
            })
            .collect();
        link_pg_warnings(&pgs);
        let index: std::collections::HashMap<&[u8], usize> = pgs
            .iter()
            .enumerate()
            .rev() // first occurrence wins
            .map(|(i, (id, _))| (id.as_slice(), i))
            .collect();
        let mut is_end = vec![true; pgs.len()];
        let mut linked = vec![false; pgs.len()];
        for (i, (_, pp)) in pgs.iter().enumerate() {
            let Some(&j) = pp.as_deref().and_then(|pp| index.get(pp)) else {
                continue;
            };
            if j != i {
                is_end[j] = false;
                linked[i] = true;
            }
        }
        let mut ends: Vec<usize> = (0..pgs.len()).filter(|&i| is_end[i] && linked[i]).collect();
        if ends.is_empty() {
            ends.extend((0..pgs.len()).rev().find(|&i| is_end[i]));
        }

        let cl = command_line.replace('\t', " ");
        let mut ids: Vec<Vec<u8>> = pgs.iter().map(|(id, _)| id.clone()).collect();
        let mut block = Vec::new();
        let mut add = |this: &mut Self, pp: Option<&[u8]>| {
            let id = this.pg_id("samx", &ids);
            ids.push(id.clone().into_bytes());
            block.extend_from_slice(format!("@PG\tID:{id}\tPN:samx").as_bytes());
            if let Some(pp) = pp {
                block.extend_from_slice(b"\tPP:");
                block.extend_from_slice(pp);
            }
            block.extend_from_slice(format!("\tVN:{}\tCL:{cl}\n", crate::VERSION).as_bytes());
        };
        if ends.is_empty() {
            add(self, None);
        } else {
            for &e in &ends {
                add(self, Some(&pgs[e].0));
            }
        }
        self.insert_block(b"@PG", block)
    }

    /// Serialise as a BAM header block (magic, l_text, text, n_ref, refs) into `out`. The text
    /// is the BAM text as read while the header is unedited (`bam_hdr_write`).
    pub fn to_bam_bytes(&self) -> Vec<u8> {
        let text = self.bam_text.as_deref().unwrap_or(&self.text);
        let mut out = Vec::with_capacity(text.len() + 64);
        out.extend_from_slice(b"BAM\x01");
        out.extend_from_slice(&(text.len() as u32).to_le_bytes());
        out.extend_from_slice(text);
        let refs = self.parsed.reference_sequences();
        out.extend_from_slice(&(refs.len() as u32).to_le_bytes());
        for (name, map) in refs {
            out.extend_from_slice(&((name.len() + 1) as u32).to_le_bytes());
            out.extend_from_slice(name);
            out.push(0);
            out.extend_from_slice(&(usize::from(map.length()) as u32).to_le_bytes());
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn h(t: &str) -> Header {
        Header::from_text(t.as_bytes().to_vec()).unwrap()
    }

    fn text(h: &Header) -> String {
        String::from_utf8(h.text().to_vec())
            .unwrap()
            .replace(crate::VERSION, "0.0.1")
    }

    #[test]
    fn keeps_tag_order() {
        let x = h("@HD\tVN:1.6\n@RG\tPU:x\tID:a\n");
        assert_eq!(text(&x), "@HD\tVN:1.6\n@RG\tPU:x\tID:a\n");
    }

    #[test]
    fn pg_without_existing_goes_last() {
        let mut x = h("@HD\tVN:1.6\n@CO\thi\n");
        x.add_pg("samx view -h").unwrap();
        assert!(text(&x).ends_with("@CO\thi\n@PG\tID:samx\tPN:samx\tVN:0.0.1\tCL:samx view -h\n"));
    }

    #[test]
    fn pg_chains_after_last_pg_and_handles_collisions() {
        let mut x = h("@PG\tID:samx\tPN:samx\n@PG\tID:bwa\tPN:bwa\n@CO\tc\n");
        x.add_pg("samx view").unwrap();
        let t = text(&x);
        // Only unlinked lines: htslib picks the last one (bwa) as the single end. ID collides.
        assert_eq!(
            t,
            "@PG\tID:samx\tPN:samx\n@PG\tID:bwa\tPN:bwa\n\
             @PG\tID:samx.1\tPN:samx\tPP:bwa\tVN:0.0.1\tCL:samx view\n@CO\tc\n"
        );
    }

    #[test]
    fn pg_two_linked_chains_get_one_line_each() {
        let mut x = h("@PG\tID:a\tPN:a\n@PG\tID:b\tPN:b\tPP:a\n@PG\tID:c\tPN:c\n\
                       @PG\tID:d\tPN:d\tPP:c\n@PG\tID:e\tPN:e\n");
        x.add_pg("samx").unwrap();
        // b and d are linked ends; e is unlinked and ignored.
        assert!(text(&x).ends_with(
            "@PG\tID:e\tPN:e\n@PG\tID:samx\tPN:samx\tPP:b\tVN:0.0.1\tCL:samx\n\
             @PG\tID:samx.1\tPN:samx\tPP:d\tVN:0.0.1\tCL:samx\n"
        ));
    }

    #[test]
    fn pg_follows_chain_end_only() {
        let mut x = h("@PG\tID:a\tPN:a\n@PG\tID:b\tPN:b\tPP:a\n");
        x.add_pg("samx").unwrap();
        assert!(text(&x).ends_with("@PG\tID:samx\tPN:samx\tPP:b\tVN:0.0.1\tCL:samx\n"));
    }
}
