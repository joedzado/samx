//! SAM header kept as **raw text** plus a parsed copy.
//!
//! samtools (htslib) passes header text through unchanged apart from explicit edits (e.g. adding
//! `@PG`), keeping tag order and unknown tags. noodles' `sam::Header` re-serialises in its own order
//! (`ID` first), so samx writes `text` and uses `parsed` only for record encoding/decoding.

use std::io;

use noodles::sam;

/// A header as raw SAM text (`@`-lines, each ending in `\n`) and its parsed form.
#[derive(Clone, Debug)]
pub struct Header {
    text: Vec<u8>,
    parsed: sam::Header,
    /// htslib `hrecs->ID_cnt`: suffix counter for `@PG` ID collisions, starts at 1.
    pg_id_counter: u32,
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
    Ok(parser.finish())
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
        })
    }

    /// Build from raw text plus binary reference sequences (BAM). If the text has no `@SQ`
    /// lines, the binary ones are used for `parsed`.
    pub fn from_text_and_refs(
        text: Vec<u8>,
        refs: sam::header::ReferenceSequences,
    ) -> io::Result<Self> {
        let mut h = Self::from_text(text)?;
        if h.parsed.reference_sequences().is_empty() && !refs.is_empty() {
            // htslib adds @SQ lines for binary references missing from the text, at the end.
            if !h.text.is_empty() && !h.text.ends_with(b"\n") {
                h.text.push(b'\n');
            }
            for (name, map) in &refs {
                h.text.extend_from_slice(b"@SQ\tSN:");
                h.text.extend_from_slice(name);
                h.text
                    .extend_from_slice(format!("\tLN:{}\n", usize::from(map.length())).as_bytes());
            }
            *h.parsed.reference_sequences_mut() = refs;
        }
        Ok(h)
    }

    /// A header that has only a parsed form (e.g. synthesised): text is noodles' serialisation.
    pub fn from_parsed(parsed: sam::Header) -> io::Result<Self> {
        let mut w = sam::io::Writer::new(Vec::new());
        w.write_header(&parsed)?;
        Ok(Self {
            text: w.into_inner(),
            parsed,
            pg_id_counter: 1,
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
        let refs = self.parsed.reference_sequences().clone();
        let parsed = parse(&text)?;
        self.text = text;
        self.parsed = parsed;
        if self.parsed.reference_sequences().is_empty() && !refs.is_empty() {
            *self.parsed.reference_sequences_mut() = refs;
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
        let kind = &line[..3.min(line.len())];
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
        let mut new = line.to_vec();
        new.push(b'\n');
        text.splice(at..at, new);
        self.set_text(text)
    }

    /// htslib `sam_hdr_pg_id`: `name` if unused, else `name.N` with a per-header counter.
    fn pg_id(&mut self, name: &str) -> String {
        let ids: Vec<Vec<u8>> = lines(&self.text)
            .filter(|l| l.starts_with(b"@PG\t"))
            .filter_map(|l| line_tag(l, b"ID").map(<[u8]>::to_vec))
            .collect();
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

    /// Add a samx `@PG` line like htslib `sam_hdr_add_pg` / samtools `samtools_add_pg_line`:
    /// one line per existing `@PG` chain end (with `PP:` that end), or one without `PP` if there
    /// are no `@PG` lines. Tag order: ID, PN, PP, VN, CL.
    pub fn add_pg(&mut self, command_line: &str) -> io::Result<()> {
        let pgs: Vec<(Vec<u8>, Option<Vec<u8>>)> = lines(&self.text)
            .filter(|l| l.starts_with(b"@PG\t"))
            .filter_map(|l| {
                line_tag(l, b"ID").map(|id| (id.to_vec(), line_tag(l, b"PP").map(<[u8]>::to_vec)))
            })
            .collect();
        let ends: Vec<Vec<u8>> = pgs
            .iter()
            .filter(|(id, _)| {
                !pgs.iter()
                    .any(|(_, pp)| pp.as_deref() == Some(id.as_slice()))
            })
            .map(|(id, _)| id.clone())
            .collect();
        let cl = command_line.replace('\t', " ");
        let make = |id: &str, pp: Option<&[u8]>| {
            let mut l = format!("@PG\tID:{id}\tPN:samx").into_bytes();
            if let Some(pp) = pp {
                l.extend_from_slice(b"\tPP:");
                l.extend_from_slice(pp);
            }
            l.extend_from_slice(format!("\tVN:{}\tCL:{cl}", crate::VERSION).as_bytes());
            l
        };
        if ends.is_empty() {
            let id = self.pg_id("samx");
            self.add_line(&make(&id, None))?;
        } else {
            for end in ends {
                let id = self.pg_id("samx");
                self.add_line(&make(&id, Some(&end)))?;
            }
        }
        Ok(())
    }

    /// Serialise as a BAM header block (magic, l_text, text, n_ref, refs) into `out`.
    pub fn to_bam_bytes(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(self.text.len() + 64);
        out.extend_from_slice(b"BAM\x01");
        out.extend_from_slice(&(self.text.len() as u32).to_le_bytes());
        out.extend_from_slice(&self.text);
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
        // two chain ends (samx, bwa) -> two lines, IDs samx.1 and samx.2, inserted after last @PG
        assert_eq!(
            t,
            "@PG\tID:samx\tPN:samx\n@PG\tID:bwa\tPN:bwa\n\
             @PG\tID:samx.1\tPN:samx\tPP:samx\tVN:0.0.1\tCL:samx view\n\
             @PG\tID:samx.2\tPN:samx\tPP:bwa\tVN:0.0.1\tCL:samx view\n@CO\tc\n"
        );
    }

    #[test]
    fn pg_follows_chain_end_only() {
        let mut x = h("@PG\tID:a\tPN:a\n@PG\tID:b\tPN:b\tPP:a\n");
        x.add_pg("samx").unwrap();
        assert!(text(&x).ends_with("@PG\tID:samx\tPN:samx\tPP:b\tVN:0.0.1\tCL:samx\n"));
    }
}
