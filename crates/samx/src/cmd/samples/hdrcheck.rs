//! The header validation `samtools samples` gets from `sam_hdr_read` (htslib `header.c`):
//! `sam_hdr_build_from_sam_file` for SAM text and `sam_hrecs_parse_lines` for BAM/CRAM header
//! text, then `sam_hrecs_update_hashes` for the `@SQ` and `@RG` lines. `Input::open` accepts
//! some headers htslib refuses, and `samples` has to fail on those the way samtools does.

use std::collections::HashSet;

/// `strtoll(s, NULL, 10)`, saturating.
fn strtoll10(s: &[u8]) -> i64 {
    let mut i = 0;
    while i < s.len() && matches!(s[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let mut neg = false;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        neg = s[i] == b'-';
        i += 1;
    }
    let mut v: i128 = 0;
    while i < s.len() && s[i].is_ascii_digit() {
        v = (v * 10 + i128::from(s[i] - b'0')).min(i128::from(i64::MAX) + 1);
        i += 1;
    }
    if neg {
        v = -v;
    }
    v.clamp(i128::from(i64::MIN), i128::from(i64::MAX)) as i64
}

/// Tags of a non-comment line, or `None` where htslib reports a malformed line.
fn tags(line: &[u8]) -> Option<Vec<&[u8]>> {
    let mut out = Vec::new();
    let mut pos = 3;
    loop {
        if pos >= line.len() || line[pos] != b'\t' {
            return None;
        }
        let start = pos + 1;
        let end = line[start..]
            .iter()
            .position(|&b| b == b'\t')
            .map_or(line.len(), |p| start + p);
        if end - start < 3 || line[start + 2] != b':' {
            return None;
        }
        out.push(&line[start..end]);
        pos = end;
        if pos >= line.len() {
            return Some(out);
        }
    }
}

/// Whether htslib reads `text` as a header. `sam_text` is true for SAM input (stricter about the
/// record types, and the header ends at the first line that does not start with `@`).
pub fn valid(text: &[u8], sam_text: bool) -> bool {
    let text = &text[..text.iter().position(|&b| b == 0).unwrap_or(text.len())];
    let mut lines: Vec<&[u8]> = text.split(|&b| b == b'\n').collect();
    if lines.last().is_some_and(|l| l.is_empty()) {
        lines.pop();
    }
    if !sam_text && !text.is_empty() && text.len() < 3 {
        return false;
    }
    let mut sq_names: HashSet<&[u8]> = HashSet::new();
    let mut parsed: Vec<(&[u8], Vec<&[u8]>)> = Vec::new();
    for line in lines {
        if line.first() != Some(&b'@') {
            if sam_text {
                break;
            }
            return false;
        }
        if line.len() < 3 || !line[1].is_ascii_alphabetic() || !line[2].is_ascii_alphabetic() {
            return false;
        }
        let ty = &line[1..3];
        if sam_text {
            if line == b"@CO" {
                // an untabbed @CO line is let through
                continue;
            }
            let ok = match ty {
                b"HD" | b"SQ" | b"RG" | b"PG" => line.get(3) == Some(&b'\t'),
                b"CO" => true,
                _ => false,
            };
            if !ok {
                return false;
            }
        } else if line.len() == 3 {
            return false;
        }
        if ty == b"CO" {
            if line.get(3) != Some(&b'\t') {
                return false;
            }
            continue;
        }
        let Some(t) = tags(line) else { return false };
        parsed.push((ty, t));
    }
    for (ty, t) in &parsed {
        match *ty {
            b"SQ" => {
                let mut name = None;
                let mut len: i64 = -1;
                let mut inv_ln = false;
                for tag in t {
                    if tag.starts_with(b"SN") {
                        name = Some(&tag[3..]);
                    } else if tag.starts_with(b"LN") {
                        let tmp = len;
                        len = strtoll10(&tag[3..]);
                        if tmp != -1 && tmp != len {
                            inv_ln = true;
                        }
                    }
                }
                let Some(name) = name else { return false };
                if len <= 0 || inv_ln || !sq_names.insert(name) {
                    return false;
                }
            }
            b"RG" if !t.iter().any(|tag| tag.starts_with(b"ID")) => return false,
            _ => {}
        }
    }
    true
}

const SAM_COLUMNS: &[u8] = b"ZiZiiCZiiZZOOOOOOOOOOOOOOOOOOOO+";

fn is_text_only(s: &[u8]) -> bool {
    s.iter()
        .all(|&b| b >= b' ' || matches!(b, b'\t' | b'\r' | b'\n'))
}

/// `is_fastaq`
fn is_fastaq(s: &[u8]) -> bool {
    let eol = s.iter().position(|&b| b == b'\n');
    if !is_text_only(&s[..eol.unwrap_or(s.len())]) {
        return false;
    }
    let Some(eol) = eol else { return true };
    let mut u = eol + 1;
    while u < s.len() && b"ACMGRSVTWYHKDBN=".contains(&s[u].to_ascii_uppercase()) {
        if s[u] == b'=' {
            return false;
        }
        u += 1;
    }
    u == s.len() || s[u] == b'\r' || s[u] == b'\n'
}

/// `parse_tabbed_text`: the column types, or `None` for a non-printable character.
fn parse_tabbed_text(s: &[u8]) -> Option<(Vec<u8>, bool)> {
    const COLUMN_LEN: usize = 24;
    const DIGIT: u32 = 1;
    const SIGN: u32 = 2;
    const CIGAR_OP: u32 = 4;
    const OTHER: u32 = 8;
    let mut cols = Vec::new();
    let mut complete = false;
    let mut start = 0;
    let mut seen = 0u32;
    for (p, &c) in s.iter().enumerate() {
        if c >= b' ' {
            if c.is_ascii_digit() {
                seen |= DIGIT;
            } else if (c == b'+' || c == b'-') && p == start {
                seen |= SIGN;
            } else if b"MIDNSHP=XB".contains(&c) && p > start && s[p - 1].is_ascii_digit() {
                seen |= CIGAR_OP;
            } else {
                seen |= OTHER;
            }
        } else if matches!(c, b'\t' | b'\r' | b'\n') {
            let field = &s[start..p];
            let ty = if seen == DIGIT || seen == (SIGN | DIGIT) {
                b'i'
            } else if seen == (DIGIT | CIGAR_OP) {
                b'C'
            } else if field.len() == 1 {
                match field[0] {
                    b'*' => b'C',
                    b'+' | b'-' | b'.' => b's',
                    _ => b'Z',
                }
            } else if field.len() >= 5 && field[2] == b':' && field[4] == b':' {
                b'O'
            } else {
                b'Z'
            };
            cols.push(ty);
            if c != b'\t' || cols.len() >= COLUMN_LEN - 1 {
                complete = true;
                break;
            }
            start = p + 1;
            seen = 0;
        } else {
            return None;
        }
    }
    Some((cols, complete))
}

/// `colmatch`
fn colmatch(cols: &[u8], pattern: &[u8]) -> usize {
    for (i, &c) in cols.iter().enumerate() {
        if pattern[i] == b'+' {
            return i;
        }
        if !(c == pattern[i] || pattern[i] == b'Z') {
            return 0;
        }
    }
    cols.len()
}

/// Whether `hts_detect_format2` finds a format `sam_open` can read (SAM, BAM, CRAM, FASTA, FASTQ)
/// in the first bytes `head` of the (decompressed) file. Anything else is "Exec format error".
pub fn readable_format(head: &[u8]) -> bool {
    if head.is_empty() {
        return true;
    }
    if head.starts_with(b"BAM\x01") || head.starts_with(b"CRAM") {
        return true;
    }
    if [&b"@HD\t"[..], b"@SQ\t", b"@RG\t", b"@PG\t", b"@CO\t"]
        .iter()
        .any(|p| head.starts_with(p))
    {
        return true;
    }
    if (head[0] == b'>' || head[0] == b'@') && is_fastaq(head) {
        return true;
    }
    match parse_tabbed_text(head) {
        Some((cols, complete)) if !cols.is_empty() => {
            colmatch(&cols, SAM_COLUMNS) >= 9 + 2 * usize::from(complete)
        }
        _ => false,
    }
}

#[cfg(test)]
mod tests {
    use super::valid;

    #[test]
    fn sam_headers() {
        assert!(valid(
            b"@HD\tVN:1.6\n@SQ\tSN:a\tLN:5\n@RG\tID:x\tSM:y\n@CO\thello\n",
            true
        ));
        assert!(valid(b"@CO\n", true));
        assert!(!valid(b"@CO\n", false));
        assert!(!valid(b"@rg\tID:x\n", true));
        assert!(valid(b"@xy\tID:x\n", false));
        assert!(!valid(b"@RG\tSM:x\n", true));
        assert!(!valid(b"@SQ\tSN:a\n", true));
        assert!(!valid(b"@SQ\tSN:a\tLN:0\n", true));
        assert!(!valid(b"@SQ\tSN:a\tLN:5\n@SQ\tSN:a\tLN:6\n", true));
        assert!(!valid(b"@SQ\tSN:a\tLN:5\tLN:6\n", true));
        assert!(valid(b"@SQ\tSN:a\tLN:5\tLN:5\n", true));
        assert!(!valid(b"@RG\tID:x\tSM\n", true));
        assert!(!valid(b"@RG\tID:x\t\n", true));
        assert!(!valid(b"@HD\n", true));
        assert!(valid(b"@HD\tVN:1\nread\t0\n", true));
        assert!(!valid(b"@HD\tVN:1\nread\t0\n", false));
        assert!(valid(b"", false));
    }
}
