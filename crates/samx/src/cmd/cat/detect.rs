//! What `hts_detect_format2` makes of text: just enough to tell which files `sam_hdr_read`
//! accepts as SAM (`-h FILE` of `cat`).

/// The decompressed or plain start of a file, as far as header reading cares.
#[derive(Debug, PartialEq, Eq)]
pub enum Text {
    Empty,
    /// SAM (header lines, or records that look like SAM): read with the SAM reader.
    Sam,
    /// FASTA or FASTQ: `sam_hdr_read` gives an empty header.
    FastaQ,
    /// Anything else: `sam_hdr_read` fails.
    Other,
}

fn is_text_only(s: &[u8]) -> bool {
    s.iter()
        .all(|&c| c >= b' ' || matches!(c, b'\t' | b'\r' | b'\n'))
}

/// `seq_nt16_table[c] != 15 || toupper(c) == 'N'`: a base letter (or `=`).
fn is_base(c: u8) -> bool {
    matches!(
        c.to_ascii_uppercase(),
        b'=' | b'A'
            | b'C'
            | b'M'
            | b'G'
            | b'R'
            | b'S'
            | b'V'
            | b'T'
            | b'W'
            | b'Y'
            | b'H'
            | b'K'
            | b'D'
            | b'B'
            | b'N'
    )
}

fn is_fastaq(s: &[u8]) -> bool {
    let eol = s.iter().position(|&c| c == b'\n');
    if !is_text_only(&s[..eol.unwrap_or(s.len())]) {
        return false;
    }
    let Some(eol) = eol else { return true };
    let mut u = eol + 1;
    while u < s.len() && is_base(s[u]) {
        if s[u] == b'=' {
            return false;
        }
        u += 1;
    }
    u == s.len() || s[u] == b'\r' || s[u] == b'\n'
}

/// `parse_tabbed_text`: column types of the first line (`None` when a control character shows).
fn tabbed_columns(s: &[u8], max: usize) -> Option<(Vec<u8>, bool)> {
    const CIGAR: &[u8] = b"MIDNSHP=XB";
    let (mut cols, mut start) = (Vec::new(), 0usize);
    let (mut digit, mut sign, mut cigar_op, mut other) = (false, false, false, false);
    for (i, &c) in s.iter().enumerate() {
        if c >= b' ' {
            if c.is_ascii_digit() {
                digit = true;
            } else if (c == b'+' || c == b'-') && i == start {
                sign = true;
            } else if CIGAR.contains(&c) && i > start && s[i - 1].is_ascii_digit() {
                cigar_op = true;
            } else {
                other = true;
            }
        } else if matches!(c, b'\t' | b'\r' | b'\n') {
            let len = i - start;
            let only = |d: bool, sg: bool, cg: bool, o: bool| {
                digit == d && sign == sg && cigar_op == cg && other == o
            };
            let ty = if only(true, false, false, false) || only(true, true, false, false) {
                b'i'
            } else if only(true, false, true, false) {
                b'C'
            } else if len == 1 {
                match s[start] {
                    b'*' => b'C',
                    b'+' | b'-' | b'.' => b's',
                    _ => b'Z',
                }
            } else if len >= 5 && s[start + 2] == b':' && s[start + 4] == b':' {
                b'O'
            } else {
                b'Z'
            };
            cols.push(ty);
            if c != b'\t' || cols.len() >= max - 1 {
                return Some((cols, true));
            }
            start = i + 1;
            (digit, sign, cigar_op, other) = (false, false, false, false);
        } else {
            return None;
        }
    }
    Some((cols, false))
}

/// `colmatch(columns, "ZiZiiCZiiZZOOOOOOOOOOOOOOOOOOOO+")`
fn sam_column_match(cols: &[u8]) -> usize {
    const PATTERN: &[u8] = b"ZiZiiCZiiZZOOOOOOOOOOOOOOOOOOOO+";
    for (i, &c) in cols.iter().enumerate() {
        if PATTERN[i] == b'+' {
            return i;
        }
        if !(c == PATTERN[i] || PATTERN[i] == b'Z') {
            return 0;
        }
    }
    cols.len()
}

/// Classify the first (up to 1024) bytes of a file's content.
pub fn classify(s: &[u8]) -> Text {
    let s = &s[..s.len().min(1024)];
    if s.is_empty() {
        return Text::Empty;
    }
    if s.len() >= 4
        && s[0] == b'@'
        && [&b"@HD\t"[..], b"@SQ\t", b"@RG\t", b"@PG\t", b"@CO\t"].contains(&&s[..4])
    {
        return Text::Sam;
    }
    if s[0] == b'>' && is_fastaq(s) || s[0] == b'@' && is_fastaq(s) {
        return Text::FastaQ;
    }
    if let Some((cols, complete)) = tabbed_columns(s, 24)
        && !cols.is_empty()
        && sam_column_match(&cols) >= 9 + 2 * usize::from(complete)
    {
        return Text::Sam;
    }
    Text::Other
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn classifies() {
        assert_eq!(classify(b""), Text::Empty);
        assert_eq!(classify(b"this is not an alignment file\n"), Text::Other);
        assert_eq!(classify(b"@HD\tVN:1.6\n"), Text::Sam);
        assert_eq!(classify(b"@r1\nACGT\n+\nIIII\n"), Text::FastaQ);
        assert_eq!(classify(b">s\nACGT\n"), Text::FastaQ);
        assert_eq!(
            classify(b"r1\t0\tchr1\t5\t30\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0\n"),
            Text::Sam
        );
        assert_eq!(classify(b"@XX\tfoo\n"), Text::FastaQ);
    }
}
