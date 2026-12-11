//! `samtools split` option values and the output filename format string
//! (`expand_format_string`, `-M`, `-p`).

/// Which extension `%.` expands to (`hts_format_file_extension` of `ga.out`; "bam" when no
/// `--output-fmt` was given).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Ext {
    Sam,
    Bam,
    Cram,
    /// FASTQ (`hts_format_file_extension`: "fq").
    Fq,
    /// FASTA ("fa").
    Fa,
}

impl Ext {
    fn as_bytes(self) -> &'static [u8] {
        match self {
            Ext::Sam => b"sam",
            Ext::Bam => b"bam",
            Ext::Cram => b"cram",
            Ext::Fq => b"fq",
            Ext::Fa => b"fa",
        }
    }
}

/// An `expand_format_string` failure: the `print_error("split", ...)` text.
#[derive(Debug, PartialEq, Eq)]
pub struct FormatError(pub String);

/// `expand_format_string`: `%%`, `%*` (basename), `%#` (index, zero padded to `zero_pad`), `%!`
/// (tag value), `%.` (extension). A trailing `%` and any other `%x` are errors.
pub fn expand_format_string(
    format: &[u8],
    basename: &[u8],
    tag_val: &[u8],
    file_idx: i32,
    zero_pad: usize,
    ext: Ext,
) -> Result<Vec<u8>, FormatError> {
    let mut out = Vec::with_capacity(format.len() + basename.len() + tag_val.len());
    let mut i = 0;
    while i < format.len() {
        let c = format[i];
        i += 1;
        if c != b'%' {
            out.push(c);
            continue;
        }
        let Some(&spec) = format.get(i) else {
            return Err(FormatError(
                "Trailing % in filename format string".to_string(),
            ));
        };
        i += 1;
        match spec {
            b'%' => out.push(b'%'),
            b'*' => out.extend_from_slice(basename),
            b'#' => {
                if zero_pad == 0 {
                    out.extend_from_slice(file_idx.to_string().as_bytes());
                } else {
                    out.extend_from_slice(format!("{file_idx:0zero_pad$}").as_bytes());
                }
            }
            b'!' => out.extend_from_slice(tag_val),
            b'.' => out.extend_from_slice(ext.as_bytes()),
            other => {
                return Err(FormatError(format!(
                    "Unknown specifier %{} in filename format string",
                    char::from(other)
                )));
            }
        }
    }
    Ok(out)
}

/// The basename `prep_sam_file` and `init` use for `%*`: the input name after the last `/`,
/// without its last `.` extension.
pub fn input_basename(name: &[u8]) -> Vec<u8> {
    let base = match name.iter().rposition(|&b| samx_core::io::is_path_sep(b)) {
        Some(p) => &name[p + 1..],
        None => name,
    };
    match base.iter().rposition(|&b| b == b'.') {
        Some(p) => base[..p].to_vec(),
        None => base.to_vec(),
    }
}

/// glibc `strtol`/`strtoul` base 10 on `s`: `(negative, magnitude saturated at u64::MAX,
/// whole string consumed)`. A string without digits consumes nothing.
fn strto(s: &str) -> (bool, u64, bool) {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && matches!(b[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let mut neg = false;
    if i < b.len() && (b[i] == b'-' || b[i] == b'+') {
        neg = b[i] == b'-';
        i += 1;
    }
    let digits_at = i;
    let mut v: u64 = 0;
    let mut overflow = false;
    while i < b.len() && b[i].is_ascii_digit() {
        if !overflow {
            match v
                .checked_mul(10)
                .and_then(|x| x.checked_add((b[i] - b'0') as u64))
            {
                Some(x) => v = x,
                None => overflow = true,
            }
        }
        i += 1;
    }
    if i == digits_at {
        return (false, 0, false);
    }
    (neg, if overflow { u64::MAX } else { v }, i == b.len())
}

/// `-M`: `strtol(optarg, &end, 10)` that must consume everything and not be 0; negative means
/// no limit (`LONG_MAX`).
pub fn parse_max_split(s: &str) -> Option<i64> {
    let (neg, mag, whole) = strto(s);
    if s.is_empty() || !whole {
        return None;
    }
    let v: i64 = if neg {
        if mag > i64::MAX as u64 {
            i64::MIN
        } else {
            -(mag as i64)
        }
    } else if mag > i64::MAX as u64 {
        i64::MAX
    } else {
        mag as i64
    };
    match v {
        0 => None,
        v if v < 0 => Some(i64::MAX),
        v => Some(v),
    }
}

/// `-p`: `strtoul(optarg, &end, 10)` that must consume everything and be at most 20 (a
/// negative number wraps to a huge one).
pub fn parse_zero_pad(s: &str) -> Option<usize> {
    let (neg, mag, whole) = strto(s);
    if s.is_empty() || !whole {
        return None;
    }
    let v = if neg { mag.wrapping_neg() } else { mag };
    (v <= 20).then_some(v as usize)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn x(f: &str, idx: i32, pad: usize) -> Result<String, String> {
        expand_format_string(f.as_bytes(), b"in", b"val", idx, pad, Ext::Bam)
            .map(|v| String::from_utf8(v).unwrap())
            .map_err(|e| e.0)
    }

    #[test]
    fn expansions() {
        assert_eq!(x("%*_%#.%.", 3, 0).unwrap(), "in_3.bam");
        assert_eq!(x("%*_%!.%.%%", 3, 0).unwrap(), "in_val.bam%");
        assert_eq!(x("%#", 7, 3).unwrap(), "007");
        assert_eq!(x("plain", 0, 0).unwrap(), "plain");
        assert!(x("a%", 0, 0).unwrap_err().starts_with("Trailing"));
        assert!(x("a%q", 0, 0).unwrap_err().contains("%q"));
    }

    #[test]
    fn basename() {
        assert_eq!(input_basename(b"/a/b/c.sam.gz"), b"c.sam");
        assert_eq!(input_basename(b"c"), b"c");
        assert_eq!(input_basename(b".hid"), b"");
        assert_eq!(input_basename(b"d.x/e"), b"e");
    }

    #[test]
    fn numbers() {
        assert_eq!(parse_max_split("5"), Some(5));
        assert_eq!(parse_max_split(" +7"), Some(7));
        assert_eq!(parse_max_split("-1"), Some(i64::MAX));
        assert_eq!(parse_max_split("0"), None);
        assert_eq!(parse_max_split("5x"), None);
        assert_eq!(parse_max_split(""), None);
        assert_eq!(parse_max_split("99999999999999999999"), Some(i64::MAX));
        assert_eq!(parse_zero_pad("20"), Some(20));
        assert_eq!(parse_zero_pad("21"), None);
        assert_eq!(parse_zero_pad("-0"), Some(0));
        assert_eq!(parse_zero_pad("-1"), None);
        assert_eq!(parse_zero_pad("x"), None);
    }
}
