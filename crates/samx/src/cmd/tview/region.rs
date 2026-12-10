//! `sam_parse_region(h, s, &tid, &beg, &end, 0)` as tview calls it for `-p` and the goto box:
//! htslib 1.25 `hts_parse_region` (which adds `HTS_PARSE_THOUSANDS_SEP`) with `bam_name2id`
//! (reference names and their `@SQ AN:` alternative names).

use std::collections::HashMap;

use samx_core::header::Header;

const HTS_POS_MAX: i64 = ((i32::MAX as i64) << 32) | i32::MAX as i64;

/// Reference name (and `AN:` alias) to tid.
pub struct Names(HashMap<Vec<u8>, i32>);

impl Names {
    pub fn new(h: &Header) -> Names {
        let refs = h.parsed().reference_sequences();
        let mut m: HashMap<Vec<u8>, i32> = HashMap::new();
        for (i, (name, _)) in refs.iter().enumerate() {
            m.entry(name.to_vec()).or_insert(i as i32);
        }
        for line in h.text().split(|&c| c == b'\n') {
            let Some(rest) = line.strip_prefix(b"@SQ\t") else {
                continue;
            };
            let field = |tag: &[u8]| {
                rest.split(|&c| c == b'\t')
                    .find_map(|f| f.strip_prefix(tag))
            };
            let Some(tid) = field(b"SN:").and_then(|n| refs.get_index_of(n)) else {
                continue;
            };
            if let Some(an) = field(b"AN:") {
                for alt in an.split(|&c| c == b',').filter(|a| !a.is_empty()) {
                    m.entry(alt.to_vec()).or_insert(tid as i32);
                }
            }
        }
        Names(m)
    }

    fn id(&self, s: &[u8]) -> i32 {
        self.0.get(s).copied().unwrap_or(-1)
    }
}

/// An htslib log line (`[E::func] msg` / `[W::func] msg`) whose text may hold the raw bytes of
/// the region string.
fn log(level: u8, func: &str, parts: &[&[u8]]) {
    use std::io::Write;
    if !samx_core::hts_log::enabled(if level == b'E' { 1 } else { 3 }) {
        return;
    }
    let mut line = format!("[{}::{func}] ", level as char).into_bytes();
    for p in parts {
        line.extend_from_slice(p);
    }
    line.push(b'\n');
    let _ = std::io::stderr().lock().write_all(&line);
}

fn unexpected(rest: &[u8]) {
    log(
        b'E',
        "hts_parse_region",
        &[b"Unexpected string \"", rest, b"\" after region"],
    );
}

fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// `hts_parse_decimal(str, &end, HTS_PARSE_THOUSANDS_SEP)`: the value and the index where
/// parsing stopped (0 when there were no digits).
pub fn parse_decimal(b: &[u8]) -> (i64, usize) {
    let mut i = 0;
    while i < b.len() && is_space(b[i]) {
        i += 1;
    }
    let mut neg = false;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        neg = b[i] == b'-';
        i += 1;
    }
    let (mut n, mut digits, mut decimals, mut e): (u64, u32, i32, i32) = (0, 0, 0, 0);
    let push = |n: u64, c: u8| n.wrapping_mul(10).wrapping_add(u64::from(c - b'0'));
    while i < b.len() {
        if b[i].is_ascii_digit() {
            digits += 1;
            n = push(n, b[i]);
            i += 1;
        } else if b[i] == b',' {
            i += 1;
        } else {
            break;
        }
    }
    if i < b.len() && b[i] == b'.' {
        i += 1;
        while i < b.len() && b[i].is_ascii_digit() {
            decimals += 1;
            digits += 1;
            n = push(n, b[i]);
            i += 1;
        }
    }
    if i < b.len() {
        match b[i] {
            b'e' | b'E' => {
                i += 1;
                let mut eneg = false;
                if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
                    eneg = b[i] == b'-';
                    i += 1;
                }
                while i < b.len() && b[i].is_ascii_digit() {
                    e = e.wrapping_mul(10).wrapping_add(i32::from(b[i] - b'0'));
                    i += 1;
                }
                if eneg {
                    e = e.wrapping_neg();
                }
            }
            b'k' | b'K' => {
                e = e.wrapping_add(3);
                i += 1;
            }
            b'm' | b'M' => {
                e = e.wrapping_add(6);
                i += 1;
            }
            b'g' | b'G' => {
                e = e.wrapping_add(9);
                i += 1;
            }
            _ => {}
        }
    }
    e = e.wrapping_sub(decimals);
    while e > 0 && n != 0 {
        n = n.wrapping_mul(10);
        e -= 1;
    }
    let mut lost = 0u64;
    while e < 0 && n != 0 {
        lost = lost.wrapping_add(n % 10);
        n /= 10;
        e += 1;
    }
    if lost > 0 {
        log(
            b'W',
            "hts_parse_decimal",
            &[b"Discarding fractional part of ", &b[..i]],
        );
    }
    let v = if neg {
        (n as i64).wrapping_neg()
    } else {
        n as i64
    };
    if digits > 0 { (v, i) } else { (v, 0) }
}

/// The parsed region: (tid, beg, end), or `None` where htslib returns NULL.
pub fn parse_region(s: &[u8], names: &Names) -> Option<(i32, i64, i64)> {
    // C strings stop at the first NUL.
    let s = &s[..s.iter().position(|&c| c == 0).unwrap_or(s.len())];
    if s.first() == Some(&b'{') {
        let Some(close) = s.iter().position(|&c| c == b'}') else {
            log(
                b'E',
                "hts_parse_region",
                &[b"Mismatching braces in \"", s, b"\""],
            );
            return None;
        };
        // The braces are dropped; `colon` indexes the text after `{`.
        let colon = (s.get(close + 1) == Some(&b':')).then_some(close);
        return finish(&s[1..], colon, 1, names);
    }
    let Some(c) = s.iter().rposition(|&c| c == b':') else {
        let tid = names.id(s);
        return (tid >= 0).then_some((tid, 0, HTS_POS_MAX));
    };
    let st = s;
    let tid = names.id(st);
    if tid >= 0 {
        if names.id(&st[..c]) >= 0 {
            log(
                b'E',
                "hts_parse_region",
                &[
                    b"Range is ambiguous. Use {",
                    st,
                    b"} or {",
                    &st[..c],
                    b"}",
                    &st[c..],
                    b" instead",
                ],
            );
            return None;
        }
        return Some((tid, 0, HTS_POS_MAX));
    }
    finish(st, Some(c), 0, names)
}

fn finish(
    st: &[u8],
    colon: Option<usize>,
    quoted: usize,
    names: &Names,
) -> Option<(i32, i64, i64)> {
    let Some(c) = colon else {
        // Quoted without a colon: the name is the text up to the closing brace and anything after
        // it (htslib trims one trailing character).
        let tid = names.id(&st[..st.len().saturating_sub(quoted)]);
        return (tid >= 0).then_some((tid, 0, HTS_POS_MAX));
    };
    let tid = names.id(&st[..c.saturating_sub(quoted)]);
    if tid < 0 {
        return None;
    }
    let after = &st[c + 1..];
    let (v, used) = parse_decimal(after);
    let mut beg = v.wrapping_sub(1);
    let hyphen = &after[used..];
    if beg < 0 {
        if beg != -1 && hyphen.first() == Some(&b'-') && !after.is_empty() {
            log(b'E', "hts_parse_region", &[b"Coordinates must be > 0"]);
            return None;
        }
        match hyphen.first() {
            None => {}
            Some(&ch) if ch.is_ascii_digit() || ch == b',' => {}
            Some(_) => {
                if beg < -1 {
                    unexpected(hyphen);
                    return None;
                }
                return rest(tid, beg, hyphen);
            }
        }
        let end = if beg == -1 {
            HTS_POS_MAX
        } else {
            beg.wrapping_add(1).wrapping_neg()
        };
        beg = 0;
        return Some((tid, beg, end));
    }
    rest(tid, beg, hyphen)
}

fn rest(tid: i32, beg: i64, hyphen: &[u8]) -> Option<(i32, i64, i64)> {
    let mut end;
    match hyphen.first() {
        None => end = HTS_POS_MAX,
        Some(b'-') => {
            let h = &hyphen[1..];
            let (v, used) = parse_decimal(h);
            end = v;
            let r = &h[used..];
            if !(r.is_empty() || r[0] == b',') {
                unexpected(r);
                return None;
            }
        }
        Some(_) => {
            unexpected(hyphen);
            return None;
        }
    }
    if end == 0 {
        end = HTS_POS_MAX;
    }
    if beg >= end {
        return None;
    }
    Some((tid, beg, end))
}
