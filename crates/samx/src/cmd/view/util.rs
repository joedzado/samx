//! C-library compatible helpers used by `samx view`: `strtol`, `strtod`, `bam_str2flag`,
//! khash string hashes and glibc `srand`/`rand`.

fn is_c_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

fn digit_value(b: u8) -> Option<u32> {
    match b {
        b'0'..=b'9' => Some(u32::from(b - b'0')),
        b'a'..=b'z' => Some(u32::from(b - b'a') + 10),
        b'A'..=b'Z' => Some(u32::from(b - b'A') + 10),
        _ => None,
    }
}

/// C `strtol`. Returns `(value, consumed, out_of_range)`; `consumed == 0` means no conversion
/// (C leaves `endptr` at the start of the string).
pub fn strtol(s: &[u8], base: u32) -> (i64, usize, bool) {
    let n = s.len();
    let mut i = 0;
    while i < n && is_c_space(s[i]) {
        i += 1;
    }
    let mut neg = false;
    if i < n && (s[i] == b'+' || s[i] == b'-') {
        neg = s[i] == b'-';
        i += 1;
    }
    let mut base = base;
    if (base == 0 || base == 16)
        && i + 2 < n
        && s[i] == b'0'
        && (s[i + 1] == b'x' || s[i + 1] == b'X')
        && digit_value(s[i + 2]).is_some_and(|d| d < 16)
    {
        i += 2;
        base = 16;
    } else if base == 0 {
        base = if i < n && s[i] == b'0' { 8 } else { 10 };
    }
    let start = i;
    let mut acc: u128 = 0;
    let mut overflow = false;
    while i < n {
        match digit_value(s[i]) {
            Some(d) if d < base => {
                if !overflow {
                    acc = acc * u128::from(base) + u128::from(d);
                    if acc > u128::from(u64::MAX) {
                        overflow = true;
                    }
                }
                i += 1;
            }
            _ => break,
        }
    }
    if i == start {
        return (0, 0, false);
    }
    let v: i64 = if neg {
        if overflow || acc > (i64::MAX as u128) + 1 {
            overflow = true;
            i64::MIN
        } else {
            (acc as i128).wrapping_neg() as i64
        }
    } else if overflow || acc > i64::MAX as u128 {
        overflow = true;
        i64::MAX
    } else {
        acc as i64
    };
    (v, i, overflow)
}

/// htslib/samtools `parse_int_value`: the whole string must be a base-10 `int`.
pub fn parse_int_value(s: &str) -> Option<i32> {
    let (v, used, overflow) = strtol(s.as_bytes(), 10);
    if used == 0 || used != s.len() || overflow {
        return None;
    }
    i32::try_from(v).ok()
}

/// samtools `parse_long_value`: the whole string must be an integer in `base`.
pub fn parse_long_value(s: &str, base: u32) -> Option<i64> {
    let (v, used, overflow) = strtol(s.as_bytes(), base);
    if used == 0 || used != s.len() || overflow {
        return None;
    }
    Some(v)
}

/// C `strtod` for the decimal forms (plus inf/nan). Returns `(value, consumed)`; 0 consumed =
/// no conversion.
pub fn strtod(s: &[u8]) -> (f64, usize) {
    let n = s.len();
    let mut i = 0;
    while i < n && is_c_space(s[i]) {
        i += 1;
    }
    let begin = i;
    if i < n && (s[i] == b'+' || s[i] == b'-') {
        i += 1;
    }
    let lower = |from: usize, len: usize| -> Vec<u8> {
        s[from..(from + len).min(n)]
            .iter()
            .map(|b| b.to_ascii_lowercase())
            .collect()
    };
    if lower(i, 3) == b"inf" {
        let used = if lower(i, 8) == b"infinity" { 8 } else { 3 };
        let v = if s[begin] == b'-' {
            f64::NEG_INFINITY
        } else {
            f64::INFINITY
        };
        return (v, i + used);
    }
    if lower(i, 3) == b"nan" {
        return (f64::NAN, i + 3);
    }
    let int_start = i;
    while i < n && s[i].is_ascii_digit() {
        i += 1;
    }
    let mut digits = i - int_start;
    if i < n && s[i] == b'.' {
        i += 1;
        let frac_start = i;
        while i < n && s[i].is_ascii_digit() {
            i += 1;
        }
        digits += i - frac_start;
    }
    if digits == 0 {
        return (0.0, 0);
    }
    if i < n && (s[i] == b'e' || s[i] == b'E') {
        let mut j = i + 1;
        if j < n && (s[j] == b'+' || s[j] == b'-') {
            j += 1;
        }
        let exp_start = j;
        while j < n && s[j].is_ascii_digit() {
            j += 1;
        }
        if j > exp_start {
            i = j;
        }
    }
    let text = std::str::from_utf8(&s[begin..i]).unwrap_or("0");
    let text = text.strip_prefix('+').unwrap_or(text);
    // Rust rejects "5." and ".5e1"-style forms only in some cases; normalise them.
    let fixed = fix_float_text(text);
    (fixed.parse::<f64>().unwrap_or(0.0), i)
}

fn fix_float_text(t: &str) -> String {
    let (sign, rest) = match t.strip_prefix('-') {
        Some(r) => ("-", r),
        None => ("", t),
    };
    let (mant, exp) = match rest.find(['e', 'E']) {
        Some(p) => (&rest[..p], &rest[p..]),
        None => (rest, ""),
    };
    let mant = if mant.starts_with('.') {
        format!("0{mant}")
    } else {
        mant.to_string()
    };
    let mant = if mant.ends_with('.') {
        format!("{mant}0")
    } else {
        mant
    };
    format!("{sign}{mant}{exp}")
}

/// htslib `bam_str2flag`: a number (C `strtol` base 0) or comma-separated flag names. `-1` =
/// unknown name.
pub fn bam_str2flag(s: &str) -> i32 {
    let (v, used, _) = strtol(s.as_bytes(), 0);
    if used != 0 {
        return v as i32;
    }
    let mut flag: i32 = 0;
    let bytes = s.as_bytes();
    if bytes.is_empty() {
        return 0;
    }
    let mut beg = 0;
    loop {
        let mut end = beg;
        while end < bytes.len() && bytes[end] != b',' {
            end += 1;
        }
        let name = &bytes[beg..end];
        let bit = match name.to_ascii_uppercase().as_slice() {
            b"PAIRED" => 0x1,
            b"PROPER_PAIR" => 0x2,
            b"UNMAP" => 0x4,
            b"MUNMAP" => 0x8,
            b"REVERSE" => 0x10,
            b"MREVERSE" => 0x20,
            b"READ1" => 0x40,
            b"READ2" => 0x80,
            b"SECONDARY" => 0x100,
            b"QCFAIL" => 0x200,
            b"DUP" => 0x400,
            b"SUPPLEMENTARY" => 0x800,
            _ => return -1,
        };
        flag |= bit;
        if end >= bytes.len() {
            break;
        }
        beg = end + 1;
        if beg >= bytes.len() {
            // C loop: `while (*str)` with str never advanced; the next token is empty -> error
            return -1;
        }
    }
    flag
}

/// khash `__ac_X31_hash_string` (note: C `char` is signed on the reference platform).
pub fn x31_hash(s: &[u8]) -> u32 {
    let mut it = s.iter();
    let Some(&first) = it.next() else {
        return 0;
    };
    let mut h = i32::from(first as i8) as u32;
    if h != 0 {
        for &c in it {
            h = (h << 5)
                .wrapping_sub(h)
                .wrapping_add(i32::from(c as i8) as u32);
        }
    }
    h
}

/// khash `__ac_FNV1a_hash_string`.
pub fn fnv1a_hash(s: &[u8]) -> u32 {
    let mut h: u32 = 2166136261;
    for &c in s {
        h = (h ^ u32::from(c)).wrapping_mul(16777619);
    }
    h
}

/// khash `__ac_Wang_hash`.
pub fn wang_hash(mut key: u32) -> u32 {
    key = key.wrapping_add(!(key << 15));
    key ^= key >> 10;
    key = key.wrapping_add(key << 3);
    key ^= key >> 6;
    key = key.wrapping_add(!(key << 11));
    key ^= key >> 16;
    key
}

/// glibc `srand(seed); rand()`: the first output of the TYPE_3 additive generator.
pub fn glibc_first_rand(seed: u32) -> u32 {
    let mut seed = seed as i32;
    if seed == 0 {
        seed = 1;
    }
    let mut r = [0i32; 344 + 1];
    r[0] = seed;
    for i in 1..31 {
        let word = i64::from(r[i - 1]);
        let hi = word / 127773;
        let lo = word % 127773;
        let mut w = 16807 * lo - 2836 * hi;
        if w < 0 {
            w += 2147483647;
        }
        r[i] = w as i32;
    }
    for i in 31..34 {
        r[i] = r[i - 31];
    }
    for i in 34..344 {
        r[i] = r[i - 31].wrapping_add(r[i - 3]);
    }
    let v = r[344 - 31].wrapping_add(r[344 - 3]);
    (v as u32) >> 1
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rand_matches_glibc() {
        // glibc: srand(1); rand() == 1804289383; srand(42); rand() == 71876166
        assert_eq!(glibc_first_rand(1), 1804289383);
        assert_eq!(glibc_first_rand(42), 71876166);
    }

    #[test]
    fn flags() {
        assert_eq!(bam_str2flag("0x904"), 0x904);
        assert_eq!(bam_str2flag("UNMAP,DUP"), 0x404);
        assert_eq!(bam_str2flag("unmap"), 4);
        assert_eq!(bam_str2flag("bogus"), -1);
        assert_eq!(bam_str2flag("0x"), 0);
        assert_eq!(bam_str2flag("12abc"), 12);
        assert_eq!(bam_str2flag("017"), 15);
    }

    #[test]
    fn numbers() {
        assert_eq!(parse_int_value("30"), Some(30));
        assert_eq!(parse_int_value("3x"), None);
        assert_eq!(parse_int_value(""), None);
        assert_eq!(strtod(b".25"), (0.25, 3));
        assert_eq!(strtod(b".25x"), (0.25, 3));
        assert_eq!(strtod(b"abc").1, 0);
        assert_eq!(strtol(b"7.25", 10), (7, 1, false));
    }
}
