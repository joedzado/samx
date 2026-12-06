//! glibc `printf` conversions used by `samtools stats`, plus the C library number parsers its
//! option handling uses (`atoi`, `atof`, `sscanf("%d,%d,%d")`).

use std::fmt::Write as _;

/// `%.<prec>f` of a double, as glibc prints it (`inf`, `-inf`, `nan`, `-nan`).
pub fn f(out: &mut String, v: f64, prec: usize) {
    if v.is_nan() {
        out.push_str(if v.is_sign_negative() { "-nan" } else { "nan" });
    } else if v.is_infinite() {
        out.push_str(if v < 0.0 { "-inf" } else { "inf" });
    } else {
        let _ = write!(out, "{v:.prec$}");
    }
}

pub fn fs(v: f64, prec: usize) -> String {
    let mut s = String::new();
    f(&mut s, v, prec);
    s
}

/// `%e` (six decimals, two-digit signed exponent at least).
pub fn e(out: &mut String, v: f64) {
    if !v.is_finite() {
        return f(out, v, 6);
    }
    let s = format!("{v:.6e}");
    let (mant, exp) = s.split_once('e').unwrap_or((&s, "0"));
    let (sign, digits) = match exp.strip_prefix('-') {
        Some(d) => ('-', d),
        None => ('+', exp),
    };
    out.push_str(mant);
    out.push('e');
    out.push(sign);
    if digits.len() < 2 {
        out.push('0');
    }
    out.push_str(digits);
}

/// C `isspace` in the "C" locale.
fn is_c_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// `strtol(s, &end, 10)`: the value (saturated to `i64` like glibc's `long`) and the number of
/// bytes consumed (0 when no digits).
pub fn strtol10(s: &[u8]) -> (i64, usize) {
    let mut i = 0;
    while i < s.len() && is_c_space(s[i]) {
        i += 1;
    }
    let neg = match s.get(i) {
        Some(b'-') => {
            i += 1;
            true
        }
        Some(b'+') => {
            i += 1;
            false
        }
        _ => false,
    };
    let start = i;
    let mut v: i128 = 0;
    while i < s.len() && s[i].is_ascii_digit() {
        v = (v * 10 + i128::from(s[i] - b'0')).min(i128::from(i64::MAX) + 1);
        i += 1;
    }
    if i == start {
        return (0, 0);
    }
    let v = if neg { -v } else { v };
    (
        v.clamp(i128::from(i64::MIN), i128::from(i64::MAX)) as i64,
        i,
    )
}

/// `strtol(s, &end, 0)`: decimal, `0x` hexadecimal or `0` octal; (value, bytes consumed).
pub fn strtol0(s: &[u8]) -> (i64, usize) {
    let mut i = 0;
    while i < s.len() && is_c_space(s[i]) {
        i += 1;
    }
    let neg = match s.get(i) {
        Some(b'-') => {
            i += 1;
            true
        }
        Some(b'+') => {
            i += 1;
            false
        }
        _ => false,
    };
    let mut base = 10u32;
    if s.get(i) == Some(&b'0') {
        if matches!(s.get(i + 1), Some(b'x' | b'X'))
            && s.get(i + 2).is_some_and(|c| c.is_ascii_hexdigit())
        {
            base = 16;
            i += 2;
        } else {
            base = 8;
        }
    }
    let start = i;
    let mut v: i128 = 0;
    while let Some(d) = s.get(i).and_then(|&c| (c as char).to_digit(base)) {
        v = (v * i128::from(base) + i128::from(d)).min(i128::from(i64::MAX) + 1);
        i += 1;
    }
    if i == start {
        return (0, 0);
    }
    let v = if neg { -v } else { v };
    (
        v.clamp(i128::from(i64::MIN), i128::from(i64::MAX)) as i64,
        i,
    )
}

/// `atoi`: glibc's `(int) strtol(s, NULL, 10)`.
pub fn atoi(s: &str) -> i32 {
    strtol10(s.as_bytes()).0 as i32
}

/// `strtod`: the longest prefix that is a decimal or hexadecimal floating-point number, `inf`
/// or `nan` (after leading white space); 0 when there is none.
pub fn atof(s: &str) -> f64 {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && is_c_space(b[i]) {
        i += 1;
    }
    let st = i;
    let neg = match b.get(i) {
        Some(b'-') => {
            i += 1;
            true
        }
        Some(b'+') => {
            i += 1;
            false
        }
        _ => false,
    };
    let rest = &s[i..];
    let lower = rest.to_ascii_lowercase();
    let sign = if neg { -1.0 } else { 1.0 };
    if lower.starts_with("inf") {
        return sign * f64::INFINITY;
    }
    if lower.starts_with("nan") {
        return if neg { -f64::NAN } else { f64::NAN };
    }
    if lower.starts_with("0x") {
        return sign * hex_float(&rest.as_bytes()[2..]);
    }
    // Decimal: digits [. digits] [e [sign] digits]
    let mut j = i;
    let digits = |j: &mut usize| {
        let s0 = *j;
        while *j < b.len() && b[*j].is_ascii_digit() {
            *j += 1;
        }
        *j - s0
    };
    let mut n = digits(&mut j);
    if j < b.len() && b[j] == b'.' {
        j += 1;
        n += digits(&mut j);
    }
    if n == 0 {
        return 0.0;
    }
    if j < b.len() && (b[j] == b'e' || b[j] == b'E') {
        let mut k = j + 1;
        if k < b.len() && (b[k] == b'-' || b[k] == b'+') {
            k += 1;
        }
        if digits(&mut k) > 0 {
            j = k;
        }
    }
    s[st..j].parse::<f64>().unwrap_or(0.0)
}

fn hex_float(b: &[u8]) -> f64 {
    let mut mant: f64 = 0.0;
    let mut exp: i64 = 0;
    let mut i = 0;
    let mut any = false;
    while i < b.len() && b[i].is_ascii_hexdigit() {
        mant = mant * 16.0 + f64::from((b[i] as char).to_digit(16).unwrap_or(0));
        i += 1;
        any = true;
    }
    if i < b.len() && b[i] == b'.' {
        i += 1;
        while i < b.len() && b[i].is_ascii_hexdigit() {
            mant = mant * 16.0 + f64::from((b[i] as char).to_digit(16).unwrap_or(0));
            exp -= 4;
            i += 1;
            any = true;
        }
    }
    if !any {
        return 0.0;
    }
    if i < b.len() && (b[i] == b'p' || b[i] == b'P') {
        let (e, used) = strtol10(&b[i + 1..]);
        if used > 0 && !b[i + 1..].first().is_some_and(|c| is_c_space(*c)) {
            exp = exp.saturating_add(e);
        }
    }
    mant * 2f64.powi(exp.clamp(-2000, 2000) as i32)
}

/// `sscanf(s, "%d,%d,%d", ...)`: the three values when all three convert.
pub fn scan3(s: &str) -> Option<(i32, i32, i32)> {
    let b = s.as_bytes();
    let mut at = 0;
    let mut out = [0i32; 3];
    for (k, o) in out.iter_mut().enumerate() {
        if k > 0 {
            if b.get(at) != Some(&b',') {
                return None;
            }
            at += 1;
        }
        let (v, used) = strtol10(&b[at..]);
        if used == 0 {
            return None;
        }
        *o = v as i32;
        at += used;
    }
    Some((out[0], out[1], out[2]))
}

/// C's `(int)` conversion of a double on x86-64 (`cvttsd2si`): out of range and NaN give
/// `INT_MIN`.
pub fn double_to_int(v: f64) -> i32 {
    if v.is_nan() || v >= 2147483648.0 || v <= -2147483649.0 {
        i32::MIN
    } else {
        v as i32
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn printf() {
        let mut s = String::new();
        e(&mut s, 0.0);
        assert_eq!(s, "0.000000e+00");
        s.clear();
        e(&mut s, 0.0123456789);
        assert_eq!(s, "1.234568e-02");
        s.clear();
        e(&mut s, 1.5e120);
        assert_eq!(s, "1.500000e+120");
        assert_eq!(fs(0.125, 2), "0.12");
        assert_eq!(fs(f64::NAN, 1), "nan");
        assert_eq!(fs(-f64::INFINITY, 3), "-inf");
    }

    #[test]
    fn parsers() {
        assert_eq!(atoi(" 12x"), 12);
        assert_eq!(atoi("x"), 0);
        assert_eq!(atoi("99999999999"), 99999999999i64 as i32);
        assert_eq!(atof("2e4"), 20000.0);
        assert_eq!(atof(" .5x"), 0.5);
        assert_eq!(atof("0x10"), 16.0);
        assert_eq!(scan3("1, 2,3x"), Some((1, 2, 3)));
        assert_eq!(scan3("1 ,2,3"), None);
        assert_eq!(double_to_int(3e9), i32::MIN);
        assert_eq!(strtol0(b"0x10"), (16, 4));
        assert_eq!(strtol0(b"010"), (8, 3));
        assert_eq!(strtol0(b"0"), (0, 1));
        assert_eq!(strtol0(b"0x"), (0, 1));
        assert_eq!(strtol0(b"-12,"), (-12, 3));
        assert_eq!(strtol0(b"PAIRED"), (0, 0));
    }
}
