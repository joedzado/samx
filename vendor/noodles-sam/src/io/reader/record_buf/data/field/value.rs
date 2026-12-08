//! SAM record buf data field value reader.

pub mod array;

use std::{error, fmt};

use self::array::parse_array;
use crate::alignment::{record::data::field::Type, record_buf::data::field::Value};

/// An error when a raw SAM record data field value fails to parse.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum ParseError {
    /// Unexpected EOF.
    UnexpectedEof,
    /// The type is invalid.
    InvalidType(Type),
    /// The character is invalid.
    InvalidCharacter,
    /// The integer is invalid.
    InvalidInteger(lexical_core::Error),
    /// The integer value is invalid.
    InvalidIntegerValue,
    /// The float is invalid.
    InvalidFloat(lexical_core::Error),
    /// The string is invalid.
    InvalidString,
    /// The hex is invalid.
    InvalidHex,
    /// The array is invalid.
    InvalidArray(array::ParseError),
}

impl error::Error for ParseError {
    fn source(&self) -> Option<&(dyn error::Error + 'static)> {
        match self {
            Self::InvalidInteger(e) => Some(e),
            Self::InvalidFloat(e) => Some(e),
            Self::InvalidArray(e) => Some(e),
            _ => None,
        }
    }
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnexpectedEof => write!(f, "unexpected EOF"),
            Self::InvalidType(actual) => write!(
                f,
                "invalid type: expected {{Character, Int32, Float, String, Hex, Array}}, got {actual:?}"
            ),
            Self::InvalidCharacter => write!(f, "invalid character"),
            Self::InvalidInteger(_) => write!(f, "invalid integer"),
            Self::InvalidIntegerValue => write!(f, "invalid integer value"),
            Self::InvalidFloat(_) => write!(f, "invalid float"),
            Self::InvalidString => write!(f, "invalid string"),
            Self::InvalidHex => write!(f, "invalid hex"),
            Self::InvalidArray(_) => write!(f, "invalid array"),
        }
    }
}

/// `last`: the field ends the line (samx patch, see the junk check below).
pub(super) fn parse_value(src: &mut &[u8], ty: Type, last: bool) -> Result<Value, ParseError> {
    // samx patch: htslib `aux_parse` fails a value that is empty or starts with a byte <= '\t'
    // as a (signed) `char`, so also any byte >= 0x80 ("incomplete aux field"), except for `Z`
    // and `H`.
    if !matches!(ty, Type::String | Type::Hex) && src.first().is_none_or(|&b| stops_skip(b)) {
        return Err(ParseError::UnexpectedEof);
    }
    let (value, used) = match ty {
        Type::Character => (Value::Character(src[0]), 1),
        Type::Int32 => parse_int(src)?,
        Type::Float => {
            let (v, used) = strtod(src);
            (Value::Float(v as f32), used)
        }
        // samx patch: htslib stores `strtod`'s double as is.
        Type::Double => {
            let (v, used) = strtod(src);
            (Value::Double(v), used)
        }
        Type::String => return parse_string(src),
        Type::Hex => return parse_hex(src),
        Type::Array => {
            return parse_array(src)
                .map(Value::Array)
                .map_err(ParseError::InvalidArray);
        }
        _ => return Err(ParseError::InvalidType(ty)),
    };
    // samx patch: htslib skips the rest of the field (`while (*q > '\t') q++`), then one more
    // byte, and reads the next field from there. A byte that ends that skip early (<= '\t' as a
    // signed `char`) is harmless as the very last byte of the line (the skip ends the line);
    // elsewhere htslib parses the rest of the line from the middle of the field, which fails on
    // any line samx can tell apart; fail it here.
    if let Some(k) = src[used..].iter().position(|&b| stops_skip(b))
        && !(last && used + k + 1 == src.len())
    {
        return Err(ParseError::InvalidCharacter);
    }
    Ok(value)
}

/// `*q <= '\t'` with a signed `char`: control bytes up to tab, and every byte >= 0x80.
fn stops_skip(b: u8) -> bool {
    (b as i8) <= b'\t' as i8
}

// samx patch: htslib `aux_parse` reads an integer like `hts_str2int` (after `-`) or
// `hts_str2uint` (otherwise, after an optional `+`): the leading digits, none meaning 0. A value
// outside 32 bits fails ("numeric value out of allowed range"). A value read after `-` is
// stored as `c`/`s`/`i`, any other as `C`/`S`/`I`. Returns the value and the bytes read.
fn parse_int(src: &[u8]) -> Result<(Value, usize), ParseError> {
    let (neg, sign_len) = match src.first() {
        Some(b'-') => (true, 1),
        Some(b'+') => (false, 1),
        _ => (false, 0),
    };
    let limit: u64 = if neg { 1 << 31 } else { u64::from(u32::MAX) };
    let digits = src[sign_len..].iter().take_while(|d| d.is_ascii_digit());
    let mut n: u64 = 0;
    let mut used = sign_len;
    for &d in digits {
        n = n * 10 + u64::from(d - b'0');
        if n > limit {
            return Err(ParseError::InvalidIntegerValue);
        }
        used += 1;
    }
    let value = if neg {
        let x = -(n as i64);
        if x >= i64::from(i8::MIN) {
            Value::Int8(x as i8)
        } else if x >= i64::from(i16::MIN) {
            Value::Int16(x as i16)
        } else {
            Value::Int32(x as i32)
        }
    } else if n <= u64::from(u8::MAX) {
        Value::UInt8(n as u8)
    } else if n <= u64::from(u16::MAX) {
        Value::UInt16(n as u16)
    } else {
        Value::UInt32(n as u32)
    };
    Ok((value, used))
}

/// glibc `strtod` in the C locale: the value of the longest prefix it converts (leading white
/// space, an optional sign, then a decimal or hexadecimal number, `inf`/`infinity` or
/// `nan`/`nan(...)`, case-insensitive), and the bytes read. `(0.0, 0)` when nothing converts.
pub(crate) fn strtod(src: &[u8]) -> (f64, usize) {
    let ws = src
        .iter()
        .take_while(|&&b| matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r'))
        .count();
    let (neg, sign_len) = match src.get(ws) {
        Some(b'-') => (true, 1),
        Some(b'+') => (false, 1),
        _ => (false, 0),
    };
    let at = ws + sign_len;
    let body = &src[at..];
    let sign = |v: f64| if neg { -v } else { v };
    let starts = |word: &[u8]| {
        body.len() >= word.len() && body[..word.len()].eq_ignore_ascii_case(word)
    };
    if starts(b"inf") {
        let n = if starts(b"infinity") { 8 } else { 3 };
        return (sign(f64::INFINITY), at + n);
    }
    if starts(b"nan") {
        let mut n = 3;
        if body.get(3) == Some(&b'(') {
            let inner = body[4..]
                .iter()
                .take_while(|b| b.is_ascii_alphanumeric() || **b == b'_')
                .count();
            if body.get(4 + inner) == Some(&b')') {
                n = 5 + inner;
            }
        }
        return (sign(f64::NAN), at + n);
    }
    if starts(b"0x") {
        return match hex_float(&body[2..]) {
            Some((v, n)) => (sign(v), at + 2 + n),
            // "0x" without a hex digit after it: the "0" converts.
            None => (sign(0.0), at + 1),
        };
    }
    // digits [. digits] [(e|E) [sign] digits], with a digit in the mantissa.
    let digits = |from: usize| {
        body.get(from..)
            .map_or(0, |s| s.iter().take_while(|b| b.is_ascii_digit()).count())
    };
    let int = digits(0);
    let mut end = int;
    if body.get(end) == Some(&b'.') {
        let frac = digits(end + 1);
        if int + frac > 0 {
            end += 1 + frac;
        }
    }
    if end == 0 {
        return (0.0, 0);
    }
    if matches!(body.get(end), Some(b'e' | b'E')) {
        let mut e = end + 1;
        if matches!(body.get(e), Some(b'+' | b'-')) {
            e += 1;
        }
        let n = digits(e);
        if n > 0 {
            end = e + n;
        }
    }
    let text = std::str::from_utf8(&body[..end]).unwrap_or("0");
    (sign(text.parse::<f64>().unwrap_or(0.0)), at + end)
}

/// A hexadecimal float after its `0x`: hex digits with an optional `.`, then an optional binary
/// exponent (`p`/`P`, decimal). The value and the bytes read; `None` without a hex digit.
fn hex_float(s: &[u8]) -> Option<(f64, usize)> {
    let mut mant: u64 = 0;
    let mut exp: i64 = 0;
    let mut seen = false;
    let mut point = false;
    let mut i = 0;
    while i < s.len() {
        let c = s[i];
        if c == b'.' && !point {
            point = true;
        } else if let Some(d) = char::from(c).to_digit(16) {
            seen = true;
            if mant >> 60 == 0 {
                mant = mant << 4 | u64::from(d);
                if point {
                    exp -= 4;
                }
            } else if !point {
                // Digits beyond 64 bits of precision only scale the value.
                exp += 4;
            }
        } else {
            break;
        }
        i += 1;
    }
    if !seen {
        return None;
    }
    if matches!(s.get(i), Some(b'p' | b'P')) {
        let mut j = i + 1;
        let neg = match s.get(j) {
            Some(b'-') => {
                j += 1;
                true
            }
            Some(b'+') => {
                j += 1;
                false
            }
            _ => false,
        };
        let n = s[j..].iter().take_while(|b| b.is_ascii_digit()).count();
        if n > 0 {
            let e = s[j..j + n]
                .iter()
                .fold(0i64, |a, &d| (a * 10 + i64::from(d - b'0')).min(1 << 20));
            exp += if neg { -e } else { e };
            i = j + n;
        }
    }
    if mant == 0 {
        return Some((0.0, i));
    }
    let mut v = mant as f64;
    let mut e = exp.clamp(-4000, 4000);
    while e != 0 {
        let step = e.clamp(-1000, 1000);
        v *= 2f64.powi(step as i32);
        e -= step;
    }
    Some((v, i))
}

// samx patch: htslib `aux_parse` copies a `Z` value as it is (any bytes but a tab).
fn parse_string(src: &[u8]) -> Result<Value, ParseError> {
    Ok(Value::String(src.into()))
}

fn parse_hex(src: &[u8]) -> Result<Value, ParseError> {
    fn is_even(n: usize) -> bool {
        n.is_multiple_of(2)
    }

    fn is_upper_ascii_hexdigit(n: u8) -> bool {
        matches!(n, b'0'..=b'9' | b'A'..=b'F')
    }

    // samx patch: htslib (sam_parse1) only requires an even number of characters.
    let _ = is_upper_ascii_hexdigit;
    if is_even(src.len()) {
        Ok(Value::Hex(src.into()))
    } else {
        Err(ParseError::InvalidHex)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_get_value() {
        use crate::alignment::record_buf::data::field::value::Array;

        fn t(mut src: &[u8], ty: Type, expected: Value) {
            assert_eq!(parse_value(&mut src, ty, false), Ok(expected));
        }
        fn bad(mut src: &[u8], ty: Type) {
            assert!(parse_value(&mut src, ty, false).is_err(), "{src:?}");
        }

        // As htslib `aux_parse` reads them (samx patch).
        t(b"n", Type::Character, Value::Character(b'n'));
        t(b"ndls", Type::Character, Value::Character(b'n'));
        bad(b"", Type::Character);
        bad(b"\xc3\xa9", Type::Character);

        t(b"0", Type::Int32, Value::UInt8(0));
        t(b"ndls", Type::Int32, Value::UInt8(0));
        t(b"12abc", Type::Int32, Value::UInt8(12));
        t(b"+7", Type::Int32, Value::UInt8(7));
        t(b"-", Type::Int32, Value::Int8(0));
        t(b"-0", Type::Int32, Value::Int8(0));
        t(b"-200x", Type::Int32, Value::Int16(-200));
        t(b"70000", Type::Int32, Value::UInt32(70000));
        t(b"4294967295", Type::Int32, Value::UInt32(u32::MAX));
        t(b"-2147483648", Type::Int32, Value::Int32(i32::MIN));
        t(b"3.9", Type::Int32, Value::UInt8(3));
        bad(b"", Type::Int32);
        bad(b"4294967296", Type::Int32);
        bad(b"-2147483649", Type::Int32);
        bad(b"5\xc3\xa9", Type::Int32);

        t(b"0", Type::Float, Value::Float(0.0));
        t(b"ndls", Type::Float, Value::Float(0.0));
        t(b"1.5x", Type::Float, Value::Float(1.5));
        t(b"-2e3q", Type::Float, Value::Float(-2000.0));
        t(b" 4.", Type::Float, Value::Float(4.0));
        t(b".25", Type::Float, Value::Float(0.25));
        t(b"0x1p3", Type::Float, Value::Float(8.0));
        t(b"0x.8", Type::Float, Value::Float(0.5));
        t(b"INFINITY", Type::Float, Value::Float(f32::INFINITY));
        t(b"1e400", Type::Float, Value::Float(f32::INFINITY));
        bad(b"", Type::Float);

        t(b"1.5", Type::Double, Value::Double(1.5));
        t(b"1e300x", Type::Double, Value::Double(1e300));
        t(b"0x1.8p1", Type::Double, Value::Double(3.0));
        t(b"-inf", Type::Double, Value::Double(f64::NEG_INFINITY));
        bad(b"", Type::Double);

        t(b"", Type::String, Value::from(""));
        t(b" ", Type::String, Value::from(" "));
        t(b"ndls", Type::String, Value::from("ndls"));
        t(
            &[0xf0, 0x9f, 0x8d, 0x9c],
            Type::String,
            Value::String(vec![0xf0, 0x9f, 0x8d, 0x9c].into()),
        );

        t(b"CAFE", Type::Hex, Value::Hex(b"CAFE".into()));
        t(b"cafe", Type::Hex, Value::Hex(b"cafe".into()));
        bad(b"CAFE0", Type::Hex);

        t(b"C,0", Type::Array, Value::Array(Array::UInt8(vec![0])));
    }
}

