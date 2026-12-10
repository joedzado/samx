//! C helpers for `mpileup` and `bedcov`: `strtol`, htslib's `bam_str2flag`, `kputw` and
//! `kputd` (htslib's own `%g`-like float formatting). `strtol` and `bam_str2flag` are the same
//! as `samx view`'s (`cmd/view/util.rs`), which keeps them private.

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

/// "00".."99", two digits per entry.
const DIGITS2: &[u8; 200] = b"0001020304050607080910111213141516171819\
2021222324252627282930313233343536373839\
4041424344454647484950515253545556575859\
6061626364656667686970717273747576777879\
8081828384858687888990919293949596979899";

/// `kputw` / `kputll`: a decimal integer.
#[inline]
pub fn kputw(v: i64, out: &mut Vec<u8>) {
    if (0..10).contains(&v) {
        out.push(b'0' + v as u8);
        return;
    }
    let mut buf = [0u8; 20];
    let mut i = buf.len();
    let mut u = v.unsigned_abs();
    while u >= 100 {
        let d = (u % 100) as usize * 2;
        u /= 100;
        i -= 2;
        buf[i..i + 2].copy_from_slice(&DIGITS2[d..d + 2]);
    }
    if u >= 10 {
        let d = u as usize * 2;
        i -= 2;
        buf[i..i + 2].copy_from_slice(&DIGITS2[d..d + 2]);
    } else {
        i -= 1;
        buf[i] = b'0' + u as u8;
    }
    if v < 0 {
        out.push(b'-');
    }
    out.extend_from_slice(&buf[i..]);
}

/// htslib `kputd`: six significant digits like `%g`, computed its own way for 0.0001..=999999
/// (`%g` for the rest).
pub fn kputd(d: f64, out: &mut Vec<u8>) {
    if d == 0.0 {
        out.extend_from_slice(if d.is_sign_negative() { b"-0" } else { b"0" });
        return;
    }
    let mut d = d;
    if d < 0.0 {
        out.push(b'-');
        d = -d;
    }
    if !(0.0001..=999999.0).contains(&d) {
        samx_core::format::format_g(d, out);
        return;
    }
    let mut buf = [0u8; 21];
    let mut cp: usize = 20;
    let (i, sub) = if d < 0.001 {
        ((d * 1e9).round_ties_even(), 1)
    } else if d < 0.01 {
        ((d * 1e8).round_ties_even(), 2)
    } else if d < 0.1 {
        ((d * 1e7).round_ties_even(), 3)
    } else if d < 1.0 {
        ((d * 1e6).round_ties_even(), 4)
    } else if d < 10.0 {
        ((d * 1e5).round_ties_even(), 5)
    } else if d < 100.0 {
        ((d * 1e4).round_ties_even(), 6)
    } else if d < 1000.0 {
        ((d * 1e3).round_ties_even(), 7)
    } else if d < 10000.0 {
        ((d * 1e2).round_ties_even(), 8)
    } else if d < 100000.0 {
        ((d * 1e1).round_ties_even(), 9)
    } else {
        (d.round_ties_even(), 10)
    };
    cp -= sub;
    let mut i = i as u32;
    // Three digit pairs, but only two divisions: `i` keeps the top pair, so a carry into a 7th
    // digit (9.9999999 is 1000000) shows as `i >= 100`.
    for k in 0..3 {
        let two = i % 100;
        cp -= 2;
        buf[cp] = b'0' + (two / 10) as u8;
        buf[cp + 1] = b'0' + (two % 10) as u8;
        if k < 2 {
            i /= 100;
        }
    }
    if i >= 100 {
        cp -= 1;
        buf[cp] = b'0' + (i / 100) as u8;
    }
    let mut p = 20 - cp;
    let mut ep;
    if p <= 10 {
        ep = cp + 5;
        while p < 10 {
            cp -= 1;
            buf[cp] = b'0';
            p += 1;
        }
        cp -= 1;
        buf[cp] = b'.';
        cp -= 1;
        buf[cp] = b'0';
    } else {
        cp -= 1;
        let mut xp = cp;
        ep = cp + 6;
        while p > 10 {
            buf[xp] = buf[xp + 1];
            xp += 1;
            p -= 1;
        }
        buf[xp] = b'.';
    }
    while buf[ep] == b'0' && ep > cp {
        ep -= 1;
    }
    if buf[ep] != 0 && buf[ep] != b'.' {
        ep += 1;
    }
    out.extend_from_slice(&buf[cp..ep]);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kputw_matches_display() {
        let mut vals = vec![
            i64::MIN,
            i64::MIN + 1,
            i64::MAX,
            -1,
            -9,
            -10,
            -99,
            -100,
            -101,
        ];
        let mut p = 1i64;
        while p <= 1_000_000_000_000_000_000 {
            vals.extend([p - 1, p, p + 1]);
            // 10^18 is the last power of ten in i64: stop there instead of overflowing.
            let Some(next) = p.checked_mul(10) else { break };
            p = next;
        }
        vals.extend(0..1000);
        for v in vals {
            let mut o = b"x".to_vec();
            kputw(v, &mut o);
            assert_eq!(String::from_utf8(o).unwrap(), format!("x{v}"));
        }
    }

    fn d(v: f64) -> String {
        let mut o = Vec::new();
        kputd(v, &mut o);
        String::from_utf8(o).unwrap()
    }

    #[test]
    fn kputd_matches_htslib() {
        assert_eq!(d(0.0), "0");
        assert_eq!(d(1.0), "1");
        assert_eq!(d(1.5), "1.5");
        assert_eq!(d(-2.25), "-2.25");
        assert_eq!(d(1.23456789), "1.23457");
        assert_eq!(d(9.9999999), "10");
        assert_eq!(d(0.009999999), "0.01");
        assert_eq!(d(999999.0), "999999");
        assert_eq!(d(123.001), "123.001");
        assert_eq!(d(0.00123), "0.00123");
        assert_eq!(d(123456.0), "123456");
        assert_eq!(d(1e7), "1e+07");
        assert_eq!(d(1e-5), "1e-05");
    }
}
