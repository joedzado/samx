//! C `printf` number formats `samtools coverage` uses (glibc behaviour on x86-64).

/// `%.<prec>g` (`%g` is `prec` 6).
pub fn g(v: f64, prec: usize) -> String {
    if v.is_nan() {
        return if v.is_sign_negative() { "-nan" } else { "nan" }.to_string();
    }
    if v.is_infinite() {
        return if v < 0.0 { "-inf" } else { "inf" }.to_string();
    }
    let p = prec.max(1);
    if v == 0.0 {
        return if v.is_sign_negative() { "-0" } else { "0" }.to_string();
    }
    // Exponent after rounding to p significant digits.
    let e_form = format!("{:.*e}", p - 1, v);
    let (mant, exp) = e_form.split_once('e').expect("exponent");
    let x: i32 = exp.parse().expect("exponent value");
    if x < -4 || x >= p as i32 {
        let mant = strip_zeros(mant);
        let sign = if x < 0 { '-' } else { '+' };
        format!("{mant}e{sign}{:02}", x.unsigned_abs())
    } else {
        let decimals = (p as i32 - 1 - x).max(0) as usize;
        strip_zeros(&format!("{v:.decimals$}")).to_string()
    }
}

fn strip_zeros(s: &str) -> &str {
    if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.')
    } else {
        s
    }
}

/// C's `(int)` conversion of a double on x86-64: NaN and out-of-range give `INT_MIN`.
pub fn to_int(v: f64) -> i32 {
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
    fn g_like_printf() {
        assert_eq!(g(100.0, 6), "100");
        assert_eq!(g(33.3333333, 6), "33.3333");
        assert_eq!(g(0.0001234, 6), "0.0001234");
        assert_eq!(g(0.00001234, 6), "1.234e-05");
        assert_eq!(g(1234567.0, 6), "1.23457e+06");
        assert_eq!(g(999999.5, 6), "1e+06");
        assert_eq!(g(37.0, 3), "37");
        assert_eq!(g(36.95, 3), "37");
        assert_eq!(g(-f64::NAN, 3), "-nan");
        assert_eq!(g(12.5, 2), "12");
        assert_eq!(g(0.5, 1), "0.5");
        assert_eq!(to_int(f64::NAN), i32::MIN);
        assert_eq!(to_int(-1.0), -1);
    }
}
