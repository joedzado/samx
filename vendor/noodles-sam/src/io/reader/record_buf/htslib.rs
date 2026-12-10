//! samx patch: htslib 1.25 `sam_parse1` (with `aux_parse`, `bam_parse_cigar` and
//! `bam_tag2cigar`) as a check of one SAM record line: whether htslib reads it, with the log
//! lines it writes on the way (`[W::sam_parse1] ...`, `[E::sam_parse1] ...`, ...), in its order.
//!
//! [`check`] runs before noodles parses a line, so every reader that ends in noodles says what
//! htslib says. It builds nothing: noodles still makes the record. The C is followed step by step,
//! reading the line as the NUL-terminated string htslib holds (bytes past the end read as `0`).

use bstr::ByteSlice;

use crate::{Header, samx_log};

/// The line, read as C does: `at(i)` past the end is the terminating NUL.
struct Line<'a> {
    s: &'a [u8],
}

impl Line<'_> {
    #[inline]
    fn at(&self, i: usize) -> u8 {
        self.s.get(i).copied().unwrap_or(0)
    }

    /// `strchr(s + i, c)` (stops at a NUL).
    fn strchr(&self, i: usize, c: u8) -> Option<usize> {
        let rest = self.s.get(i..)?;
        let j = rest.find_byteset([c, 0])?;
        (rest[j] == c).then_some(i + j)
    }

    /// `strlen(s + i)`.
    fn strlen(&self, i: usize) -> usize {
        let rest = self.s.get(i..).unwrap_or(&[]);
        rest.find_byte(0).unwrap_or(rest.len())
    }

    /// The NUL-terminated string at `i`.
    fn cstr(&self, i: usize) -> &[u8] {
        let i = i.min(self.s.len());
        &self.s[i..i + self.strlen(i)]
    }
}

fn log(level: u8, func: &str, msg: &[u8]) {
    let mut line = Vec::with_capacity(func.len() + msg.len() + 6);
    line.extend_from_slice(&[b'[', level, b':', b':']);
    line.extend_from_slice(func.as_bytes());
    line.extend_from_slice(b"] ");
    line.extend_from_slice(msg);
    samx_log::log(&line);
}

fn warn(msg: &[u8]) {
    log(b'W', "sam_parse1", msg);
}

/// `hts_log_error` from `sam_parse1`, then `goto err_ret`.
fn err<T>(msg: &[u8]) -> Result<T, ()> {
    log(b'E', "sam_parse1", msg);
    Err(())
}

/// Signed `char` comparisons (`*q > '\t'`): bytes from 0x80 are negative.
#[inline]
fn sc(b: u8) -> i8 {
    b as i8
}

/// `hts_str2uint`
fn str2uint(l: &Line<'_>, mut v: usize, bits: u32, failed: &mut bool) -> (u64, usize) {
    let limit: u64 = if bits < 64 { (1u64 << bits) - 1 } else { u64::MAX };
    let mut fast: u32 = bits * 1000 / 3322 + 1;
    let mut n: u64 = 0;
    if l.at(v) == b'+' {
        v += 1;
    }
    loop {
        fast -= 1;
        if fast == 0 || !l.at(v).is_ascii_digit() {
            break;
        }
        n = n * 10 + u64::from(l.at(v) - b'0');
        v += 1;
    }
    if l.at(v).is_ascii_digit() && fast == 0 {
        let (d10, m10) = (limit / 10, limit - 10 * (limit / 10));
        while l.at(v).is_ascii_digit() {
            let d = u64::from(l.at(v) - b'0');
            if n < d10 || (n == d10 && d <= m10) {
                n = n * 10 + d;
                v += 1;
            } else {
                while l.at(v).is_ascii_digit() {
                    v += 1;
                }
                n = limit;
                *failed = true;
                break;
            }
        }
    }
    (n, v)
}

/// `hts_str2int`
fn str2int(l: &Line<'_>, mut v: usize, bits: u32, failed: &mut bool) -> (i64, usize) {
    let mut limit: u64 = (1u64 << (bits - 1)) - 1;
    let mut fast: u32 = (bits - 1) * 1000 / 3322 + 1;
    let mut n: u64 = 0;
    let neg = match l.at(v) {
        b'-' => {
            limit += 1;
            v += 1;
            true
        }
        b'+' => {
            v += 1;
            false
        }
        _ => false,
    };
    loop {
        fast -= 1;
        if fast == 0 || !l.at(v).is_ascii_digit() {
            break;
        }
        n = n * 10 + u64::from(l.at(v) - b'0');
        v += 1;
    }
    if l.at(v).is_ascii_digit() && fast == 0 {
        let (d10, m10) = (limit / 10, limit - 10 * (limit / 10));
        while l.at(v).is_ascii_digit() {
            let d = u64::from(l.at(v) - b'0');
            if n < d10 || (n == d10 && d <= m10) {
                n = n * 10 + d;
                v += 1;
            } else {
                while l.at(v).is_ascii_digit() {
                    v += 1;
                }
                n = limit;
                *failed = true;
                break;
            }
        }
    }
    let n = if neg { n.wrapping_neg() as i64 } else { n as i64 };
    (n, v)
}

/// Where C's `strtod` stops (`isspace`, sign, decimal or hex float, `inf`/`infinity`/`nan`);
/// the start when nothing converts.
fn strtod_end(l: &Line<'_>, start: usize) -> usize {
    let mut v = start;
    while matches!(l.at(v), b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        v += 1;
    }
    if matches!(l.at(v), b'+' | b'-') {
        v += 1;
    }
    let word = |v: usize, w: &[u8]| (0..w.len()).all(|k| l.at(v + k).to_ascii_lowercase() == w[k]);
    if word(v, b"inf") {
        return if word(v, b"infinity") { v + 8 } else { v + 3 };
    }
    if word(v, b"nan") {
        let mut e = v + 3;
        if l.at(e) == b'(' {
            let mut k = e + 1;
            while l.at(k).is_ascii_alphanumeric() || l.at(k) == b'_' {
                k += 1;
            }
            if l.at(k) == b')' {
                e = k + 1;
            }
        }
        return e;
    }
    let hex = l.at(v) == b'0' && matches!(l.at(v + 1), b'x' | b'X');
    let is_digit = |c: u8| {
        if hex {
            c.is_ascii_hexdigit()
        } else {
            c.is_ascii_digit()
        }
    };
    let m = if hex { v + 2 } else { v };
    let mut e = m;
    let mut digits = 0;
    while is_digit(l.at(e)) {
        e += 1;
        digits += 1;
    }
    if l.at(e) == b'.' {
        e += 1;
        while is_digit(l.at(e)) {
            e += 1;
            digits += 1;
        }
    }
    if digits == 0 {
        // "0x" with no hex digits reads as the "0".
        return if hex { v + 1 } else { start };
    }
    let exp = if hex { b'p' } else { b'e' };
    if l.at(e).to_ascii_lowercase() == exp {
        let mut k = e + 1;
        if matches!(l.at(k), b'+' | b'-') {
            k += 1;
        }
        if l.at(k).is_ascii_digit() {
            while l.at(k).is_ascii_digit() {
                k += 1;
            }
            e = k;
        }
    }
    e
}

/// `strtoul(v, &end, 0)` from a leading `0`, as `parse_sam_flag` calls it: octal, or hex after
/// `0x`. Returns the value (saturated) and the end.
fn strtoul0(l: &Line<'_>, v: usize) -> (u64, usize) {
    let (base, mut e) = if matches!(l.at(v + 1), b'x' | b'X') && l.at(v + 2).is_ascii_hexdigit() {
        (16, v + 2)
    } else {
        (8, v)
    };
    let mut n: u64 = 0;
    while let Some(d) = (l.at(e) as char).to_digit(base) {
        n = n.saturating_mul(u64::from(base)).saturating_add(u64::from(d));
        e += 1;
    }
    (n, e)
}

/// `bam_cigar_table`
fn cigar_op(c: u8) -> Option<u32> {
    Some(match c {
        b'M' => 0,
        b'I' => 1,
        b'D' => 2,
        b'N' => 3,
        b'S' => 4,
        b'H' => 5,
        b'P' => 6,
        b'=' => 7,
        b'X' => 8,
        b'B' => 9,
        _ => return None,
    })
}

/// `bam_cigar_type(op) & 1` (query) and `& 2` (reference).
fn cigar_lens(ops: &[u32]) -> (i64, i64) {
    let (mut q, mut r) = (0i64, 0i64);
    for &c in ops {
        let len = i64::from(c >> 4);
        match c & 0xf {
            0 | 7 | 8 => {
                q += len;
                r += len;
            }
            1 | 4 => q += len,
            2 | 3 => r += len,
            _ => {}
        }
    }
    (q, r)
}

/// `aux_type2size`
fn aux_type2size(t: u8) -> i32 {
    match t {
        b'A' | b'c' | b'C' => 1,
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        b'd' => 8,
        b'Z' | b'H' | b'B' => i32::from(t),
        _ => 0,
    }
}

/// The first `CG` tag, as `bam_tag2cigar` looks at it.
#[derive(Default)]
struct Cg {
    seen: bool,
    /// `B:I`/`B:i` (as finally typed) with these values.
    vals: Option<Vec<u32>>,
}

/// `skip_to_comma_`
fn skip_to_comma(l: &Line<'_>, mut q: usize) -> usize {
    while sc(l.at(q)) > b'\t' as i8 && l.at(q) != b',' {
        q += 1;
    }
    q
}

/// `sam_parse_B_vals_r`: `Err` once its error is logged, else the end and (for `I`/`i`) the
/// values, when `want` them.
fn b_vals(
    l: &Line<'_>,
    ty: u8,
    input: usize,
    ctr: &mut u32,
    want: bool,
) -> Result<(usize, u8, Vec<u32>), ()> {
    *ctr += 1;
    if *ctr > 2 {
        return Err(log(
            b'E',
            "sam_parse_B_vals_r",
            &[b"Malformed data in B:".as_slice(), &[ty], b" array"].concat(),
        ));
    }
    let size = aux_type2size(ty);
    if size <= 0 || size > 4 {
        return Err(log(
            b'E',
            "sam_parse_B_vals_r",
            &[b"Unrecognized type B:".as_slice(), &[ty]].concat(),
        ));
    }
    let mut q = input;
    let mut overflow = false;
    let mut vals = Vec::new();
    let unsigned_bits = |t: u8| match t {
        b'C' => Some(8),
        b'S' => Some(16),
        b'I' => Some(32),
        _ => None,
    };
    match ty {
        b'c' | b's' | b'i' => {
            let bits = match ty {
                b'c' => 8,
                b's' => 16,
                _ => 32,
            };
            while l.at(q) == b',' {
                let (v, e) = str2int(l, q + 1, bits, &mut overflow);
                q = e;
                if want {
                    vals.push(v as u32);
                }
            }
        }
        b'C' | b'S' | b'I' => {
            let bits = unsigned_bits(ty).unwrap_or(32);
            while l.at(q) == b',' {
                if l.at(q + 1) != b'-' {
                    let (v, e) = str2uint(l, q + 1, bits, &mut overflow);
                    q = e;
                    if want {
                        vals.push(v as u32);
                    }
                } else {
                    overflow = true;
                    q = skip_to_comma(l, q + 1);
                }
            }
        }
        b'f' => {
            while l.at(q) == b',' {
                q = strtod_end(l, q + 1);
            }
        }
        _ => {}
    }
    if l.at(q) != b'\t' && l.at(q) != 0 {
        return Err(log(
            b'E',
            "sam_parse_B_vals_r",
            &[b"Malformed B:".as_slice(), &[ty]].concat(),
        ));
    }
    if !overflow {
        return Ok((q, ty, vals));
    }
    let r = q;
    let mut q = input;
    let mut overflow = false;
    let (mut max, mut min) = (0i64, 0i64);
    while q < r {
        let (val, e) = str2int(l, q + 1, 64, &mut overflow);
        max = max.max(val);
        min = min.min(val);
        q = skip_to_comma(l, e);
    }
    if !overflow {
        let retry = if min < 0 {
            if min >= i64::from(i8::MIN) && max <= i64::from(i8::MAX) {
                Some(b'c')
            } else if min >= i64::from(i16::MIN) && max <= i64::from(i16::MAX) {
                Some(b's')
            } else if min >= i64::from(i32::MIN) && max <= i64::from(i32::MAX) {
                Some(b'i')
            } else {
                None
            }
        } else if max < i64::from(u8::MAX) {
            Some(b'C')
        } else if max <= i64::from(u16::MAX) {
            Some(b'S')
        } else if max <= i64::from(u32::MAX) {
            Some(b'I')
        } else {
            None
        };
        if let Some(t) = retry {
            return b_vals(l, t, input, ctr, want);
        }
    }
    Err(log(
        b'E',
        "sam_parse_B_vals_r",
        b"Numeric value in B array out of allowed range",
    ))
}

/// `aux_parse(start, end, b, 0, NULL)`
fn aux_parse(l: &Line<'_>, start: usize, end: usize, cg: &mut Cg) -> Result<(), ()> {
    let aerr = |m: &[u8]| -> Result<(), ()> { Err(log(b'E', "aux_parse", m)) };
    let mut overflow = false;
    let mut q = start;
    while q < end {
        if end - q < 5 {
            return aerr(b"Incomplete aux field");
        }
        if sc(l.at(q)) < b'!' as i8 || sc(l.at(q + 1)) < b'!' as i8 {
            return aerr(b"invalid aux tag id");
        }
        let is_cg = l.at(q) == b'C' && l.at(q + 1) == b'G' && !cg.seen;
        if is_cg {
            cg.seen = true;
        }
        q += 3;
        let ty = l.at(q);
        q += 2;
        if ty != b'Z' && ty != b'H' && sc(l.at(q)) <= b'\t' as i8 {
            return aerr(b"incomplete aux field");
        }
        match ty {
            b'A' | b'a' | b'c' | b'C' => q += 1,
            b'i' | b'I' => {
                q = if l.at(q) == b'-' {
                    str2int(l, q, 32, &mut overflow).1
                } else {
                    str2uint(l, q, 32, &mut overflow).1
                };
            }
            b'f' | b'd' => q = strtod_end(l, q),
            b'Z' | b'H' => {
                let e = l.strchr(q, b'\t').unwrap_or_else(|| q + l.strlen(q));
                if ty == b'H' && (e - q) & 1 != 0 {
                    return aerr(b"hex field does not have an even number of digits");
                }
                q = e;
            }
            b'B' => {
                let sub = l.at(q);
                q += 1;
                let c = l.at(q);
                if c != 0 && c != b',' && c != b'\t' {
                    return aerr(b"B aux field type not followed by ','");
                }
                let mut ctr = 0;
                let (e, sub, vals) = b_vals(l, sub, q, &mut ctr, is_cg)?;
                q = e;
                if is_cg && matches!(sub, b'I' | b'i') {
                    cg.vals = Some(vals);
                }
            }
            _ => {
                let mut m = b"unrecognized type ".to_vec();
                m.extend_from_slice(&samx_log::strprint(40, Some(b'\''), &[ty]));
                return aerr(&m);
            }
        }
        while sc(l.at(q)) > b'\t' as i8 {
            q += 1;
        }
        q += 1;
    }
    if overflow {
        return aerr(b"numeric value out of allowed range");
    }
    Ok(())
}

/// `HTS_POS_MAX`
const HTS_POS_MAX: i64 = ((i32::MAX as i64) << 32) | i32::MAX as i64;

/// htslib's `sam_parse1` on `line` (without its line end) against `header`: `Ok` when htslib
/// reads it, `Err` once its error is logged. Warnings are logged either way.
pub(crate) fn check(line: &[u8], header: &Header) -> Result<(), ()> {
    let refs = header.reference_sequences();
    sam_parse1(line, refs.len(), &|name| refs.get_index_of(name))
}

/// [`check`] against `n_targets` references, looked up with `name2id` (`bam_name2id`, which
/// also knows `AN` alternative names).
pub fn sam_parse1(
    line: &[u8],
    n_targets: usize,
    name2id: &dyn Fn(&[u8]) -> Option<usize>,
) -> Result<(), ()> {
    let l = Line { s: line };
    let name2id = |name: &[u8]| name2id(name).map_or(-1, |i| i as i64);
    let mut p = 0usize;
    // `_read_token`: the token at `p` up to the next tab (`Err` without one).
    let token = |p: &mut usize| -> Result<(usize, usize), ()> {
        let tab = l.strchr(*p, b'\t').ok_or(())?;
        let q = *p;
        *p = tab + 1;
        Ok((q, tab))
    };
    let mut overflow = false;

    // qname
    let (q, e) = token(&mut p)?;
    if e == q {
        warn(b"empty query name");
    }
    if e - q > 254 {
        return err(b"query name too long");
    }
    let qname = &line[q..e];

    // flag (`parse_sam_flag`)
    let c = l.at(p);
    let flag: u16 = if (b'1'..=b'9').contains(&c) {
        let (v, e) = str2uint(&l, p, 16, &mut overflow);
        p = e;
        v as u16
    } else if c == b'0' {
        if l.at(p + 1) == b'\t' {
            p += 1;
            0
        } else {
            let (v, e) = strtoul0(&l, p);
            p = e;
            if v > 65535 {
                overflow = true;
                65535
            } else {
                v as u16
            }
        }
    } else {
        0
    };
    if l.at(p) != b'\t' {
        return Err(());
    }
    p += 1;

    // chr
    let (q, e) = token(&mut p)?;
    let mut tid: i64 = -1;
    if &line[q..e] != b"*" {
        if n_targets == 0 {
            return err(b"no SQ lines present in the header");
        }
        tid = name2id(&line[q..e]);
        if tid < 0 {
            let mut m = b"unrecognized reference name ".to_vec();
            m.extend_from_slice(&samx_log::strprint(40, Some(b'"'), &line[q..e]));
            m.extend_from_slice(b"; treated as unmapped");
            warn(&m);
        }
    }

    // pos
    let (v, e) = str2uint(&l, p, 62, &mut overflow);
    let pos = v as i64 - 1;
    p = e;
    if l.at(p) != b'\t' {
        return Err(());
    }
    p += 1;
    if pos < 0 && tid >= 0 {
        warn(b"mapped query cannot have zero coordinate; treated as unmapped");
        tid = -1;
    }
    let unmapped = flag & 4 != 0 || tid < 0;

    // mapq
    p = str2uint(&l, p, 8, &mut overflow).1;
    if l.at(p) != b'\t' {
        return Err(());
    }
    p += 1;

    // cigar (`bam_parse_cigar`)
    // The CIGAR as `bam_tag2cigar` and the length checks see it: its first operation, how many,
    // and the query and reference lengths.
    let mut cigar_first: Option<u32> = None;
    let mut n_cigar = 0usize;
    let (mut cigar_qlen, mut cigar_rlen) = (0i64, 0i64);
    let cigreflen: i64;
    if l.at(p) != b'*' {
        // `read_ncigar`
        let mut n = 0usize;
        let mut k = p;
        while l.at(k) != 0 && l.at(k) != b'\t' {
            if !l.at(k).is_ascii_digit() {
                n += 1;
            }
            k += 1;
        }
        if n == 0 {
            log(b'E', "read_ncigar", b"No CIGAR operations");
            return Err(());
        }
        // `parse_cigar`
        for i in 0..n {
            let mut of = false;
            let (len, q) = str2uint(&l, p, 28, &mut of);
            if q == p {
                let mut m = format!("CIGAR length invalid at position {} (", i + 1).into_bytes();
                m.extend_from_slice(l.cstr(p));
                m.push(b')');
                log(b'E', "parse_cigar", &m);
                return Err(());
            }
            if of {
                let mut m = format!("CIGAR length too long at position {} (", i + 1).into_bytes();
                let s = l.cstr(p);
                m.extend_from_slice(&s[..(q - p + 1).min(s.len())]);
                m.push(b')');
                log(b'E', "parse_cigar", &m);
                return Err(());
            }
            let Some(op) = cigar_op(l.at(q)) else {
                log(b'E', "parse_cigar", b"Unrecognized CIGAR operator");
                return Err(());
            };
            p = q + 1;
            let c = ((len as u32) << 4) | op;
            cigar_first.get_or_insert(c);
            n_cigar += 1;
            let (cq, cr) = cigar_lens(&[c]);
            cigar_qlen += cq;
            cigar_rlen += cr;
        }
        if l.at(p) != b'\t' {
            return Err(());
        }
        p += 1;
        let r = if unmapped { 1 } else { cigar_rlen };
        cigreflen = if r == 0 { 1 } else { r };
    } else {
        if !unmapped {
            warn(b"mapped query must have a CIGAR; treated as unmapped");
        }
        token(&mut p)?;
        cigreflen = 1;
    }
    if HTS_POS_MAX - cigreflen <= pos {
        return err(b"read ends beyond highest supported position");
    }

    // mate chr
    let (q, e) = token(&mut p)?;
    let mtid = match &line[q..e] {
        b"=" => tid,
        b"*" => -1,
        name => {
            let m = name2id(name);
            if m < 0 {
                let mut s = b"unrecognized mate reference name ".to_vec();
                s.extend_from_slice(&samx_log::strprint(40, Some(b'"'), name));
                s.extend_from_slice(b"; treated as unmapped");
                warn(&s);
            }
            m
        }
    };

    // mpos
    let (v, e) = str2uint(&l, p, 62, &mut overflow);
    let mpos = v as i64 - 1;
    p = e;
    if l.at(p) != b'\t' {
        return Err(());
    }
    p += 1;
    if mpos < 0 && mtid >= 0 {
        warn(b"mapped mate cannot have zero coordinate; treated as unmapped");
    }

    // tlen
    p = str2int(&l, p, 63, &mut overflow).1;
    if l.at(p) != b'\t' {
        return Err(());
    }
    p += 1;
    if overflow {
        return err(b"number outside allowed range");
    }

    // seq
    let (q, e) = token(&mut p)?;
    let l_qseq = if &line[q..e] != b"*" {
        if e - q > i32::MAX as usize {
            return err(b"read sequence is too long");
        }
        e - q
    } else {
        0
    };

    // qual
    if l.at(p) == b'*' && matches!(l.at(p + 1), b'\t' | 0) {
        p += 2;
    } else {
        if line.len() - p < l_qseq || !matches!(l.at(p + l_qseq), b'\t' | 0) {
            return err(b"SEQ and QUAL are of different length");
        }
        // `COPY_MINUS_N`: a byte minus 33 with its top bit set.
        if line[p..p + l_qseq].iter().any(|&b| !(33..=160).contains(&b)) {
            return err(b"invalid QUAL character");
        }
        p += l_qseq + 1;
    }

    // aux
    let mut cg = Cg::default();
    aux_parse(&l, p, line.len(), &mut cg)?;

    // `bam_tag2cigar(b, 1, 1)`
    let fake = (l_qseq as u32) << 4 | 4;
    if let Some(vals) = cg.vals
        && cigar_first == Some(fake)
        && tid >= 0
        && pos >= 0
        && vals.len() >= n_cigar
        && vals.len() < 1 << 29
    {
        let mut m = qname.to_vec();
        m.extend_from_slice(format!(" encodes a CIGAR with {} operators at the CG tag", vals.len()).as_bytes());
        log(b'W', "bam_tag2cigar", &m);
        if l_qseq > 0 && !vals.is_empty() && cigar_lens(&vals).0 != l_qseq as i64 {
            log(b'E', "bam_tag2cigar", b"CIGAR and query sequence are of different length");
            return Err(());
        }
        return Ok(());
    }
    if l_qseq > 0 && n_cigar > 0 && cigar_qlen != l_qseq as i64 {
        return err(b"CIGAR and query sequence are of different length");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn str2uint_limits() {
        let l = Line { s: b"255\t256\t" };
        let mut f = false;
        assert_eq!(str2uint(&l, 0, 8, &mut f), (255, 3));
        assert!(!f);
        assert_eq!(str2uint(&l, 4, 8, &mut f), (255, 7));
        assert!(f);
    }

    #[test]
    fn str2int_neg() {
        let l = Line { s: b"-128,-129" };
        let mut f = false;
        assert_eq!(str2int(&l, 0, 8, &mut f), (-128, 4));
        assert!(!f);
        assert_eq!(str2int(&l, 5, 8, &mut f).0, -128);
        assert!(f);
    }
}
