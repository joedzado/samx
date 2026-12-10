//! The text parsers of samtools 1.25 `bam_markdup.c`: optical-duplicate coordinates from read
//! names (Illumina colon format or `--read-coords` regex), barcodes, the mate's unclipped
//! ends from its `MC` CIGAR string, and the Jenkins one-at-a-time hash.

use regex::bytes::Regex;

/// `BMD_WARNING_MAX`
pub const WARNING_MAX: i64 = 10;

/// `print_error("markdup", …)`
pub fn print_error(msg: &str) {
    // `vprint_error_core` ends every message with a newline, after the caller's own.
    eprintln!("samtools markdup: {msg}");
}

/// Jenkins one-at-a-time hash (`do_hash`).
pub fn do_hash(key: &[u8]) -> u32 {
    let mut h: u32 = 0;
    for &k in key {
        h = h.wrapping_add(k as u32);
        h = h.wrapping_add(h << 10);
        h ^= h >> 6;
    }
    h = h.wrapping_add(h << 3);
    h ^= h >> 11;
    h = h.wrapping_add(h << 15);
    h
}

/// Byte `i` of `s`, NUL past the end.
fn at(s: &[u8], i: usize) -> u8 {
    s.get(i).copied().unwrap_or(0)
}

/// C `strtol(s + v, &end, 10)` with a 64-bit `long`: `(value, end)`; `end == v` when there are
/// no digits.
pub fn strtol(s: &[u8], v: usize) -> (i64, usize) {
    let mut i = v;
    while matches!(at(s, i), b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let mut neg = false;
    if matches!(at(s, i), b'+' | b'-') {
        neg = at(s, i) == b'-';
        i += 1;
    }
    if !at(s, i).is_ascii_digit() {
        return (0, v);
    }
    let mut n: i64 = 0;
    let mut over = false;
    while at(s, i).is_ascii_digit() {
        let d = (at(s, i) - b'0') as i64;
        match n.checked_mul(10).and_then(|x| x.checked_add(d)) {
            Some(x) if !over => n = x,
            _ => over = true,
        }
        i += 1;
    }
    let n = if over {
        if neg { i64::MIN } else { i64::MAX }
    } else if neg {
        -n
    } else {
        n
    };
    (n, i)
}

/// `unclipped_other_start(op, cigar, 1)`: `cigar` is read from offset `c` of `buf` (the MC
/// value inside the record).
pub fn unclipped_other_start(op: i64, buf: &[u8], mut c: usize) -> i64 {
    let mut clipped: i64 = 0;
    while at(buf, c) != 0 && at(buf, c) != b'*' {
        let num = if at(buf, c).is_ascii_digit() {
            let (n, e) = strtol(buf, c);
            c = e;
            n
        } else {
            1
        };
        let ch = at(buf, c);
        if ch == b'S' || ch == b'H' {
            clipped = clipped.wrapping_add(num);
        } else {
            break;
        }
        c += 1;
    }
    op.wrapping_sub(clipped).wrapping_add(1)
}

/// `unclipped_other_end(op, cigar, 1)`. Like htslib, a CIGAR that ends in digits makes the scan
/// step over its NUL and read on into the following record bytes.
pub fn unclipped_other_end(op: i64, buf: &[u8], mut c: usize) -> i64 {
    let mut refpos: i64 = 0;
    let mut skip = true;
    while at(buf, c) != 0 && at(buf, c) != b'*' {
        let num = if at(buf, c).is_ascii_digit() {
            let (n, e) = strtol(buf, c);
            c = e;
            n
        } else {
            1
        };
        match at(buf, c) {
            b'M' | b'D' | b'N' | b'=' | b'X' => {
                refpos = refpos.wrapping_add(num);
                skip = false;
            }
            b'S' | b'H' if !skip => refpos = refpos.wrapping_add(num),
            _ => {}
        }
        c += 1;
        if c > buf.len() {
            break;
        }
    }
    op.wrapping_add(refpos)
}

/// `--read-coords` regex and the capture groups holding x, y and the tile part (0 = none).
pub struct CoordRegex {
    pub re: Regex,
    pub x: usize,
    pub y: usize,
    pub t: usize,
}

/// Coordinates parsed from a read name: x, y and the `[beg, end)` part that must match.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Coords {
    pub x: i64,
    pub y: i64,
    pub beg: usize,
    pub end: usize,
}

fn warn(warnings: &mut i64, msg: impl FnOnce() -> String) {
    *warnings += 1;
    if *warnings <= WARNING_MAX {
        print_error(&msg());
    }
}

/// `get_coordinates_colons`
fn coords_colons(qname: &[u8], warnings: &mut i64) -> Result<Coords, i32> {
    let (mut sep, mut xpos, mut ypos) = (0, 0usize, 0usize);
    for (pos, &ch) in qname.iter().enumerate() {
        if ch == b':' {
            sep += 1;
            match sep {
                2 => xpos = pos + 1,
                3 => ypos = pos + 1,
                4 => {
                    xpos = ypos;
                    ypos = pos + 1;
                }
                5 => xpos = pos + 1,
                6 => ypos = pos + 1,
                _ => {}
            }
        }
    }
    let name = || String::from_utf8_lossy(qname).into_owned();
    if !matches!(sep, 3 | 4 | 6 | 7) {
        warn(warnings, || {
            format!(
                "warning, cannot decipher read name {} for optical duplicate marking.\n",
                name()
            )
        });
        return Err(1);
    }
    let (x, e) = strtol(qname, xpos);
    if e == xpos {
        warn(warnings, || {
            format!("warning, cannot decipher x coordinate in {} .\n", name())
        });
        return Err(1);
    }
    let (y, e) = strtol(qname, ypos);
    if e == ypos {
        warn(warnings, || {
            format!("warning, cannot decipher y coordinate in {} .\n", name())
        });
        return Err(1);
    }
    Ok(Coords {
        x,
        y,
        beg: 0,
        end: xpos,
    })
}

/// `get_coordinates_regex`
fn coords_regex(r: &CoordRegex, qname: &[u8], warnings: &mut i64) -> Result<Coords, i32> {
    let caps = r.re.captures(qname).ok_or(-1)?;
    let span = |k: usize| caps.get(k).map(|m| (m.start(), m.end())).ok_or(-1);
    let (xs, xe) = span(r.x)?;
    let (ys, ye) = span(r.y)?;
    let (beg, end) = if r.t != 0 { span(r.t)? } else { (0, 0) };
    let name = || String::from_utf8_lossy(qname).into_owned();
    let mut num = |s: usize, e: usize, which: char| -> Result<i64, i32> {
        let len = e - s;
        if len > 254 {
            warn(warnings, || {
                format!(
                    "warning, {which} coordinate string longer than allowed qname length in {} ({len} long).\n",
                    name()
                )
            });
            return Err(1);
        }
        // strncpy stops at a NUL; read names have none inside.
        let coord = &qname[s..e];
        let (v, end) = strtol(coord, 0);
        if end == 0 {
            warn(warnings, || {
                format!(
                    "warning, cannot decipher {which} coordinate in {} ({}).\n",
                    name(),
                    String::from_utf8_lossy(coord)
                )
            });
            return Err(1);
        }
        Ok(v)
    };
    let x = num(xs, xe, 'x')?;
    let y = num(ys, ye, 'y')?;
    Ok(Coords { x, y, beg, end })
}

/// `get_coordinates`: `Err` is samtools' nonzero return: 1 for a name it warned about, -1 when
/// the `--read-coords` regex does not match or leaves a group unset (which `markdup` treats as
/// an error while checking duplicate chains).
pub fn coordinates(
    r: Option<&CoordRegex>,
    qname: &[u8],
    warnings: &mut i64,
) -> Result<Coords, i32> {
    match r {
        None => coords_colons(qname, warnings),
        Some(r) => coords_regex(r, qname, warnings),
    }
}

/// The barcode capture (group 1) of `--barcode-name`/`--barcode-rgx` in a read name: `Ok(span)`,
/// `Err(true)` when the regex matched without group 1, `Err(false)` when it did not match.
pub fn barcode_span(re: &Regex, qname: &[u8]) -> Result<(usize, usize), bool> {
    match re.captures(qname) {
        Some(c) => c.get(1).map(|m| (m.start(), m.end())).ok_or(true),
        None => Err(false),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn colon_names() {
        let mut w = 0;
        assert_eq!(
            coordinates(None, b"M1:7:FC:1:1101:2345:6789", &mut w),
            Ok(Coords {
                x: 2345,
                y: 6789,
                beg: 0,
                end: 15
            })
        );
        assert_eq!(
            coordinates(None, b"r:1:12:34", &mut w).map(|c| (c.x, c.y, c.end)),
            Ok((12, 34, 4))
        );
        assert_eq!(coordinates(None, b"plain", &mut w), Err(1));
        assert_eq!(w, 1);
    }

    #[test]
    fn mc_ends() {
        let b = b"5S10M2D3M4H\0";
        assert_eq!(unclipped_other_start(100, b, 0), 96);
        assert_eq!(unclipped_other_end(100, b, 0), 100 + 10 + 2 + 3 + 4);
        assert_eq!(unclipped_other_start(100, b"*\0", 0), 101);
        assert_eq!(do_hash(b""), 0);
    }
}
