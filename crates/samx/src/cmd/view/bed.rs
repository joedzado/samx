//! BED reading and overlap queries, following samtools `bedidx.c`.

use std::collections::HashMap;

#[derive(Default, Debug)]
struct Intervals {
    /// `(beg, end)`, 0-based half-open, sorted by `(beg, end)`.
    a: Vec<(u64, u64)>,
    /// `max_end[i]` = largest end among `a[..=i]`.
    max_end: Vec<u64>,
}

/// Regions per reference name.
#[derive(Default, Debug)]
pub struct Bed {
    refs: HashMap<Vec<u8>, Intervals>,
    /// Reference names in order of first appearance (stable iteration for region lists).
    order: Vec<Vec<u8>>,
}

fn is_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// Parse one unsigned decimal like `sscanf("%lu")`: skip whitespace, optional sign.
fn scan_u64(s: &[u8], mut i: usize) -> Option<(u64, usize)> {
    while i < s.len() && is_space(s[i]) {
        i += 1;
    }
    let mut neg = false;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
        neg = s[i] == b'-';
        i += 1;
    }
    let st = i;
    let mut v: u64 = 0;
    while i < s.len() && s[i].is_ascii_digit() {
        v = v.wrapping_mul(10).wrapping_add(u64::from(s[i] - b'0'));
        i += 1;
    }
    if i == st {
        return None;
    }
    Some((if neg { v.wrapping_neg() } else { v }, i))
}

/// samtools opens BED files with `gzopen` (`gzdopen(stdin)` for `-`): plain, gzip or BGZF.
fn read_maybe_gz(path: &str) -> std::io::Result<Vec<u8>> {
    use std::io::Read;
    let raw = if path == "-" {
        let mut v = Vec::new();
        std::io::stdin().lock().read_to_end(&mut v)?;
        v
    } else {
        std::fs::read(path)?
    };
    if raw.starts_with(&[0x1f, 0x8b]) {
        let mut out = Vec::new();
        flate2::read::MultiGzDecoder::new(&raw[..]).read_to_end(&mut out)?;
        Ok(out)
    } else {
        Ok(raw)
    }
}

impl Bed {
    /// `bed_read`. On a parse error prints samtools' diagnostic and returns `Err(())`.
    pub fn read(path: &str) -> Result<Bed, std::io::Error> {
        let data = read_maybe_gz(path)?;
        let mut bed = Bed::default();
        let mut line_no = 0u32;
        for raw in data.split(|&b| b == b'\n') {
            let raw = raw.strip_suffix(b"\r").unwrap_or(raw);
            if raw.is_empty() {
                continue;
            }
            line_no += 1;
            let mut i = 0;
            while i < raw.len() && is_space(raw[i]) {
                i += 1;
            }
            if i >= raw.len() || raw[i] == b'#' {
                continue;
            }
            let ref_start = i;
            while i < raw.len() && !is_space(raw[i]) {
                i += 1;
            }
            let name = &raw[ref_start..i];
            let (mut beg, mut end) = (0u64, 0u64);
            let mut num = 0;
            if i < raw.len()
                && let Some((b, j)) = scan_u64(raw, i + 1)
            {
                beg = b;
                num = 1;
                if let Some((e, _)) = scan_u64(raw, j) {
                    end = e;
                    num = 2;
                }
            }
            if num == 1 {
                end = beg;
                beg = beg.wrapping_sub(1);
            }
            if num < 1 || end < beg {
                if name == b"browser" || name == b"track" {
                    continue;
                }
                if num < 1 {
                    eprintln!("[bed_read] Parse error reading \"{path}\" at line {line_no}");
                } else {
                    eprintln!(
                        "[bed_read] Parse error reading \"{path}\" at line {line_no} : end ({end}) must not be less than start ({beg})"
                    );
                }
                return Err(std::io::Error::other("bed parse error"));
            }
            bed.add(name, beg, end);
        }
        bed.finish();
        Ok(bed)
    }

    /// Add an interval (0-based, half-open). Call [`Bed::finish`] before querying.
    pub fn add(&mut self, name: &[u8], beg: u64, end: u64) {
        if !self.refs.contains_key(name) {
            self.order.push(name.to_vec());
        }
        self.refs
            .entry(name.to_vec())
            .or_default()
            .a
            .push((beg, end));
    }

    pub fn finish(&mut self) {
        for iv in self.refs.values_mut() {
            iv.a.sort_unstable();
            let mut m = 0;
            iv.max_end =
                iv.a.iter()
                    .map(|&(_, e)| {
                        m = m.max(e);
                        m
                    })
                    .collect();
        }
    }

    /// `bed_overlap`: does any interval on `chr` overlap `[beg, end)`?
    pub fn overlaps(&self, chr: &[u8], beg: i64, end: i64) -> bool {
        let Some(iv) = self.refs.get(chr) else {
            return false;
        };
        if iv.a.is_empty() || end <= 0 {
            return false;
        }
        let end_u = end as u64;
        // Intervals starting before `end`.
        let n = iv.a.partition_point(|&(b, _)| b < end_u);
        if n == 0 {
            return false;
        }
        // Any of them ending after `beg`?
        beg < 0 || iv.max_end[n - 1] > beg as u64
    }

    /// Each reference name (in order of first appearance) with its intervals, sorted and not
    /// merged (the input of `bed_reglist`).
    pub fn regions(&self) -> impl Iterator<Item = (&[u8], &[(u64, u64)])> {
        self.order
            .iter()
            .map(|n| (n.as_slice(), self.refs[n].a.as_slice()))
    }

    /// All intervals as `(name, beg, end)` merged per reference (`bed_unify`), in the order
    /// references first appeared.
    pub fn merged(&self) -> Vec<(Vec<u8>, u64, u64)> {
        let mut out = Vec::new();
        for name in &self.order {
            let iv = &self.refs[name];
            let mut cur: Option<(u64, u64)> = None;
            for &(b, e) in &iv.a {
                match &mut cur {
                    Some((_, ce)) if *ce >= b => {
                        if *ce < e {
                            *ce = e;
                        }
                    }
                    Some(c) => {
                        out.push((name.clone(), c.0, c.1));
                        cur = Some((b, e));
                    }
                    None => cur = Some((b, e)),
                }
            }
            if let Some(c) = cur {
                out.push((name.clone(), c.0, c.1));
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn overlap() {
        let mut b = Bed::default();
        b.add(b"c", 10, 20);
        b.add(b"c", 5, 100);
        b.add(b"c", 200, 210);
        b.finish();
        assert!(b.overlaps(b"c", 0, 6));
        assert!(!b.overlaps(b"c", 0, 5));
        assert!(b.overlaps(b"c", 50, 51));
        assert!(!b.overlaps(b"c", 100, 150));
        assert!(b.overlaps(b"c", 209, 300));
        assert!(!b.overlaps(b"d", 0, 300));
    }
}
