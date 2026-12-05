//! SAM text straight from a raw BAM record: htslib `sam_format1_append` and `sam_format_aux1`,
//! without decoding the record first.

use std::io;

use crate::sort::record::{RawRecord, le_i32, le_u32};

/// `seq_nt16_str`
const NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
/// `BAM_CIGAR_STR` followed by htslib's `??????` for op codes 10-15.
const CIGAR_CHARS: &[u8; 16] = b"MIDNSHP=XB??????";

/// The two bases of every sequence byte, as text.
static NT16_PAIRS: [[u8; 2]; 256] = {
    let mut t = [[0u8; 2]; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = [NT16[i >> 4], NT16[i & 15]];
        i += 1;
    }
    t
};

/// One- and two-digit values (most tag values, MAPQ, CIGAR lengths) inline; longer ones call
/// [`push_u64_long`].
#[inline(always)]
pub(crate) fn push_u64(out: &mut Vec<u8>, v: u64) {
    if v < 10 {
        out.push(b'0' + v as u8);
    } else if v < 100 {
        out.extend_from_slice(&DIGIT_PAIRS[v as usize]);
    } else {
        push_u64_long(out, v);
    }
}

#[inline(never)]
fn push_u64_long(out: &mut Vec<u8>, mut v: u64) {
    // Digits are written straight into the spare capacity, last pair first (no temporary
    // buffer, no `memcpy` call per number).
    let n = v.ilog10() as usize + 1;
    out.reserve(n);
    let len = out.len();
    let digits = &mut out.spare_capacity_mut()[..n];
    let mut i = n;
    while v >= 100 {
        let d = DIGIT_PAIRS[(v % 100) as usize];
        v /= 100;
        i -= 2;
        digits[i].write(d[0]);
        digits[i + 1].write(d[1]);
    }
    if v >= 10 {
        let d = DIGIT_PAIRS[v as usize];
        digits[0].write(d[0]);
        digits[1].write(d[1]);
    } else {
        digits[0].write(b'0' + v as u8);
    }
    // SAFETY: the loop above wrote all `n` bytes after `len` (pairs down to index 2 or 1, then
    // the leading one or two digits), and `reserve(n)` made room for them.
    unsafe { out.set_len(len + n) };
}

/// "00" to "99".
static DIGIT_PAIRS: [[u8; 2]; 100] = {
    let mut t = [[0u8; 2]; 100];
    let mut i = 0;
    while i < 100 {
        t[i] = [b'0' + (i / 10) as u8, b'0' + (i % 10) as u8];
        i += 1;
    }
    t
};

#[inline]
pub(crate) fn push_i64(out: &mut Vec<u8>, v: i64) {
    if v < 0 {
        out.push(b'-');
    }
    push_u64(out, v.unsigned_abs());
}

/// Append the record's sequence as text (`seq_nt16_str` per base).
pub fn push_seq(rec: &[u8], out: &mut Vec<u8>) {
    let l_seq = rec.l_seq();
    let seq_at = 32 + rec.l_read_name() + 4 * rec.n_cigar();
    let seq = &rec[seq_at..seq_at + l_seq.div_ceil(2)];
    let start = out.len();
    out.resize(start + l_seq, 0);
    let (pairs, rest) = out[start..].as_chunks_mut::<2>();
    for (d, &b) in pairs.iter_mut().zip(seq) {
        *d = NT16_PAIRS[b as usize];
    }
    if let [last] = rest {
        *last = NT16[(seq[l_seq / 2] >> 4) as usize];
    }
}

/// Corrupted aux data (`sam_format1` fails with `EINVAL` after logging).
fn bad_aux(rec: &[u8]) -> io::Error {
    eprintln!(
        "[E::sam_format1_append] Corrupted aux data for read {} flag {}",
        String::from_utf8_lossy(rec.qname()),
        rec.flag()
    );
    io::Error::from_raw_os_error(22)
}

/// Append one SAM line (with `\n`) for the raw record `rec` (the bytes after `block_size`, as
/// `from_bam_block` leaves them). `names` are the reference names by id.
pub fn format_record<N: AsRef<[u8]>>(
    names: &[N],
    rec: &[u8],
    out: &mut Vec<u8>,
) -> io::Result<()> {
    let l_read_name = rec.l_read_name();
    // `l_qname - 1 - l_extranul` bytes: htslib's `l_extranul` is only its own alignment
    // padding, so this is the stored name without its last byte (NULs before it are printed).
    out.extend_from_slice(&rec[32..32 + l_read_name.saturating_sub(1)]);
    out.push(b'\t');
    push_u64(out, u64::from(rec.flag()));
    out.push(b'\t');
    let tid = rec.tid();
    let ref_name = |id: i32| -> io::Result<&[u8]> {
        names
            .get(id as usize)
            .map(AsRef::as_ref)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "reference id out of range"))
    };
    if tid >= 0 {
        out.extend_from_slice(ref_name(tid)?);
    } else {
        out.push(b'*');
    }
    out.push(b'\t');
    push_i64(out, i64::from(rec.pos()) + 1);
    out.push(b'\t');
    push_u64(out, u64::from(rec[9]));
    out.push(b'\t');
    let n_cigar = rec.n_cigar();
    let (cigar, aux) = super::mem_view(rec);
    if !cigar.is_empty() {
        for c in cigar.as_chunks::<4>().0 {
            let c = u32::from_le_bytes(*c);
            push_u64(out, u64::from(c >> 4));
            out.push(CIGAR_CHARS[(c & 0xf) as usize]);
        }
    } else {
        out.push(b'*');
    }
    out.push(b'\t');
    let mtid = rec.mtid();
    if mtid < 0 {
        out.push(b'*');
    } else if mtid == tid {
        out.push(b'=');
    } else {
        out.extend_from_slice(ref_name(mtid)?);
    }
    out.push(b'\t');
    push_i64(out, i64::from(rec.mpos()) + 1);
    out.push(b'\t');
    push_i64(out, i64::from(le_i32(&rec[28..])));
    out.push(b'\t');
    let l_seq = rec.l_seq();
    let seq_at = 32 + l_read_name + 4 * n_cigar;
    let qual_at = seq_at + l_seq.div_ceil(2);
    if l_seq > 0 {
        out.reserve(2 * l_seq + 2);
        push_seq(rec, out);
        out.push(b'\t');
        let qual = &rec[qual_at..qual_at + l_seq];
        if qual[0] == 0xff {
            out.push(b'*');
        } else {
            out.extend(qual.iter().map(|&q| q.wrapping_add(33)));
        }
    } else {
        out.extend_from_slice(b"*\t*");
    }
    let mut s = 0;
    while aux.len() - s >= 4 {
        out.push(b'\t');
        s = format_aux1(aux, s, out).ok_or_else(|| bad_aux(rec))?;
    }
    out.push(b'\n');
    Ok(())
}

/// `sam_format_aux1` for the field at `aux[s..]` (tag, type, value); returns the index after it
/// (`None` for corrupted data). `aux` must hold at least 4 bytes from `s` (htslib's loop test).
pub fn format_aux1(aux: &[u8], s: usize, out: &mut Vec<u8>) -> Option<usize> {
    let end = aux.len();
    out.extend_from_slice(&aux[s..s + 2]);
    out.push(b':');
    let ty = aux[s + 2];
    let mut p = s + 3;
    let need = |p: usize, n: usize| (end - p >= n).then_some(());
    match ty {
        b'C' => {
            out.extend_from_slice(b"i:");
            push_u64(out, u64::from(aux[p]));
            p += 1;
        }
        b'c' => {
            out.extend_from_slice(b"i:");
            push_i64(out, i64::from(aux[p] as i8));
            p += 1;
        }
        b'S' | b's' => {
            need(p, 2)?;
            let v = u16::from_le_bytes([aux[p], aux[p + 1]]);
            out.extend_from_slice(b"i:");
            if ty == b'S' {
                push_u64(out, u64::from(v));
            } else {
                push_i64(out, i64::from(v as i16));
            }
            p += 2;
        }
        b'I' | b'i' => {
            need(p, 4)?;
            let v = le_u32(&aux[p..]);
            out.extend_from_slice(b"i:");
            if ty == b'I' {
                push_u64(out, u64::from(v));
            } else {
                push_i64(out, i64::from(v as i32));
            }
            p += 4;
        }
        b'A' => {
            out.extend_from_slice(b"A:");
            out.push(aux[p]);
            p += 1;
        }
        b'f' => {
            need(p, 4)?;
            out.extend_from_slice(b"f:");
            crate::format::format_g(f64::from(f32::from_bits(le_u32(&aux[p..]))), out);
            p += 4;
        }
        b'd' => {
            need(p, 8)?;
            let mut b = [0u8; 8];
            b.copy_from_slice(&aux[p..p + 8]);
            out.extend_from_slice(b"d:");
            crate::format::format_g(f64::from_le_bytes(b), out);
            p += 8;
        }
        b'Z' | b'H' => {
            out.push(ty);
            out.push(b':');
            let z = aux[p..].iter().position(|&b| b == 0)?;
            out.extend_from_slice(&aux[p..p + z]);
            p += z + 1;
        }
        b'B' => {
            let sub = aux[p];
            p += 1;
            let size = match sub {
                b'A' | b'c' | b'C' => 1,
                b's' | b'S' => 2,
                b'i' | b'I' | b'f' => 4,
                _ => 0,
            };
            if size == 0 || end - p < 4 {
                return None;
            }
            let n = le_u32(&aux[p..]) as usize;
            p += 4;
            if (end - p) / size < n {
                return None;
            }
            out.extend_from_slice(b"B:");
            out.push(sub);
            let vals = &aux[p..p + n * size];
            match sub {
                b'c' => vals.iter().for_each(|&v| {
                    out.push(b',');
                    push_i64(out, i64::from(v as i8));
                }),
                b'C' => vals.iter().for_each(|&v| {
                    out.push(b',');
                    push_u64(out, u64::from(v));
                }),
                b's' => vals.as_chunks::<2>().0.iter().for_each(|v| {
                    out.push(b',');
                    push_i64(out, i64::from(i16::from_le_bytes(*v)));
                }),
                b'S' => vals.as_chunks::<2>().0.iter().for_each(|v| {
                    out.push(b',');
                    push_u64(out, u64::from(u16::from_le_bytes(*v)));
                }),
                b'i' => vals.as_chunks::<4>().0.iter().for_each(|v| {
                    out.push(b',');
                    push_i64(out, i64::from(i32::from_le_bytes(*v)));
                }),
                b'I' => vals.as_chunks::<4>().0.iter().for_each(|v| {
                    out.push(b',');
                    push_u64(out, u64::from(u32::from_le_bytes(*v)));
                }),
                b'f' => vals.as_chunks::<4>().0.iter().for_each(|v| {
                    out.push(b',');
                    crate::format::format_g(f64::from(f32::from_le_bytes(*v)), out);
                }),
                // `B:A` has a size but no formatter: corrupt.
                _ => return None,
            }
            p += n * size;
        }
        _ => return None,
    }
    Some(p)
}

#[cfg(test)]
mod tests {
    #[test]
    fn push_u64_matches_display() {
        let mut values: Vec<u64> = (0..100_000).collect();
        for p in 0..20 {
            let x = 10u64.pow(p);
            values.extend([x - 1, x, x + 1, x.saturating_mul(9).saturating_add(99)]);
        }
        values.extend([u64::MAX, u64::MAX - 1, u64::from(u32::MAX)]);
        for v in values {
            let mut out = b"x".to_vec();
            super::push_u64(&mut out, v);
            assert_eq!(&out[1..], v.to_string().as_bytes(), "{v}");
        }
    }
}
