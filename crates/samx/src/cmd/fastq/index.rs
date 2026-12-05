//! Index reads (`--i1`, `--i2`): samtools' `output_index` and `write_index_rec`.
//!
//! The barcode tag (and, when its length matches, the quality tag) is cut up as the
//! `--index-format` string says (`i`/`n` + a length or `*`). As in samtools, a `*` part runs
//! over the letters of the tag and then skips one byte, which may be the tag's terminating NUL:
//! the next part then reads the bytes of the following aux field. Each index part becomes an
//! unmapped forward record with the read's name and aux data, written by the FASTQ writer.

use samx_core::sort::record::{RawRecord, aux_get};

use super::Opts;
use super::fmt::tag2;
use super::rec::{BAM_FREVERSE, BAM_FUNMAP, Rec};

/// `seq_nt16_table`: base letter to 4-bit code (the digits 0-3 are A, C, G, T there).
fn nt16_code(c: u8) -> u8 {
    match c.to_ascii_uppercase() {
        b'=' => 0,
        b'A' | b'0' => 1,
        b'C' | b'1' => 2,
        b'2' => 4,
        b'3' => 8,
        b'M' => 3,
        b'G' => 4,
        b'R' => 5,
        b'S' => 6,
        b'V' => 7,
        b'T' | b'U' => 8,
        b'W' => 9,
        b'Y' => 10,
        b'H' => 11,
        b'K' => 12,
        b'D' => 13,
        b'B' => 14,
        _ => 15,
    }
}

/// A tag's type byte: the record and its offset in `data`.
fn find(r: &Rec, tag: [u8; 2]) -> Option<(&[u8], usize)> {
    let off = r.aux_off();
    match aux_get(&r.data[off..], tag) {
        Ok(Some(s)) => Some((&r.data, off + s)),
        _ => None,
    }
}

fn strlen(d: &[u8], at: usize) -> usize {
    d.get(at..)
        .map_or(0, |s| s.iter().position(|&b| b == 0).unwrap_or(s.len()))
}

/// The index records `output_index(b1, b2)` writes, in order, as `(index number, record)`, and
/// whether it then failed (an unknown format code, or `bam_set1` refusing the record).
/// `have[i]` says whether index file `i` is open (`write_index_rec` does nothing otherwise).
pub fn index_records(
    o: &Opts,
    b1: Option<&Rec>,
    b2: Option<&Rec>,
    have: [bool; 2],
) -> (Vec<(usize, Rec)>, Result<(), String>) {
    let mut out = Vec::new();
    let Some(b) = b1.or(b2) else {
        return (out, Ok(()));
    };
    let ifmt: &[u8] = o.index_format.as_deref().unwrap_or(b"i*i*");
    let at = |i: usize| ifmt.get(i).copied().unwrap_or(0);

    let bt = tag2(&o.barcode_tag);
    let qtag = tag2(&o.quality_tag);
    let mut bc = b1.and_then(|r| find(r, bt));
    if bc.is_none() {
        bc = b2.and_then(|r| find(r, bt));
    }
    let Some((bcd, bcp)) = bc else {
        return (out, Ok(()));
    };
    if bcd[bcp] != b'Z' {
        return (out, Ok(()));
    }
    let mut bc = bcp + 1;
    let mut qt = b1.and_then(|r| find(r, qtag));
    if qt.is_none() {
        qt = b2.and_then(|r| find(r, qtag));
    }
    let qt = match qt {
        Some((d, p)) if d[p] == b'Z' && strlen(bcd, bc) == strlen(d, p + 1) => Some((d, p + 1)),
        _ => None,
    };
    let qtd: &[u8] = qt.map_or(&[], |(d, _)| d);
    let mut qtp = qt.map(|(_, p)| p);

    // Reads past the record see NULs.
    let bcb = |i: usize| bcd.get(i).copied().unwrap_or(0);

    let mut fi = 0usize;
    let mut inum = 0usize;
    while inum < 2 {
        let fc = at(fi);
        fi += 1;
        if fc == 0 {
            break;
        }
        let mut len: i64 = 0;
        if at(fi).is_ascii_digit() {
            let mut v: i64 = 0;
            while at(fi).is_ascii_digit() {
                v = v.saturating_mul(10).saturating_add((at(fi) - b'0') as i64);
                fi += 1;
            }
            len = v;
        } else {
            fi += 1;
        }
        let mut rem = len;
        let mut bc_end = bc;
        if len != 0 {
            while bcb(bc_end) != 0 && {
                let t = rem != 0;
                rem -= 1;
                t
            } {
                bc_end += 1;
            }
        } else {
            while bcb(bc_end).is_ascii_alphabetic() {
                bc_end += 1;
            }
        }
        let step = bc_end - bc;
        let skip = usize::from(len == 0);
        match fc {
            b'n' => {}
            b'i' => {
                if have[inum] && step > 0 {
                    match index_record(o, b, bcd, bc, step, qtp.map(|p| (qtd, p))) {
                        Ok(r) => out.push((inum, r)),
                        Err(m) => return (out, Err(m)),
                    }
                }
                inum += 1;
            }
            _ => return (out, Err("Unknown index-format code".to_string())),
        }
        bc = bc_end + skip;
        qtp = qtp.map(|p| p + step + skip);
    }
    (out, Ok(()))
}

/// `write_index_rec`: the record `bam_set1` builds (before `sam_write1`).
fn index_record(
    o: &Opts,
    b: &Rec,
    seq: &[u8],
    seq_at: usize,
    seq_len: usize,
    qual: Option<(&[u8], usize)>,
) -> Result<Rec, String> {
    let l = b.data.l_read_name();
    let l_qname = l + (4 - l % 4) % 4;
    if l_qname > 254 {
        return Err("[E::bam_set1] Query name too long".to_string());
    }
    let name = b.qname();
    let flag = (b.flag() | BAM_FUNMAP) & !BAM_FREVERSE;
    let mut d = Vec::with_capacity(32 + name.len() + 1 + seq_len * 2 + b.aux().len());
    d.extend_from_slice(&(-1i32).to_le_bytes());
    d.extend_from_slice(&(-1i32).to_le_bytes());
    d.push((name.len() + 1) as u8);
    d.push(0);
    d.extend_from_slice(&4680u16.to_le_bytes());
    d.extend_from_slice(&0u16.to_le_bytes());
    d.extend_from_slice(&flag.to_le_bytes());
    d.extend_from_slice(&(seq_len as u32).to_le_bytes());
    d.extend_from_slice(&(-1i32).to_le_bytes());
    d.extend_from_slice(&(-1i32).to_le_bytes());
    d.extend_from_slice(&0i32.to_le_bytes());
    d.extend_from_slice(name);
    d.push(0);
    let byte = |s: &[u8], i: usize| s.get(i).copied().unwrap_or(0);
    let mut i = 0;
    while i < seq_len {
        let hi = nt16_code(byte(seq, seq_at + i));
        let lo = if i + 1 < seq_len {
            nt16_code(byte(seq, seq_at + i + 1))
        } else {
            0
        };
        d.push(hi << 4 | lo);
        i += 2;
    }
    match qual {
        Some((q, p)) => d.extend((0..seq_len).map(|i| byte(q, p + i).wrapping_sub(b'!'))),
        None => d.extend(std::iter::repeat_n(o.def_qual as u8, seq_len)),
    }
    d.extend_from_slice(b.aux());
    let mut r = Rec::default();
    r.load_from(&d);
    Ok(r)
}
