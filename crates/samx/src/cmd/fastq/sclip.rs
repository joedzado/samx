//! `--no-sc`: samtools' `removesoftclips` (bam_fastq.c) on a [`Rec`].
//!
//! Bases and qualities under `S` operations are dropped (the CIGAR loses its `S` operations and
//! adjacent equal operations merge); unless `--no-sc-bkp`, the original CIGAR, the clipped bases
//! and their qualities go into a `Z` tag (`s0` or `--sc-aux`), reverse-complemented for
//! reverse-strand reads as in the FASTQ output.

use samx_core::sort::record::{RawRecord, aux_get, skip_aux};

use super::fmt::NT16;
use super::rec::{BAM_FREVERSE, Rec};

const BAM_CSOFT_CLIP: u32 = 4;
/// `BAM_CIGAR_STR` + `??????`
const CIGAR_CHR: &[u8; 16] = b"MIDNSHP=XB??????";
/// `seq_nt16flip_str`
const NT16_FLIP: &[u8; 16] = b"!TGKCYSBAWRDMHVN";

#[inline]
fn cigar_type(op: u32) -> u32 {
    (0x3C1A7u32 >> ((op & 0xf) << 1)) & 3
}

/// `removesoftclips(prg, b, backup ? &clipbuf : NULL, tag)`; `Err` is its failure.
pub fn remove_soft_clips(prg: &str, r: &mut Rec, backup: Option<[u8; 2]>) -> Result<(), ()> {
    let ops = r.cigar();
    if ops.is_empty() || !ops.iter().any(|&c| c & 0xf == BAM_CSOFT_CLIP) {
        return Ok(());
    }
    // htslib accepts a CIGAR whose query length differs from SEQ for unmapped reads and for a
    // missing SEQ; samtools then reads and writes past the record's bases (undefined). Such a
    // record is left as it is.
    let qlen: u64 = ops
        .iter()
        .filter(|&&c| cigar_type(c) & 1 != 0)
        .map(|&c| u64::from(c >> 4))
        .sum();
    if qlen != r.l_seq() as u64 {
        return Ok(());
    }
    let rev = r.flag() & BAM_FREVERSE != 0;

    // An existing backup tag is removed first.
    if let Some(tag) = backup {
        let aux_off = r.aux_off();
        if let Ok(Some(s)) = aux_get(&r.data[aux_off..], tag) {
            let aux = &r.data[aux_off..];
            let Some(next) = skip_aux(aux, s) else {
                super::print_error(
                    prg,
                    &format!(
                        "Failed to removed existing tag {}{} from data",
                        tag[0] as char, tag[1] as char
                    ),
                );
                return Err(());
            };
            r.data.drain(aux_off + s - 2..aux_off + next);
        }
    }

    let seq_off = r.seq_off();
    let qual_off = r.qual_off();
    let data = &r.data;
    // Reads past the end of the record (an inconsistent CIGAR) see zeros.
    let nib = |i: usize| -> u8 {
        let b = data.get(seq_off + i / 2).copied().unwrap_or(0);
        if i & 1 == 0 { b >> 4 } else { b & 0xf }
    };
    let qual = |i: usize| -> u8 { data.get(qual_off + i).copied().unwrap_or(0) };

    let mut keep_seq: Vec<u8> = Vec::with_capacity(r.l_seq());
    let mut keep_qual: Vec<u8> = Vec::with_capacity(r.l_seq());
    let mut clip_bases: Vec<u8> = Vec::new();
    let mut clip_quals: Vec<u8> = Vec::new();
    let mut slen = 0usize;
    for &c in &ops {
        if cigar_type(c) & 1 == 0 {
            continue;
        }
        let oplen = (c >> 4) as usize;
        if c & 0xf != BAM_CSOFT_CLIP {
            for j in 0..oplen {
                keep_seq.push(nib(slen + j));
                keep_qual.push(qual(slen + j));
            }
        } else if backup.is_some() {
            let table = if rev { NT16_FLIP } else { NT16 };
            for j in 0..oplen {
                clip_bases.push(table[nib(slen + j) as usize]);
                clip_quals.push(qual(slen + j).wrapping_add(33));
            }
        }
        slen += oplen;
    }

    // The CIGAR without S, adjacent equal operations merged.
    let mut merged: Vec<u32> = Vec::with_capacity(ops.len());
    let mut prev: Option<u32> = None;
    for &c in &ops {
        let op = c & 0xf;
        if op == BAM_CSOFT_CLIP {
            continue;
        }
        let len = c >> 4;
        match (prev, merged.last_mut()) {
            (Some(p), Some(last)) if p == op => *last = ((*last >> 4).wrapping_add(len)) << 4 | op,
            _ => merged.push(len << 4 | op),
        }
        prev = Some(op);
    }

    // The backup value: CIGAR (reversed for reverse reads), bases and qualities.
    let tag_value = backup.map(|_| {
        let mut v = Vec::with_capacity(16 + 2 * clip_bases.len());
        let mut push_op = |c: u32| {
            v.extend_from_slice((c >> 4).to_string().as_bytes());
            v.push(CIGAR_CHR[(c & 0xf) as usize]);
        };
        if rev {
            ops.iter().rev().for_each(|&c| push_op(c));
        } else {
            ops.iter().for_each(|&c| push_op(c));
        }
        v.push(b':');
        if rev {
            v.extend(clip_bases.iter().rev());
            v.push(b':');
            v.extend(clip_quals.iter().rev());
        } else {
            v.extend_from_slice(&clip_bases);
            v.push(b':');
            v.extend_from_slice(&clip_quals);
        }
        v.push(0);
        v
    });

    // Rebuild the record.
    let dlen = keep_seq.len();
    let aux_off = r.aux_off();
    let mut out = Vec::with_capacity(r.data.len() + tag_value.as_ref().map_or(0, Vec::len) + 3);
    let cig_off = r.cigar_off();
    out.extend_from_slice(&r.data[..cig_off]);
    let inline = merged.len() <= 0xffff;
    if inline {
        for c in &merged {
            out.extend_from_slice(&c.to_le_bytes());
        }
        out[12..14].copy_from_slice(&(merged.len() as u16).to_le_bytes());
    } else {
        // Still too long for the field: keep the placeholder, hold the CIGAR aside.
        out.extend_from_slice(&r.data[cig_off..cig_off + 4 * r.data.n_cigar()]);
    }
    out[16..20].copy_from_slice(&(dlen as u32).to_le_bytes());
    for pair in keep_seq.chunks(2) {
        out.push(pair[0] << 4 | pair.get(1).copied().unwrap_or(0));
    }
    out.extend_from_slice(&keep_qual);
    out.extend_from_slice(&r.data[aux_off..]);
    if let (Some(tag), Some(v)) = (backup, tag_value) {
        out.extend_from_slice(&tag);
        out.push(b'Z');
        out.extend_from_slice(&v);
    }
    r.data = out;
    r.long_cigar = if inline { None } else { Some(merged) };
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(flag: u16, cigar: &[u32], seq: &[u8], qual: &[u8], aux: &[u8]) -> Rec {
        let mut d = vec![0u8; 32];
        d[8] = 2;
        d[12..14].copy_from_slice(&(cigar.len() as u16).to_le_bytes());
        d[14..16].copy_from_slice(&flag.to_le_bytes());
        d[16..20].copy_from_slice(&(seq.len() as u32).to_le_bytes());
        d.extend_from_slice(b"r\0");
        for c in cigar {
            d.extend_from_slice(&c.to_le_bytes());
        }
        let code = |b: u8| NT16.iter().position(|&x| x == b).unwrap() as u8;
        for p in seq.chunks(2) {
            d.push(code(p[0]) << 4 | p.get(1).map_or(0, |&b| code(b)));
        }
        d.extend_from_slice(qual);
        d.extend_from_slice(aux);
        let mut r = Rec::default();
        r.load_from(&d);
        r
    }

    #[test]
    fn clips_forward_and_reverse() {
        let cig = [2 << 4 | 4, 3 << 4, 1 << 4 | 4];
        let mut r = rec(0, &cig, b"ACGTAC", &[0, 1, 2, 3, 4, 5], b"");
        remove_soft_clips("fastq", &mut r, Some(*b"s0")).unwrap();
        assert_eq!(r.l_seq(), 3);
        assert_eq!(r.quals(), &[2, 3, 4]);
        assert_eq!(r.cigar(), vec![3 << 4]);
        assert_eq!(r.aux(), b"s0Z2S3M1S:ACC:!\"&\0");
        let mut r = rec(16, &cig, b"ACGTAC", &[0, 1, 2, 3, 4, 5], b"s0Zold\0XAA!");
        remove_soft_clips("fastq", &mut r, Some(*b"s0")).unwrap();
        assert_eq!(r.aux(), b"XAA!s0Z1S3M2S:GGT:&\"!\0");
        let mut r = rec(16, &cig, b"ACGTAC", &[0, 1, 2, 3, 4, 5], b"s0Zold\0");
        remove_soft_clips("fastq", &mut r, None).unwrap();
        assert_eq!(r.aux(), b"s0Zold\0");
    }
}
