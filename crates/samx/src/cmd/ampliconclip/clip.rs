//! The record edits of samtools 1.25 `bam_ampliconclip.c` on records in written form (the bytes
//! `bam_write1` writes, without `block_size`): primer matching (`matching_clip_site`), clipping
//! (`bam_trim_left`, `bam_trim_right`), the `OA` tag (`tag_original_data`), the length used by
//! `--fail-len` and friends (`active_query_len`) and unmapping short reads.
//!
//! htslib holds a CIGAR longer than 65535 operations in memory and stores it in a `CG:B,I` tag
//! behind a `<l_seq>S<rlen>N` placeholder when writing; the edits here work on the real CIGAR
//! and write that form back when the new CIGAR is still that long.

use samx_core::sort::record::{RawRecord, endpos, real_cigar};

use super::bed::List;
use crate::cmd::rawbam as rb;

pub const BAM_CSOFT_CLIP: u32 = 4;
pub const BAM_CHARD_CLIP: u32 = 5;
const BAM_CREF_SKIP: u32 = 3;

/// A hard clip that removes more query bases than the record holds (a CIGAR longer than SEQ,
/// such as SEQ `*`): samtools copies about 4 GB from the record and crashes.
#[derive(Debug)]
pub struct Overrun;

#[inline]
fn op_len(c: u32) -> u32 {
    c >> 4
}

#[inline]
fn op(c: u32) -> u32 {
    c & 0xf
}

#[inline]
fn cigar_gen(len: u32, op: u32) -> u32 {
    (len << 4) | op
}

/// `matching_clip_site`: how many bases to clip at `pos` (the start, or the end for reverse
/// reads), counting the read against the chosen primer.
pub fn matching_clip_site(
    sites: &mut List,
    pos: i64,
    is_rev: bool,
    use_strand: bool,
    longest: i64,
    tol: i32,
) -> i32 {
    let n = sites.bp.len() as i32;
    let (mut l, mut mid, mut r) = (0i32, n / 2, n);
    // int pos_tol: the C code truncates the position to an int.
    let pos_tol = if is_rev {
        if pos > i64::from(tol) {
            (pos - i64::from(tol)) as i32
        } else {
            0
        }
    } else {
        pos as i32
    };
    while r - l > 1 {
        if sites.bp[mid as usize].right <= i64::from(pos_tol) {
            l = mid;
        } else {
            r = mid;
        }
        mid = (l + r) / 2;
    }
    let mut size: i32 = 0;
    let mut used: Option<usize> = None;
    let tol64 = i64::from(tol);
    for (i, e) in sites.bp.iter().enumerate().skip(l.max(0) as usize) {
        if use_strand && is_rev != e.rev {
            continue;
        }
        let (mod_left, mod_right) = if is_rev {
            (e.left, e.right.wrapping_add(tol64))
        } else {
            (if e.left > tol64 { e.left - tol64 } else { 0 }, e.right)
        };
        if pos.wrapping_add(longest).wrapping_add(tol64) < mod_right {
            break;
        }
        if pos >= mod_left && pos <= mod_right {
            let d = if is_rev {
                pos.wrapping_sub(e.left)
            } else {
                e.right.wrapping_sub(pos)
            };
            if i64::from(size) < d {
                size = d as i32;
                used = Some(i);
            }
        }
    }
    if let Some(i) = used {
        sites.bp[i].num_reads += 1;
    }
    size
}

/// The parts of a record htslib edits: real CIGAR, and the aux data without a long CIGAR's
/// `CG` tag (`bam_tag2cigar` removed it on reading).
struct Parts<'a> {
    rec: &'a [u8],
    l_qseq: u32,
    seq: usize,
    qual: usize,
    aux: (&'a [u8], &'a [u8]),
}

fn parts<'a>(rec: &'a [u8], ops: &mut Vec<u32>) -> Parts<'a> {
    ops.clear();
    ops.extend(real_cigar(rec).ops());
    let l_qseq = rec.l_seq() as u32;
    let seq = rb::seq_off(rec);
    let qual = seq + (l_qseq as usize).div_ceil(2);
    let aux_off = qual + l_qseq as usize;
    let aux = &rec[aux_off..];
    let inline = rec.n_cigar();
    let long = ops.len() != inline || {
        let off = rb::cigar_off(rec);
        ops.iter().enumerate().any(|(i, &c)| {
            u32::from_le_bytes(rec[off + 4 * i..off + 4 * i + 4].try_into().expect("4")) != c
        })
    };
    let aux = match long.then(|| rb::find(rec, b"CG")).flatten() {
        Some(s) => {
            // `s` is the CG type byte (absolute); the tag starts 2 bytes before it.
            let end = rb::skip_aux(rec, s).unwrap_or(rec.len());
            (&rec[aux_off..s - 2], &rec[end..])
        }
        None => (aux, &aux[..0]),
    };
    Parts {
        rec,
        l_qseq,
        seq,
        qual,
        aux,
    }
}

/// Write a record in written form: `core` (the first 32 bytes, `pos`, `l_seq` and `n_cigar`
/// replaced), the name, `cigar`, `seq` (packed), `qual` and the aux data. A CIGAR longer than
/// 65535 operations goes into a trailing `CG:B,I` tag as `bam_write1` does.
#[allow(clippy::too_many_arguments)]
fn emit(
    out: &mut Vec<u8>,
    p: &Parts<'_>,
    pos: i64,
    cigar: &[u32],
    l_qseq: u32,
    seq: &[u8],
    qual: &[u8],
) {
    out.clear();
    out.extend_from_slice(&p.rec[..32 + p.rec.l_read_name()]);
    rb::set_pos(out, pos as i32);
    out[16..20].copy_from_slice(&l_qseq.to_le_bytes());
    let long = cigar.len() > 0xffff;
    if long {
        let rlen = samx_core::sort::record::cigar_lens(cigar.iter().copied()).0;
        out[12..14].copy_from_slice(&2u16.to_le_bytes());
        out.extend_from_slice(&cigar_gen(l_qseq, BAM_CSOFT_CLIP).to_le_bytes());
        out.extend_from_slice(&cigar_gen(rlen as u32, BAM_CREF_SKIP).to_le_bytes());
    } else {
        out[12..14].copy_from_slice(&(cigar.len() as u16).to_le_bytes());
        for c in cigar {
            out.extend_from_slice(&c.to_le_bytes());
        }
    }
    out.extend_from_slice(seq);
    out.extend_from_slice(qual);
    out.extend_from_slice(p.aux.0);
    out.extend_from_slice(p.aux.1);
    if long {
        out.extend_from_slice(b"CGBI");
        out.extend_from_slice(&(cigar.len() as u32).to_le_bytes());
        for c in cigar {
            out.extend_from_slice(&c.to_le_bytes());
        }
    }
}

/// `bam_trim_left`: clip `bases` reference bases from the start of `rec` into `out`.
pub fn trim_left(
    rec: &[u8],
    out: &mut Vec<u8>,
    bases: u32,
    hard: bool,
    ops: &mut Vec<u32>,
    cig: &mut Vec<u32>,
) -> Result<(), Overrun> {
    let p = parts(rec, ops);
    let n = ops.len();
    let mut ref_remove = bases;
    let mut qry_removed: u32 = 0;
    let mut hardclip: u32 = 0;
    let mut new_pos = i64::from(rec.pos());
    let mut i = 0;
    while i < n {
        let c = ops[i];
        if op(c) == BAM_CHARD_CLIP {
            hardclip = hardclip.wrapping_add(op_len(c));
        } else {
            let t = rb::cigar_type(op(c));
            if t & 2 != 0 {
                if op_len(c) <= ref_remove {
                    ref_remove -= op_len(c);
                } else {
                    break;
                }
                new_pos += i64::from(op_len(c));
            }
            if t & 1 != 0 {
                qry_removed = qry_removed.wrapping_add(op_len(c));
            }
        }
        i += 1;
    }
    if i < n {
        let t = rb::cigar_type(op(ops[i]));
        if t & 2 != 0 {
            new_pos += i64::from(ref_remove);
        }
        if t & 1 != 0 {
            qry_removed = qry_removed.wrapping_add(ref_remove);
        }
    } else {
        if hard {
            emit(out, &p, i64::from(rec.pos()), &[], 0, &[], &[]);
            return Ok(());
        }
        qry_removed = p.l_qseq;
    }
    cig.clear();
    if hard && hardclip.wrapping_add(qry_removed) > 0 {
        cig.push(cigar_gen(
            hardclip.wrapping_add(qry_removed),
            BAM_CHARD_CLIP,
        ));
    }
    if !hard {
        if hardclip > 0 {
            cig.push(cigar_gen(hardclip, BAM_CHARD_CLIP));
        }
        if qry_removed > 0 {
            cig.push(cigar_gen(qry_removed, BAM_CSOFT_CLIP));
        }
    }
    if i < n && op_len(ops[i]) > ref_remove {
        cig.push(cigar_gen(op_len(ops[i]) - ref_remove, op(ops[i])));
        cig.extend_from_slice(&ops[i + 1..]);
    }
    if !hard {
        qry_removed = 0;
    }
    if qry_removed > p.l_qseq {
        return Err(Overrun);
    }
    let l = p.l_qseq;
    let new_l = l - qry_removed;
    let seq_bytes = (new_l as usize).div_ceil(2);
    let old_seq = &rec[p.seq..p.qual];
    let mut seq_buf: Vec<u8>;
    let seq: &[u8] = if qry_removed & 1 == 0 {
        let s = (qry_removed / 2) as usize;
        &old_seq[s..s + seq_bytes]
    } else {
        seq_buf = Vec::with_capacity(seq_bytes);
        let mut k = (qry_removed / 2) as usize;
        let mut q = qry_removed;
        while q + 1 < l {
            seq_buf.push(((old_seq[k] & 0x0f) << 4) | ((old_seq[k + 1] & 0xf0) >> 4));
            k += 1;
            q += 2;
        }
        if q < l {
            seq_buf.push((old_seq[k] & 0x0f) << 4);
        }
        &seq_buf
    };
    let qual = &rec[p.qual + qry_removed as usize..p.qual + l as usize];
    emit(out, &p, new_pos, cig, new_l, seq, qual);
    Ok(())
}

/// `bam_trim_right`: clip `bases` reference bases from the end of `rec` into `out`. The CIGAR is
/// rebuilt by index as samtools does, including its loss of the first operation when nothing
/// query-consuming or hard-clipped is removed (a CIGAR ending in `D` or `N`).
pub fn trim_right(
    rec: &[u8],
    out: &mut Vec<u8>,
    bases: u32,
    hard: bool,
    ops: &mut Vec<u32>,
    cig: &mut Vec<u32>,
) -> Result<(), Overrun> {
    let p = parts(rec, ops);
    let n = ops.len() as i64;
    let mut ref_remove = bases;
    let mut qry_removed: u32 = 0;
    let mut hardclip: u32 = 0;
    let mut i = n - 1;
    while i >= 0 {
        let c = ops[i as usize];
        if op(c) == BAM_CHARD_CLIP {
            hardclip = hardclip.wrapping_add(op_len(c));
        } else {
            let t = rb::cigar_type(op(c));
            if t & 2 != 0 {
                if op_len(c) <= ref_remove {
                    ref_remove -= op_len(c);
                } else {
                    break;
                }
            }
            if t & 1 != 0 {
                qry_removed = qry_removed.wrapping_add(op_len(c));
            }
        }
        i -= 1;
    }
    let mut j: i64;
    if i >= 0 {
        let t = rb::cigar_type(op(ops[i as usize]));
        if t & 1 != 0 {
            qry_removed = qry_removed.wrapping_add(ref_remove);
        }
        j = i;
        if qry_removed > 0 {
            j += 1;
        }
        if hardclip > 0 && (!hard || qry_removed == 0) {
            j += 1;
        }
    } else {
        if hard {
            emit(out, &p, i64::from(rec.pos()), &[], 0, &[], &[]);
            return Ok(());
        }
        qry_removed = p.l_qseq;
        j = 0;
        if hardclip > 0 && !hard {
            j += 1;
        }
    }
    // new_cigar[] filled by index; at most n + 2 entries are touched.
    cig.clear();
    cig.resize(ops.len() + 3, 0);
    let mut count: usize = 0;
    if hard && hardclip.wrapping_add(qry_removed) > 0 {
        cig[j as usize] = cigar_gen(hardclip.wrapping_add(qry_removed), BAM_CHARD_CLIP);
        count += 1;
    }
    if !hard {
        if hardclip > 0 {
            cig[j as usize] = cigar_gen(hardclip, BAM_CHARD_CLIP);
            count += 1;
            if qry_removed > 0 {
                j -= 1;
            }
        }
        if qry_removed > 0 {
            cig[j as usize] = cigar_gen(qry_removed, BAM_CSOFT_CLIP);
            count += 1;
        }
    }
    if j > 0 {
        j -= 1;
        let c = ops[i as usize];
        cig[j as usize] = cigar_gen(op_len(c).wrapping_sub(ref_remove), op(c));
        count += 1;
    }
    while j > 0 {
        j -= 1;
        i -= 1;
        cig[j as usize] = ops[i as usize];
        count += 1;
    }
    cig.truncate(count);
    if !hard {
        qry_removed = 0;
    }
    if qry_removed > p.l_qseq {
        return Err(Overrun);
    }
    let new_l = p.l_qseq - qry_removed;
    let seq = &rec[p.seq..p.seq + (new_l as usize).div_ceil(2)];
    let qual = &rec[p.qual..p.qual + new_l as usize];
    emit(out, &p, i64::from(rec.pos()), cig, new_l, seq, qual);
    Ok(())
}

/// `active_query_len`: query bases outside soft clips.
pub fn active_query_len(rec: &[u8]) -> i64 {
    real_cigar(rec)
        .ops()
        .filter(|&c| rb::cigar_type(op(c)) & 1 != 0 && op(c) != BAM_CSOFT_CLIP)
        .map(|c| i64::from(op_len(c)))
        .sum()
}

/// `tag_original_data`: the `OA` value for `rec` before clipping (any `OA` it has first).
pub fn original_data(rec: &[u8], oa: &mut Vec<u8>) {
    oa.clear();
    if let Some(s) = rb::find(rec, b"OA")
        && matches!(rec[s], b'Z' | b'H')
    {
        let v = &rec[s + 1..];
        let e = v.iter().position(|&b| b == 0).unwrap_or(v.len());
        oa.extend_from_slice(&v[..e]);
    }
    let strand = if rec.flag() & rb::BAM_FREVERSE != 0 {
        b'-'
    } else {
        b'+'
    };
    let nm = rb::find(rec, b"NM").map(|s| rb::aux2i(&rec[s..]));
    oa.extend_from_slice(rec.qname());
    oa.push(b',');
    oa.extend_from_slice((i64::from(rec.pos()) + 1).to_string().as_bytes());
    oa.push(b',');
    oa.push(strand);
    oa.push(b',');
    for c in real_cigar(rec).ops() {
        oa.extend_from_slice((op_len(c) as i32).to_string().as_bytes());
        oa.push(rb::CIGAR_STR[op(c) as usize]);
    }
    let mapq = rb::mapq(rec);
    match nm {
        Some(nm) => oa.extend_from_slice(format!(",{mapq},{nm};").as_bytes()),
        None => oa.extend_from_slice(format!("{mapq},;").as_bytes()),
    }
}

/// `hts_reg2bin(beg, end, 14, 5)`
fn reg2bin(beg: i64, end: i64) -> u16 {
    let end = end - 1;
    let (mut s, mut t) = (14, ((1i64 << 15) - 1) / 7);
    for l in (1..=5).rev() {
        if beg >> s == end >> s {
            return (t + (beg >> s)) as u16;
        }
        s += 3;
        t -= 1 << (l * 3);
    }
    0
}

/// The `bam_set1` call of `--unmap-len`: the record unmapped (flag `0x4` added, MAPQ 0, no
/// CIGAR), sequence re-encoded from its letters, qualities and aux data kept.
pub fn unmap(rec: &[u8], out: &mut Vec<u8>, ops: &mut Vec<u32>) {
    let p = parts(rec, ops);
    out.clear();
    out.extend_from_slice(&rec[..32 + rec.l_read_name()]);
    let flag = rec.flag() | rb::BAM_FUNMAP;
    rb::set_flag(out, flag);
    rb::set_mapq(out, 0);
    out[12..14].copy_from_slice(&0u16.to_le_bytes());
    let pos = i64::from(rec.pos());
    out[10..12].copy_from_slice(&reg2bin(pos, pos + 1).to_le_bytes());
    let l = p.l_qseq as usize;
    // bam_set1 packs the letters again: the padding nibble of an odd length becomes 0.
    let packed = &rec[p.seq..p.qual];
    out.extend_from_slice(&packed[..l / 2]);
    if l & 1 == 1 {
        out.push(packed[l / 2] & 0xf0);
    }
    out.extend_from_slice(&rec[p.qual..p.qual + l]);
    out.extend_from_slice(p.aux.0);
    out.extend_from_slice(p.aux.1);
}

/// `bam_endpos` on a record in written form.
pub fn end_pos(rec: &[u8]) -> i64 {
    endpos(rec)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A mapped record at `pos` with `cigar` and `l_seq` bases (all A, qualities 30).
    pub(crate) fn rec(pos: i32, cigar: &[u32], l_seq: u32, flag: u16) -> Vec<u8> {
        let mut r = vec![0u8; 32];
        r[4..8].copy_from_slice(&pos.to_le_bytes());
        r[8] = 2;
        r[9] = 60;
        r[12..14].copy_from_slice(&(cigar.len() as u16).to_le_bytes());
        r[14..16].copy_from_slice(&flag.to_le_bytes());
        r[16..20].copy_from_slice(&l_seq.to_le_bytes());
        r.extend_from_slice(b"r\0");
        for c in cigar {
            r.extend_from_slice(&c.to_le_bytes());
        }
        for k in 0..l_seq.div_ceil(2) {
            r.push(if 2 * k + 1 < l_seq { 0x12 } else { 0x10 });
        }
        r.extend(std::iter::repeat_n(30u8, l_seq as usize));
        r
    }

    fn cigar_of(r: &[u8]) -> String {
        String::from_utf8(rb::cigar_string(&real_cigar(r).ops().collect::<Vec<_>>())).unwrap()
    }

    #[test]
    fn left_soft_and_hard() {
        let (mut ops, mut cig, mut out) = (Vec::new(), Vec::new(), Vec::new());
        let r = rec(100, &[cigar_gen(5, 4), cigar_gen(10, 0)], 15, 0);
        trim_left(&r, &mut out, 3, false, &mut ops, &mut cig).unwrap();
        assert_eq!(
            (cigar_of(&out), out.pos(), out.l_seq()),
            ("8S7M".into(), 103, 15)
        );
        trim_left(&r, &mut out, 3, true, &mut ops, &mut cig).unwrap();
        assert_eq!(
            (cigar_of(&out), out.pos(), out.l_seq()),
            ("8H7M".into(), 103, 7)
        );
        trim_left(&r, &mut out, 30, true, &mut ops, &mut cig).unwrap();
        assert_eq!((out.n_cigar(), out.pos(), out.l_seq()), (0, 100, 0));
    }

    #[test]
    fn right_drops_first_op_on_trailing_deletion() {
        let (mut ops, mut cig, mut out) = (Vec::new(), Vec::new(), Vec::new());
        let r = rec(100, &[cigar_gen(10, 0), cigar_gen(5, 2)], 10, 16);
        trim_right(&r, &mut out, 3, false, &mut ops, &mut cig).unwrap();
        assert_eq!(cigar_of(&out), "2D");
        let r = rec(100, &[cigar_gen(2, 5), cigar_gen(10, 0)], 10, 16);
        trim_right(&r, &mut out, 4, false, &mut ops, &mut cig).unwrap();
        assert_eq!(cigar_of(&out), "2H6M4S");
    }

    #[test]
    fn hard_clip_past_seq_overruns() {
        let (mut ops, mut cig, mut out) = (Vec::new(), Vec::new(), Vec::new());
        let r = rec(100, &[cigar_gen(10, 0)], 0, 0);
        assert!(trim_left(&r, &mut out, 3, true, &mut ops, &mut cig).is_err());
        assert!(trim_left(&r, &mut out, 3, false, &mut ops, &mut cig).is_ok());
    }

    #[test]
    fn bins() {
        assert_eq!(reg2bin(0, 1), 4681);
        assert_eq!(reg2bin(-1, 0), 4680);
    }
}
