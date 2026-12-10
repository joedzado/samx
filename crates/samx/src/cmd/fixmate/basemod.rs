//! `fixmate -M`: `fix_MM` and its helpers from samtools 1.25 `bam_mate.c`, plus the parts of
//! htslib 1.25 `sam_mods.c` it uses to validate the result (`bam_parse_basemod2` and the
//! `bam_next_basemod` walk). Only whether htslib reports an error matters here, so modification
//! qualities are tracked as offsets and never read.

use samx_core::sort::record::RawRecord;

use crate::cmd::rawbam::{self as rb, *};

/// `seq_nt16_table`
const NT16: [u8; 256] = {
    let mut t = [15u8; 256];
    t[b'0' as usize] = 1;
    t[b'1' as usize] = 2;
    t[b'2' as usize] = 4;
    t[b'3' as usize] = 8;
    t[b'=' as usize] = 0;
    let up = b"ACMGRSVTWYHKDBN";
    let val = [1u8, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15];
    let mut i = 0;
    while i < up.len() {
        t[up[i] as usize] = val[i];
        t[(up[i] + 32) as usize] = val[i];
        i += 1;
    }
    t[b'U' as usize] = 8;
    t[b'u' as usize] = 8;
    t
};

/// `seqi_rc`
const SEQI_RC: [u8; 16] = [0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15];

/// `MM_state`: only whether one was passed matters to `fix_MM`.
#[derive(Default)]
pub struct MmState;

/// Byte `i` of `s`, NUL past the end (C strings).
fn at(s: &[u8], i: usize) -> u8 {
    s.get(i).copied().unwrap_or(0)
}

/// htslib `hts_str2uint(in, &end, bits, &failed)`: `(value, end, failed)`.
fn str2uint(s: &[u8], mut v: usize, bits: u32) -> (u64, usize, bool) {
    let limit: u64 = (1u64 << bits) - 1;
    let mut n: u64 = 0;
    let mut fast: u32 = bits * 1000 / 3322 + 1;
    if at(s, v) == b'+' {
        v += 1;
    }
    loop {
        fast -= 1;
        if fast == 0 || !at(s, v).is_ascii_digit() {
            break;
        }
        n = n * 10 + (at(s, v) - b'0') as u64;
        v += 1;
    }
    let mut failed = false;
    if at(s, v).is_ascii_digit() && fast == 0 {
        let ld = limit / 10;
        let lm = limit - 10 * ld;
        while at(s, v).is_ascii_digit() {
            let d = (at(s, v) - b'0') as u64;
            if n < ld || (n == ld && d <= lm) {
                n = n * 10 + d;
                v += 1;
            } else {
                loop {
                    v += 1;
                    if !at(s, v).is_ascii_digit() {
                        break;
                    }
                }
                n = limit;
                failed = true;
                break;
            }
        }
    }
    (n, v, failed)
}

/// C `strtol(s + v, &end, 10)` on a C string: `(value, end)`.
fn strtol(s: &[u8], v: usize) -> (i64, usize) {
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
        match n
            .checked_mul(10)
            .and_then(|x| x.checked_add((at(s, i) - b'0') as i64))
        {
            Some(x) => n = x,
            None => over = true,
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

/// `bam_aux_next`'s error line for corrupted aux data.
fn log_aux_next(rec: &[u8]) {
    let _ = std::io::Write::flush(&mut std::io::stdout());
    samx_core::hts_log::error(
        "bam_aux_next",
        format_args!(
            "Corrupted aux data for read {} flag {}",
            String::from_utf8_lossy(rec.qname()),
            rec.flag()
        ),
    );
}

/// Aux tag starts as `bam_aux_first`/`bam_aux_next` give them (offset of the tag's first key
/// byte). Iteration stops at corrupted data, which `bam_aux_next` logs when `log` (fixmate
/// turns htslib's logging off while it validates the modifications).
fn tag_starts(rec: &[u8], log: bool) -> Vec<usize> {
    let end = rec.len();
    let mut s = rb::aux_off(rec);
    let mut out = Vec::new();
    if end - s <= 2 {
        return out;
    }
    loop {
        out.push(s);
        match rb::skip_aux(rec, s + 2) {
            Some(n) if end - n > 2 => s = n,
            Some(_) => return out,
            None => {
                if log {
                    log_aux_next(rec);
                }
                return out;
            }
        }
    }
}

/// `bam_aux_get` while fixmate has htslib's logging off: the tag's type-byte offset, `None` when
/// absent or the aux data is corrupted.
fn find_quiet(rec: &[u8], tag: &[u8; 2]) -> Option<usize> {
    let off = rb::aux_off(rec);
    samx_core::sort::record::aux_get(&rec[off..], *tag)
        .ok()
        .flatten()
        .map(|i| off + i)
}

/// Type-byte offsets of the MM, ML and MN tags (the last of each), as `find_tags` finds them;
/// lower-case `Mm`/`Ml`/`Mn` keys are renamed to upper case on the way.
fn find_tags(rec: &mut [u8]) -> (Option<usize>, Option<usize>, Option<usize>) {
    let (mut mm, mut ml, mut mn) = (None, None, None);
    for s in tag_starts(rec, true) {
        if rec[s] != b'M' {
            continue;
        }
        let k = rec[s + 1];
        let up = k.to_ascii_uppercase();
        let slot = match up {
            b'M' => &mut mm,
            b'L' => &mut ml,
            b'N' => &mut mn,
            _ => continue,
        };
        *slot = Some(s + 2);
        if k.is_ascii_lowercase() {
            rec[s + 1] = up;
        }
    }
    (mm, ml, mn)
}

/// `hard_clips`: (5', 3') hard-clip lengths.
fn hard_clips(rec: &[u8]) -> (i64, i64) {
    let cig = rb::cigar_ops(rec);
    let n = cig.len();
    let (mut l, mut r, mut nh) = (0i64, 0i64, 0usize);
    if n > 0 && cig[0] & 0xf == BAM_CHARD_CLIP {
        l = (cig[0] >> 4) as i64;
        nh = 1;
    }
    if n > nh && cig[n - 1] & 0xf == BAM_CHARD_CLIP {
        r = (cig[n - 1] >> 4) as i64;
    }
    if is_rev(rec) { (r, l) } else { (l, r) }
}

/// `bam_aux2i` with htslib's `EINVAL` for non-integer types (`None`).
fn aux2i_checked(v: &[u8]) -> Option<i64> {
    match v[0] {
        b'c' | b'C' | b's' | b'S' | b'i' | b'I' => Some(rb::aux2i(v)),
        _ => None,
    }
}

struct ModInfo {
    mm: Option<usize>,
    ml: Option<usize>,
    mn_i: i64,
    end5: i64,
    end3: i64,
}

/// `get_mod_info`
fn get_mod_info(rec: &mut [u8]) -> ModInfo {
    let (mm, ml, mn) = find_tags(rec);
    let mn_i = match mn {
        Some(s) => aux2i_checked(&rec[s..]).map_or(-1, |v| v as i32 as i64),
        None => -1,
    };
    let (end5, end3) = if mm.is_some() {
        hard_clips(rec)
    } else {
        (0, 0)
    };
    ModInfo {
        mm,
        ml,
        mn_i,
        end5,
        end3,
    }
}

/// `delete_mod_tags`: drop MM, Mm, ML, Ml and MN. `log`: htslib's logging is on.
fn delete_mod_tags(rec: &mut Vec<u8>, log: bool) {
    let starts = tag_starts(rec, log);
    if starts.is_empty() {
        return;
    }
    let end = rec.len();
    let mut out = Vec::with_capacity(end);
    for (k, &s) in starts.iter().enumerate() {
        let e = starts.get(k + 1).copied().unwrap_or(end);
        let drop = rec[s] == b'M' && matches!(rec[s + 1], b'M' | b'm' | b'L' | b'l' | b'N');
        if !drop {
            out.extend_from_slice(&rec[s..e]);
        }
    }
    let a = rb::aux_off(rec);
    rec.truncate(a);
    rec.extend_from_slice(&out);
}

/// `trim_MM`: drop the modifications that fall in `cur`'s hard clips, using the unclipped `pre`
/// sequence for the base counts. `mm`/`ml` are type-byte offsets in `cur`.
fn trim_mm(pre: &[u8], cur: &mut Vec<u8>, end5: i64, end3: i64, mm: usize, ml: Option<usize>) {
    let mut counts5 = [0i64; 16];
    let l = pre.l_seq() as i64;
    let mut i = 0i64;
    while i < end5 {
        counts5[rb::seqi(pre, i as usize) as usize] += 1;
        i += 1;
    }
    let mut counts3 = counts5;
    while i < l - end3 {
        counts3[rb::seqi(pre, i as usize) as usize] += 1;
        i += 1;
    }

    /// `s[q] = v`, growing the copy when htslib would write past the tag. `false` once the
    /// copy would pass `cap`: the writer has overtaken the reader (negative deltas grow the
    /// numbers), where htslib keeps re-reading its own output until it crashes.
    fn put(s: &mut Vec<u8>, q: usize, v: u8, cap: usize) -> bool {
        if q >= cap {
            return false;
        }
        if q >= s.len() {
            s.resize(q + 1, 0);
        }
        s[q] = v;
        true
    }

    // The tag string (with its NUL) is edited in a copy and written back below.
    let mm_end = rb::skip_aux(cur, mm).unwrap_or(cur.len());
    let mut s: Vec<u8> = cur[mm + 1..mm_end].to_vec();
    // Past this the edit is runaway undefined behaviour in htslib: leave the record unchanged.
    let cap = 2 * s.len() + 64;
    let ml = ml.filter(|&m| {
        cur.get(m) == Some(&b'B') && cur.get(m + 1) == Some(&b'C') && m + 6 <= cur.len()
    });
    // ML values: positions are offsets from the array start; out-of-range reads give 0 and
    // out-of-range writes are dropped (htslib would run off the array there).
    let (ml_vals_at, ml_n) = match ml {
        Some(m) => (
            m + 6,
            u32::from_le_bytes([cur[m + 2], cur[m + 3], cur[m + 4], cur[m + 5]]) as usize,
        ),
        None => (0, 0),
    };
    let mut mlv: Vec<u8> = if ml.is_some() {
        cur[ml_vals_at..(ml_vals_at + ml_n).min(cur.len())].to_vec()
    } else {
        Vec::new()
    };
    let (mut mlp, mut mlq) = (0usize, 0usize);
    let copy_ml = |mlv: &mut Vec<u8>, q: &mut usize, p: &mut usize| {
        let v = mlv.get(*p).copied().unwrap_or(0);
        if let Some(x) = mlv.get_mut(*q) {
            *x = v;
        }
        *q += 1;
        *p += 1;
    };

    let mut q = 0usize;
    let mut p = 0usize;
    while at(&s, p) != 0 {
        let f = NT16[at(&s, p) as usize] as usize;
        while at(&s, p) != 0 && at(&s, p) != b',' {
            let v = at(&s, p);
            if !put(&mut s, q, v, cap) {
                return;
            }
            q += 1;
            p += 1;
        }
        if at(&s, p) != 0 {
            let v = at(&s, p);
            if !put(&mut s, q, v, cap) {
                return;
            }
            q += 1;
            p += 1;
        }
        let mut n = 0i64;
        while at(&s, p) != b';' && n < counts5[f] {
            let (delta, endp) = strtol(&s, p);
            if counts5[f].wrapping_sub(n) > delta {
                n = n.wrapping_add(delta).wrapping_add(1);
                if ml.is_some() {
                    mlp += 1;
                }
            } else if counts3[f] > counts5[f] {
                let num = delta
                    .wrapping_sub(counts5[f].wrapping_sub(n))
                    .to_string()
                    .into_bytes();
                let sep = at(&s, endp);
                for &c in &num {
                    if !put(&mut s, q, c, cap) {
                        return;
                    }
                    q += 1;
                }
                if !put(&mut s, q, sep, cap) {
                    return;
                }
                q += 1;
                n = n.wrapping_add(delta).wrapping_add(1);
                if ml.is_some() {
                    copy_ml(&mut mlv, &mut mlq, &mut mlp);
                }
            } else {
                break;
            }
            p = endp;
            if at(&s, p) != b',' {
                break;
            }
            p += 1;
        }
        while at(&s, p) != b';' && n < counts3[f] {
            let (delta, endp) = strtol(&s, p);
            if counts3[f].wrapping_sub(n) > delta {
                let len = endp - p + 1;
                if q.max(p) + len > cap {
                    return;
                }
                if s.len() < q.max(p) + len {
                    // An entry with no deltas at the end of the string: htslib's memmove copies
                    // the NUL and writes on past the tag (undefined); samx stays in the copy.
                    s.resize(q.max(p) + len, 0);
                }
                s.copy_within(p..p + len, q);
                q += len;
                n = n.wrapping_add(delta).wrapping_add(1);
                if ml.is_some() {
                    copy_ml(&mut mlv, &mut mlq, &mut mlp);
                }
            } else {
                n = counts3[f];
                if ml.is_some() {
                    mlp += 1;
                }
            }
            p = endp;
            if at(&s, p) != b',' {
                break;
            }
            p += 1;
        }
        while at(&s, p) != 0 && at(&s, p) != b';' {
            while at(&s, p) != 0 && at(&s, p) != b',' && at(&s, p) != b';' {
                p += 1;
            }
            if at(&s, p) == b',' {
                p += 1;
            }
            if ml.is_some() {
                mlp += 1;
            }
        }
        if q > 0 {
            s[q - 1] = b';';
        }
        if at(&s, p) != 0 {
            p += 1;
        }
    }
    let mmp_end = mm + 1 + p + 1; // just past the original NUL
    if !put(&mut s, q, 0, cap) {
        return;
    }
    q += 1;
    let new_mm: Vec<u8> = s[..q].to_vec();

    // Rebuild the aux data as trim_MM's final loop does.
    let mm_tag = mm - 2;
    let new_ml_tag: Option<(usize, Vec<u8>, usize)> = ml.map(|m| {
        let mut t = cur[m - 2..m + 2].to_vec();
        t.extend_from_slice(&(mlq as u32).to_le_bytes());
        t.extend_from_slice(&mlv[..mlq.min(mlv.len())]);
        t.resize(8 + mlq, 0);
        (m - 2, t, ml_vals_at + mlp)
    });
    let tag_end = cur.len();
    let mut out: Vec<u8> = Vec::with_capacity(tag_end);
    let mut tag = rb::aux_off(cur);
    let aux_start = tag;
    while tag < tag_end {
        let k0 = cur[tag];
        let k1 = at(cur, tag + 1);
        if k0 == b'M' && (k1 == b'M' || k1 == b'm') {
            if mmp_end <= tag {
                // A second MM/Mm tag: htslib jumps back to the first one's end and copies the
                // same tags forever. Leave the record unchanged.
                return;
            }
            out.extend_from_slice(&cur[mm_tag..mm_tag + 3]);
            out.extend_from_slice(&new_mm);
            tag = mmp_end;
        } else if k0 == b'M' && (k1 == b'L' || k1 == b'l') {
            match &new_ml_tag {
                Some((_, t, mlp_end)) => {
                    if *mlp_end <= tag {
                        // As for a second MM tag above: htslib never leaves the loop.
                        return;
                    }
                    out.extend_from_slice(t);
                    tag = *mlp_end;
                }
                None => {
                    // ML was not B,C: htslib copies nothing and jumps to a NULL MLp, which
                    // ends the walk.
                    break;
                }
            }
        } else if k0 == b'M' && k1 == b'N' {
            // bam_aux_next returns the next tag's value pointer, not its key: htslib walks on
            // from there.
            match rb::skip_aux(cur, tag + 2) {
                Some(n) if tag_end - n > 2 => tag = n + 2,
                Some(_) => break,
                None => {
                    log_aux_next(cur);
                    break;
                }
            }
        } else {
            let from = tag;
            tag = match rb::skip_aux(cur, tag + 2) {
                Some(n) if tag_end - n > 2 => n,
                Some(_) => tag_end,
                None => {
                    log_aux_next(cur);
                    tag_end
                }
            };
            out.extend_from_slice(&cur[from..tag]);
        }
    }
    cur.truncate(aux_start);
    cur.extend_from_slice(&out);
}

/// `fix_MM(pre, cur, state)`. `Err` is its -1 (the MN tag could not be updated).
#[allow(clippy::result_unit_err)]
pub fn fix_mm(
    pre: Option<&[u8]>,
    cur: &mut Vec<u8>,
    state: Option<&mut MmState>,
) -> Result<(), ()> {
    match (pre, state) {
        (None, Some(_)) => {
            let info = get_mod_info(cur);
            if info.mm.is_none() {
                delete_mod_tags(cur, true);
                return Ok(());
            }
            if info.end5 == 0 && info.end3 == 0 && info.mn_i <= 0 {
                if cur.l_seq() > 0 {
                    rb::update_int(cur, b"MN", cur.l_seq() as i64).map_err(|_| ())?;
                }
            } else if (info.end3 != 0 || info.end5 != 0) && cur.l_seq() as i64 != info.mn_i {
                delete_mod_tags(cur, true);
            }
        }
        (Some(pre), Some(_)) => {
            let info = get_mod_info(cur);
            let Some(mm) = info.mm else {
                delete_mod_tags(cur, true);
                return Ok(());
            };
            if info.mn_i != cur.l_seq() as i64 {
                if pre.l_seq() as i64 != cur.l_seq() as i64 + info.end3 + info.end5 {
                    delete_mod_tags(cur, true);
                    return Ok(());
                } else if (info.end5 != 0 || info.end3 != 0)
                    && (info.mn_i < 0 || info.mn_i == pre.l_seq() as i64)
                {
                    trim_mm(pre, cur, info.end5, info.end3, mm, info.ml);
                }
                if cur.l_seq() > 0 {
                    rb::update_int(cur, b"MN", cur.l_seq() as i64).map_err(|_| ())?;
                }
            }
        }
        _ => {}
    }
    // validate: bam_parse_basemod, then walk every modification, with htslib's logging off.
    let mut st = ModState::default();
    if parse_basemod(cur, &mut st).is_err() {
        delete_mod_tags(cur, false);
    }
    if validate(cur, &mut st).is_err() {
        delete_mod_tags(cur, false);
    }
    Ok(())
}

const MAX_BASE_MOD: usize = 256;

/// `hts_base_mod_state` (qualities as offsets).
#[derive(Default)]
struct ModState {
    canonical: Vec<u8>,
    mm_count: Vec<i64>,
    mm: Vec<usize>,
    mm_end: Vec<usize>,
    ml: Vec<Option<i64>>,
    stride: Vec<i64>,
    seq_pos: usize,
    nmods: usize,
    /// The MM string (with NUL) the offsets refer to.
    s: Vec<u8>,
}

/// `bam_parse_basemod2(b, state, 0)`
fn parse_basemod(rec: &[u8], st: &mut ModState) -> Result<(), ()> {
    st.seq_pos = 0;
    st.nmods = 0;
    let mm = find_quiet(rec, b"MM").or_else(|| find_quiet(rec, b"Mm"));
    let Some(mm) = mm else { return Ok(()) };
    if rec[mm] != b'Z' {
        return Err(());
    }
    if let Some(mi) = find_quiet(rec, b"MN")
        && rb::aux2i(&rec[mi..]) != rec.l_seq() as i64
        && rec.l_seq() > 0
    {
        return Err(());
    }
    let ml = find_quiet(rec, b"ML").or_else(|| find_quiet(rec, b"Ml"));
    if let Some(m) = ml
        && (rec[m] != b'B' || rec[m + 1] != b'C')
    {
        return Err(());
    }
    let ml_end: Option<i64> =
        ml.map(|m| u32::from_le_bytes([rec[m + 2], rec[m + 3], rec[m + 4], rec[m + 5]]) as i64);
    let mut mlo: Option<i64> = ml.map(|_| 0);
    let rev = rec.flag() & BAM_FREVERSE != 0;
    let mut freq = [0i64; 16];
    if rev {
        for i in 0..rec.l_seq() {
            freq[rb::seqi(rec, i) as usize] += 1;
        }
        freq[15] = rec.l_seq() as i64;
    }
    let e = rb::skip_aux(rec, mm).unwrap_or(rec.len());
    let s: Vec<u8> = rec[mm + 1..e].to_vec();
    let mut cp = 0usize;
    let mut mod_num = 0usize;
    st.canonical.clear();
    st.mm_count.clear();
    st.mm.clear();
    st.mm_end.clear();
    st.ml.clear();
    st.stride.clear();
    while at(&s, cp) != 0 {
        while at(&s, cp) != 0 {
            let mut btype = at(&s, cp);
            cp += 1;
            if !matches!(btype, b'A' | b'C' | b'G' | b'T' | b'U' | b'N') {
                return Err(());
            }
            if btype == b'U' {
                btype = b'T';
            }
            let btype = NT16[btype as usize];
            if at(&s, cp) != b'+' && at(&s, cp) != b'-' {
                return Err(());
            }
            cp += 1;
            let mut ms = cp;
            // C's `cp_end`: 0 stands for NULL (a real end is never at offset 0).
            let mut cp_end: usize = 0;
            if at(&s, cp).is_ascii_digit() {
                let (_, end, failed) = str2uint(&s, cp, 31);
                if end == cp || failed {
                    return Err(());
                }
                cp_end = end;
                cp = end;
                ms = cp - 1;
            } else {
                while at(&s, cp) != 0 && at(&s, cp).is_ascii_alphabetic() {
                    cp += 1;
                }
                if at(&s, cp) == 0 {
                    return Err(());
                }
            }
            let me = cp;
            if at(&s, cp) == b'.' || at(&s, cp) == b'?' {
                cp += 1;
            } else if at(&s, cp) != b',' && at(&s, cp) != b';' {
                return Err(());
            }
            let stride = me as i64 - ms as i64;
            let mut ndelta: i64 = 0;
            let delta: i64;
            if rev {
                let mut total_seq: i64 = 0;
                loop {
                    if at(&s, cp) == b',' {
                        cp += 1;
                    }
                    if at(&s, cp) == 0 || at(&s, cp) == b';' {
                        break;
                    }
                    let (d, end, failed) = str2uint(&s, cp, 31);
                    if end == cp || failed {
                        return Err(());
                    }
                    cp = end;
                    cp_end = end;
                    total_seq += d as i64 + 1;
                    ndelta += 1;
                }
                delta = freq[SEQI_RC[btype as usize] as usize] - total_seq;
            } else if at(&s, cp) == b',' {
                let (d, end, failed) = str2uint(&s, cp + 1, 31);
                if end == cp + 1 || failed {
                    return Err(());
                }
                delta = d as i64;
                cp_end = end;
            } else {
                delta = i32::MAX as i64;
                cp_end = cp;
            }
            for n in 0..me.saturating_sub(ms) as i64 {
                if delta < 0 {
                    return Err(());
                }
                st.canonical.push(btype);
                st.stride.push(stride);
                st.mm_count.push(delta);
                if rev {
                    st.mm.push(me + 1);
                    st.mm_end.push(cp_end);
                    st.ml.push(mlo.map(|m| m + n + (ndelta - 1) * stride));
                } else {
                    st.mm.push(cp_end);
                    st.mm_end.push(usize::MAX);
                    st.ml.push(mlo.map(|m| m + n));
                }
                mod_num += 1;
                if mod_num >= MAX_BASE_MOD {
                    return Err(());
                }
            }
            if let Some(m) = mlo.as_mut() {
                if rev {
                    *m += ndelta * stride;
                } else {
                    while at(&s, cp) != 0 && at(&s, cp) != b';' {
                        if at(&s, cp) == b',' {
                            *m += stride;
                        }
                        cp += 1;
                    }
                }
                if Some(*m) > ml_end {
                    return Err(());
                }
            } else if cp_end != 0 && rev {
                cp = cp_end;
            } else {
                while at(&s, cp) != 0 && at(&s, cp) != b';' {
                    cp += 1;
                }
            }
            if at(&s, cp) == 0 {
                return Err(());
            }
            cp += 1;
        }
    }
    if mlo.is_some() && mlo != ml_end {
        return Err(());
    }
    st.nmods = mod_num;
    st.s = s;
    Ok(())
}

/// `validate_MM`: walk the modifications with `bam_next_basemod`; `Err` when htslib returns
/// a negative value.
fn validate(rec: &[u8], st: &mut ModState) -> Result<(), ()> {
    let rev = rec.flag() & BAM_FREVERSE != 0;
    let l = rec.l_seq();
    loop {
        // bam_next_basemod
        let mut next = [0x7f7f7f7fi64; 16];
        let mut freq = [0i64; 16];
        for i in 0..st.nmods {
            let mut base = st.canonical[i] as usize;
            if rev {
                base = SEQI_RC[base] as usize;
            }
            if next[base] > st.mm_count[i] {
                next[base] = st.mm_count[i];
            }
        }
        let mut i = st.seq_pos;
        while i < l {
            let bc = rb::seqi(rec, i) as usize;
            if next[bc] <= freq[bc] || next[15] <= freq[15] {
                break;
            }
            freq[bc] += 1;
            if bc != 15 {
                freq[15] += 1;
            }
            i += 1;
        }
        st.seq_pos = i;
        for k in 0..st.nmods {
            let c = st.canonical[k] as usize;
            st.mm_count[k] -= freq[if rev { SEQI_RC[c] as usize } else { c }];
        }
        if l > 0 && st.seq_pos >= l {
            if !rev {
                for k in 0..st.nmods {
                    let ch = at(&st.s, st.mm[k]);
                    if st.mm_count[k] < 0x7f000000 || (ch != 0 && ch != b';') {
                        return Err(());
                    }
                }
            }
            return Ok(());
        }
        let r = mods_at_next_pos(rec, st);
        if r <= 0 {
            return Ok(());
        }
    }
}

/// `bam_mods_at_next_pos` (counting only).
fn mods_at_next_pos(rec: &[u8], st: &mut ModState) -> i64 {
    if st.seq_pos >= rec.l_seq() {
        return 0;
    }
    let rev = rec.flag() & BAM_FREVERSE != 0;
    let mut base = rb::seqi(rec, st.seq_pos);
    st.seq_pos += 1;
    if rev {
        base = SEQI_RC[base as usize];
    }
    let mut n = 0i64;
    let mut i = 0usize;
    while i < st.nmods {
        if st.canonical[i] != base && st.canonical[i] != 15 {
            i += 1;
            continue;
        }
        let was = st.mm_count[i];
        st.mm_count[i] -= 1;
        if was > 0 {
            i += 1;
            continue;
        }
        let mm_ptr = st.mm[i];
        n += 1;
        if let Some(m) = st.ml[i].as_mut() {
            *m += if rev { -st.stride[i] } else { st.stride[i] };
        }
        let mut failed = false;
        if rev {
            if st.mm_end[i] == 0 || st.mm_end[i] - 1 < st.mm[i] {
                return -1;
            }
            let mut cp = st.mm_end[i] - 1;
            while cp != st.mm[i] {
                if at(&st.s, cp) == b',' {
                    break;
                }
                cp -= 1;
            }
            st.mm_end[i] = cp;
            if cp != st.mm[i] {
                let (v, _, f) = str2uint(&st.s, cp + 1, 31);
                st.mm_count[i] = v as i32 as i64;
                failed = f;
            } else {
                st.mm_count[i] = i32::MAX as i64;
            }
        } else if at(&st.s, st.mm[i]) == b',' {
            let (v, end, f) = str2uint(&st.s, st.mm[i] + 1, 31);
            st.mm_count[i] = v as i32 as i64;
            st.mm[i] = end;
            failed = f;
        } else {
            st.mm_count[i] = i32::MAX as i64;
        }
        if failed {
            return -1;
        }
        let mut j = i + 1;
        while j < st.nmods && st.mm[j] == mm_ptr {
            n += 1;
            st.mm_count[j] = st.mm_count[i];
            st.mm[j] = st.mm[i];
            if let Some(m) = st.ml[j].as_mut() {
                *m += if rev { -st.stride[j] } else { st.stride[j] };
            }
            j += 1;
        }
        i = j;
    }
    n
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn str2uint_like_htslib() {
        assert_eq!(str2uint(b"123,", 0, 31), (123, 3, false));
        assert_eq!(str2uint(b"2147483647;", 0, 31), (2147483647, 10, false));
        assert_eq!(str2uint(b"2147483648;", 0, 31), (2147483647, 10, true));
        assert_eq!(str2uint(b"+5", 0, 31), (5, 2, false));
        assert_eq!(str2uint(b"x", 0, 31), (0, 0, false));
    }
}
