//! BAQ (per-Base Alignment Quality): htslib 1.25 `probaln_glocal` (probaln.c),
//! `sam_prob_realn` and `sam_cap_mapq` (realn.c).
//!
//! The floating point work is done in the same order and precision as htslib's optimised C
//! (no fused multiply-add, `float` parameters where htslib has them), so the qualities come out
//! bit-identical. Buffers are kept between reads instead of allocated per read.

use super::bam::{
    BAM_CDEL, BAM_CDIFF, BAM_CEQUAL, BAM_CHARD_CLIP, BAM_CINS, BAM_CMATCH, BAM_CREF_SKIP,
    BAM_CSOFT_CLIP, BAM_FUNMAP, Bam, SEQ_NT16_INT, SEQ_NT16_TABLE,
};

pub const BAQ_APPLY: i32 = 1;
pub const BAQ_EXTEND: i32 = 2;
pub const BAQ_REDO: i32 = 4;
const BAQ_ILLUMINA: i32 = 1 << 3;

const EI: f64 = 0.25;
const EM: f64 = 0.333_333_333_33;

/// `probaln_par_t`
#[derive(Clone, Copy, Debug)]
pub struct Par {
    pub d: f32,
    pub e: f32,
    pub bw: i32,
}

fn qual2prob() -> &'static [f32; 256] {
    static T: std::sync::OnceLock<[f32; 256]> = std::sync::OnceLock::new();
    T.get_or_init(|| {
        let mut t = [0f32; 256];
        for (i, v) in t.iter_mut().enumerate() {
            *v = 10f64.powf(-(i as f64) / 10.0) as f32;
        }
        t
    })
}

/// `seq_nt16_int[seq_nt16_table[c]]` for a reference character.
fn ref_code() -> &'static [u8; 256] {
    static T: std::sync::OnceLock<[u8; 256]> = std::sync::OnceLock::new();
    T.get_or_init(|| {
        let mut t = [0u8; 256];
        for (c, v) in t.iter_mut().enumerate() {
            *v = SEQ_NT16_INT[SEQ_NT16_TABLE[c] as usize];
        }
        t
    })
}

/// C's `(int)x` on x86-64 (`cvttsd2si`): NaN and out-of-range values give `INT_MIN`.
#[inline]
fn c_int(x: f64) -> i32 {
    if x.is_nan() || x >= 2_147_483_648.0 || x <= -2_147_483_649.0 {
        i32::MIN
    } else {
        x as i32
    }
}

/// Maximum scratch buffer elements retained across [`Baq::glocal`] calls (8 MiB per `f64`
/// matrix buffer). Short and normal reads reuse the buffers with zero reallocation, while
/// outlier long/wide-band reads release their multi-megabyte buffers back to the allocator.
const MAX_RETAIN_ELEMS: usize = 1 << 20;

/// Reusable work space for [`Baq::realn`] and [`Baq::glocal`].
#[derive(Default)]
pub struct Baq {
    f: Vec<f64>,
    b: Vec<f64>,
    s: Vec<f64>,
    qual: Vec<f32>,
    pub state: Vec<i32>,
    pub q: Vec<u8>,
    tseq: Vec<u8>,
    tref: Vec<u8>,
    bq: Vec<u8>,
    left: Vec<u8>,
    qbuf: Vec<u8>,
}

/// Zero the cells of forward row `i` (band ending at `end`) that the next row (or, for the
/// `last` row, the final sum) reads without this row writing them.
#[inline]
fn zero_edges(fi: &mut [f64], bw: i32, i: i32, end: i32, last: bool) {
    let n = fi.len().min(6);
    fi[..n].fill(0.0);
    let hi = set_u(bw, i, end) + 3;
    if last {
        if hi < fi.len() {
            fi[hi..].fill(0.0);
        }
    } else {
        for v in fi.iter_mut().skip(hi).take(3) {
            *v = 0.0;
        }
    }
}

#[inline]
fn set_u(bw: i32, i: i32, k: i32) -> usize {
    let x = (i - bw).max(0);
    ((k - x + 1) * 3) as usize
}

/// One row of the backward pass (everything but the row buffers).
struct BackRow<'a> {
    ev: [f64; 4],
    qyi1: u8,
    m: &'a [f64; 9],
    e1: f64,
    e4: f64,
    n: f64,
    lr: usize,
}

impl BackRow<'_> {
    /// # Safety
    /// `xi + 2 < bi.len()`, `yi + 1 < bi1.len()` and (if `end < lr`) `yi + 3 < bi1.len()`,
    /// `beg <= end`, `beg >= 1`, `end <= lr`, `lr <= rf.len()`, and xi, yi are the cells of
    /// `k = end`.
    #[inline(always)]
    #[allow(clippy::too_many_arguments)]
    unsafe fn run<const Y: bool>(
        &self,
        bi: &mut [f64],
        bi1: &[f64],
        rf: &[u8],
        mut xi_5: f64,
        beg: usize,
        end: usize,
        mut xi: usize,
        mut yi: usize,
    ) {
        let m = self.m;
        let (e1, e4, n) = (self.e1, self.e4, self.n);
        let mut k = end;
        // SAFETY: see the function contract.
        unsafe {
            if k >= self.lr {
                // ee = 0 past the reference end.
                let ee = 0.0;
                let b1 = *bi1.get_unchecked(yi + 1);
                let v1 = ee * m[3] + e4 * b1;
                let v0 = ee * m[0] + e1 * b1 + m[2] * xi_5;
                let v2 = if Y {
                    ee * m[6] + m[8] * xi_5
                } else {
                    (ee * m[6] + m[8] * xi_5) * 0.0
                };
                xi_5 = v2;
                *bi.get_unchecked_mut(xi + 1) = v1 * n;
                *bi.get_unchecked_mut(xi) = v0 * n;
                *bi.get_unchecked_mut(xi + 2) = v2 * n;
                if k == beg {
                    return;
                }
                k -= 1;
                xi = xi.wrapping_sub(3);
                yi = yi.wrapping_sub(3);
            }
            loop {
                let r = *rf.get_unchecked(k);
                let ee = *self.ev.get_unchecked(
                    (usize::from((r | self.qyi1) > 3) << 1) | usize::from(r == self.qyi1),
                ) * *bi1.get_unchecked(yi + 3);
                let b1 = *bi1.get_unchecked(yi + 1);
                let v1 = ee * m[3] + e4 * b1;
                let v0 = ee * m[0] + e1 * b1 + m[2] * xi_5;
                let v2 = if Y {
                    ee * m[6] + m[8] * xi_5
                } else {
                    (ee * m[6] + m[8] * xi_5) * 0.0
                };
                xi_5 = v2;
                *bi.get_unchecked_mut(xi + 1) = v1 * n;
                *bi.get_unchecked_mut(xi) = v0 * n;
                *bi.get_unchecked_mut(xi + 2) = v2 * n;
                if k == beg {
                    return;
                }
                k -= 1;
                xi = xi.wrapping_sub(3);
                yi = yi.wrapping_sub(3);
            }
        }
    }
}

impl Baq {
    /// `probaln_glocal` with `state` and `q` wanted: fills `self.state` and `self.q` (length
    /// `query.len()`). Returns the phred-scaled likelihood, or `None` (INT_MIN) on bad input.
    pub fn glocal(&mut self, rf: &[u8], query: &[u8], iqual: &[u8], c: &Par) -> Option<i32> {
        if rf.len() > i32::MAX as usize
            || query.len() >= (i32::MAX - 2) as usize
            || iqual.len() < query.len()
        {
            return None;
        }
        let l_ref = rf.len() as i32;
        let l_query = query.len() as i32;
        self.state.clear();
        self.state.resize(query.len(), 0);
        self.q.clear();
        self.q.resize(query.len(), 0);
        if l_ref == 0 || l_query == 0 {
            return Some(0);
        }
        let mut bw = l_ref.max(l_query);
        if bw > c.bw {
            bw = c.bw;
        }
        if bw < (l_ref - l_query).abs() {
            bw = (l_ref - l_query).abs();
        }
        let bw2 = i64::from(bw) * 2 + 1;
        let i_dim = if bw2 < i64::from(l_ref) {
            (bw2 as usize).checked_mul(3)?.checked_add(6)?
        } else {
            (l_ref as usize).checked_mul(3)?.checked_add(6)?
        };
        let lq = l_query as usize;
        let total = (lq + 1).checked_mul(i_dim)?;
        // htslib callocs both matrices. Here they keep whatever the last read left, and the
        // cells htslib reads before writing (so sees as zero) are zeroed as each row is done:
        // forward row i reads row i - 1 inside its band, cells 0..6 and the three cells after
        // the band; the last forward row is read everywhere; backward row i reads row i + 1
        // inside its band and cell 1. Row 1 leaves its deletion cells unset.
        let f = &mut self.f;
        if f.len() < total {
            f.resize(total, 0.0);
        }
        let b = &mut self.b;
        if b.len() < total {
            b.resize(total, 0.0);
        }
        let s = &mut self.s;
        s.clear();
        s.resize(lq + 2, 0.0);
        let q2p = qual2prob();
        let qual = &mut self.qual;
        qual.clear();
        qual.extend(iqual[..lq].iter().map(|&x| q2p[x as usize]));

        let sm = 1.0 / (2 * i64::from(l_query) + 2) as f64;
        let si = sm;
        let (d, e) = (c.d, c.e);
        let m: [f64; 9] = [
            f64::from((1.0f32 - d) - d) * (1.0 - sm),
            f64::from(d) * (1.0 - sm),
            f64::from(d) * (1.0 - sm),
            f64::from(1.0f32 - e) * (1.0 - si),
            f64::from(e) * (1.0 - si),
            0.0,
            f64::from(1.0f32 - e),
            0.0,
            f64::from(e),
        ];
        let b_m = f64::from((1.0f32 - d) / l_ref as f32);
        let b_i = f64::from(d / l_ref as f32);

        // forward
        f[set_u(bw, 0, 0)] = 1.0;
        s[0] = 1.0;
        {
            let fi = &mut f[i_dim..2 * i_dim];
            let end = l_ref.min(bw.saturating_add(1));
            zero_edges(fi, bw, 1, end, lq == 1);
            let mut sum = 0.0f64;
            let q0 = f64::from(qual[0]);
            for k in 1..=end {
                let r = rf[(k - 1) as usize];
                let ev = if r > 3 || query[0] > 3 {
                    1.0
                } else if r == query[0] {
                    1.0 - q0
                } else {
                    q0 * EM
                };
                let u = set_u(bw, 1, k);
                fi[u] = ev * b_m;
                fi[u + 1] = EI * b_i;
                fi[u + 2] = 0.0;
                sum += fi[u] + fi[u + 1];
            }
            s[1] = sum;
        }
        for i in 2..=l_query {
            let (prev, cur) = f.split_at_mut(i as usize * i_dim);
            let fi1 = &prev[(i as usize - 1) * i_dim..];
            let fi = &mut cur[..i_dim];
            let qli = f64::from(qual[(i - 1) as usize]);
            let beg = 1.max(i - bw);
            let end = l_ref.min(i.saturating_add(bw));
            let qyi = query[(i - 1) as usize];
            let ev = [qli * EM, 1.0 - qli, 1.0, 1.0];
            let mm = 1.0 / s[(i - 1) as usize];
            let xm = [
                mm * m[0],
                mm * m[3],
                mm * m[6],
                EI * mm * m[1],
                EI * mm * m[4],
            ];
            let mut xi = set_u(bw, i, beg);
            let mut yi = set_u(bw, i - 1, beg - 1);
            let mut sum = 0.0f64;
            zero_edges(fi, bw, i, end, i == l_query);
            if beg <= end {
                // Every cell this row touches, checked once (the band always fits a row).
                assert!(
                    set_u(bw, i, end) + 2 < fi.len() && set_u(bw, i - 1, end - 1) + 4 < fi1.len()
                );
                assert!(end as usize <= rf.len() && beg >= 1);
                // SAFETY: indices are within the bounds asserted above: xi and yi grow by 3 per
                // step up to their values at `k = end`, and `k - 1` stays in `0..end`.
                unsafe {
                    // htslib reads these two cells of the (zeroed) row before writing them.
                    let mut l_x0 = m[2] * 0.0;
                    let mut l_x2 = m[8] * 0.0;
                    let (kb, ke) = (beg as usize, end as usize);
                    for k in kb..=ke {
                        let r = *rf.get_unchecked(k - 1);
                        let cond = (usize::from((r | qyi) > 3) << 1) | usize::from(r == qyi);
                        let z0 = xm[0] * *fi1.get_unchecked(yi);
                        let z1 = xm[1] * *fi1.get_unchecked(yi + 1);
                        let z2 = xm[2] * *fi1.get_unchecked(yi + 2);
                        let z3 = xm[3] * *fi1.get_unchecked(yi + 3);
                        let z4 = xm[4] * *fi1.get_unchecked(yi + 4);
                        let x0 = *ev.get_unchecked(cond) * (z0 + z1 + z2);
                        let x1 = z3 + z4;
                        let x2 = l_x0 + l_x2;
                        *fi.get_unchecked_mut(xi) = x0;
                        *fi.get_unchecked_mut(xi + 1) = x1;
                        *fi.get_unchecked_mut(xi + 2) = x2;
                        sum += x0 + x1 + x2;
                        l_x0 = m[2] * x0;
                        l_x2 = m[8] * x2;
                        xi += 3;
                        yi += 3;
                    }
                }
            }
            s[i as usize] = sum;
        }
        {
            let mm = 1.0 / s[lq];
            let row = &f[lq * i_dim..];
            let mut sum = 0.0f64;
            for k in 1..=l_ref {
                let u = set_u(bw, l_query, k);
                if u < 3 || u >= i_dim {
                    continue;
                }
                sum += mm * row[u] * sm + mm * row[u + 1] * si;
            }
            s[lq + 1] = sum;
        }
        let pr = {
            let mut p = 1.0f64;
            let mut pr1 = 0.0f64;
            for &sv in s.iter().take(lq + 2) {
                p *= sv;
                if p < 1e-100 {
                    pr1 += -4.343 * p.ln();
                    p = 1.0;
                }
            }
            pr1 += -4.343 * (p * f64::from(l_ref) * f64::from(l_query)).ln();
            c_int(pr1 + 0.499)
        };

        // backward
        {
            let row = &mut b[lq * i_dim..(lq + 1) * i_dim];
            row[..3].fill(0.0);
            for k in 1..=l_ref {
                let u = set_u(bw, l_query, k);
                if u < 3 || u >= i_dim {
                    continue;
                }
                row[u] = sm / s[lq] / s[lq + 1];
                row[u + 1] = si / s[lq] / s[lq + 1];
            }
        }
        let e1 = EI * m[1];
        let e4 = EI * m[4];
        for i in (1..l_query).rev() {
            let beg = 1.max(i - bw);
            let end = l_ref.min(i.saturating_add(bw));
            let (lo, hi) = b.split_at_mut((i as usize + 1) * i_dim);
            let bi = &mut lo[i as usize * i_dim..];
            let bi1 = &hi[..i_dim];
            if beg > end {
                // An empty row is all zeros in htslib (cannot happen: bw >= |l_ref - l_query|).
                bi.fill(0.0);
                continue;
            }
            bi[..3].fill(0.0);
            let qli1 = f64::from(qual[i as usize]);
            let qyi1 = query[i as usize];
            // Row i + 1 is read up to cell `set_u(end) + 1`, and `set_u(end + 1)` unless the
            // band ends at the reference end.
            let top = set_u(bw, i + 1, end) + if end < l_ref { 3 } else { 1 };
            assert!(set_u(bw, i, end) + 2 < bi.len() && top < bi1.len());
            let rw = BackRow {
                ev: [qli1 * EM, 1.0 - qli1, 1.0, 1.0],
                qyi1,
                m: &m,
                e1,
                e4,
                n: 1.0 / s[i as usize],
                lr: l_ref as usize,
            };
            // htslib starts from `bi[set_u(end) + 5]`, which is never written: it is past the
            // band, or (with a narrow reference) cell 2 of row i + 1.
            // SAFETY: xi and yi are largest at `k = end`, asserted in bounds above; `rf[k]` is
            // read only for `k < l_ref`.
            unsafe {
                let (xi, yi) = (set_u(bw, i, end), set_u(bw, i + 1, end));
                // `* y` with y = 1.0 is exact, so row i > 1 skips it (one multiply less on the
                // loop-carried chain).
                if i > 1 {
                    rw.run::<true>(bi, bi1, rf, 0.0, beg as usize, end as usize, xi, yi);
                } else {
                    rw.run::<false>(bi, bi1, rf, 0.0, beg as usize, end as usize, xi, yi);
                }
            }
        }
        // MAP
        for i in 1..=l_query {
            let fi = &f[i as usize * i_dim..(i as usize + 1) * i_dim];
            let bi = &b[i as usize * i_dim..(i as usize + 1) * i_dim];
            let beg = 1.max(i - bw);
            let end = l_ref.min(i.saturating_add(bw));
            let mm = 1.0 / s[i as usize];
            let mut sum = 0.0f64;
            let mut max = 0.0f64;
            let mut max_k: i32 = -1;
            let mut u = set_u(bw, i, beg);
            let (beg, end) = (beg as u32, end as u32);
            if beg <= end {
                assert!(set_u(bw, i, end as i32) + 1 < i_dim);
                // SAFETY: u is largest at `k = end`, asserted in bounds above.
                unsafe {
                    for k in beg..=end {
                        let k = k as i32;
                        let z1 = mm * *fi.get_unchecked(u) * *bi.get_unchecked(u);
                        let z2 = mm * *fi.get_unchecked(u + 1) * *bi.get_unchecked(u + 1);
                        let which = z2 > z1;
                        let zm = if which { z2 } else { z1 };
                        // Branch-free `if zm > max { max = zm; max_k = ... }` (max is never NaN).
                        let gt = zm > max;
                        max = if gt { zm } else { max };
                        max_k = if gt {
                            ((k - 1) << 2) | i32::from(which)
                        } else {
                            max_k
                        };
                        sum += z1 + z2;
                        u += 3;
                    }
                }
            }
            max /= sum;
            self.state[(i - 1) as usize] = max_k;
            let kq = c_int(-4.343 * (1.0 - max).ln() + 0.499);
            self.q[(i - 1) as usize] = if kq > 100 { 99 } else { kq as u8 };
        }
        if self.f.capacity() > MAX_RETAIN_ELEMS {
            self.f = Vec::new();
        }
        if self.b.capacity() > MAX_RETAIN_ELEMS {
            self.b = Vec::new();
        }
        if self.s.capacity() > MAX_RETAIN_ELEMS {
            self.s = Vec::new();
        }
        if self.qual.capacity() > MAX_RETAIN_ELEMS {
            self.qual = Vec::new();
        }
        Some(pr)
    }

    /// `sam_prob_realn(b, ref, ref_len, flag)`. `rf` is the whole reference sequence (as text).
    /// Returns htslib's code (0 done, -1 nothing to do, -3 already done, -4 failure).
    pub fn realn(&mut self, b: &mut Bam, rf: &[u8], flag: i32) -> i32 {
        let apply = flag & BAQ_APPLY != 0;
        let extend = flag & BAQ_EXTEND != 0;
        let redo = flag & BAQ_REDO != 0;
        let system = flag & (0xff << 3);
        let ref_len = rf.len() as i64;
        let l_qseq = b.l_qseq();
        let mut conf = Par {
            d: 0.001,
            e: 0.1,
            bw: 10,
        };
        if l_qseq > 1000 || system > BAQ_ILLUMINA {
            conf.d = 1e-7;
            conf.e = 1e-1;
        }
        if b.flag() & BAM_FUNMAP != 0 || l_qseq == 0 || b.qual_at(0) == 0xff {
            return -1;
        }
        let tag_ok = |v: &[u8]| -> bool {
            v[0] == b'Z' && v[1..].iter().position(|&c| c == 0).unwrap_or(v.len() - 1) == l_qseq
        };
        let mut has_bq = false;
        let mut fix_bq = false;
        if let Some(v) = b.aux_get(b"BQ") {
            has_bq = true;
            if !redo && !tag_ok(v) {
                fix_bq = true;
            }
        }
        let mut has_zq = false;
        if let Some(v) = b.aux_get(b"ZQ") {
            if !tag_ok(v) {
                return -4;
            }
            has_zq = true;
        }
        if has_bq && redo {
            b.aux_del(b"BQ");
            has_bq = false;
        }
        if has_bq && has_zq {
            b.aux_del(b"ZQ");
            has_zq = false;
        }
        if !has_zq && fix_bq {
            b.aux_del(b"BQ");
            has_bq = false;
        }
        if has_bq || has_zq {
            if (apply && has_zq) || (!apply && has_bq) {
                return -3;
            }
            if has_bq && apply {
                if let Some(at) = b.aux_z_offset(b"BQ") {
                    let tag: Vec<u8> = b.data[at..at + l_qseq].to_vec();
                    let qual = b.qual_mut();
                    for (q, &t) in qual.iter_mut().zip(&tag) {
                        *q = if i32::from(*q) + 64 < i32::from(t) {
                            0
                        } else {
                            (i32::from(*q) - (i32::from(t) - 64)) as u8
                        };
                    }
                    b.aux_rename(b"BQ", b"ZQ");
                }
            } else if has_zq
                && !apply
                && let Some(at) = b.aux_z_offset(b"ZQ")
            {
                let tag: Vec<u8> = b.data[at..at + l_qseq].to_vec();
                let qual = b.qual_mut();
                for (q, &t) in qual.iter_mut().zip(&tag) {
                    *q = (i32::from(*q) + (i32::from(t) - 64)) as u8;
                }
                b.aux_rename(b"ZQ", b"BQ");
            }
            return 0;
        }
        // the start and end of the alignment
        let pos = b.pos();
        let (mut x, mut y) = (pos, 0i64);
        let (mut yb, mut ye, mut xb, mut xe) = (-1i64, -1i64, -1i64, -1i64);
        for &c in &b.cigar {
            let (op, l) = (c & 0xf, i64::from(c >> 4));
            match op {
                BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                    if yb < 0 {
                        yb = y;
                    }
                    if xb < 0 {
                        xb = x;
                    }
                    ye = y + l;
                    xe = x + l;
                    x += l;
                    y += l;
                }
                BAM_CSOFT_CLIP | BAM_CINS => y += l,
                BAM_CDEL => x += l,
                BAM_CREF_SKIP => return -1,
                _ => {}
            }
        }
        if xb == -1 {
            return -1;
        }
        // xb, xe, ... are `int` in htslib.
        let (mut xb, mut xe, yb, ye) = (xb as i32, xe as i32, yb as i32, ye as i32);
        // C `int` arithmetic: a corrupt CIGAR can overflow it, which wraps (as the release
        // build always did; spelled out so overflow-checked builds agree).
        let lq = l_qseq as i32;
        let mut bw = 7;
        let diff = xe
            .wrapping_sub(xb)
            .wrapping_sub(ye.wrapping_sub(yb))
            .wrapping_abs();
        if diff > bw {
            bw = diff.wrapping_add(3);
        }
        conf.bw = bw;
        xb = xb.wrapping_sub(yb.wrapping_add(bw / 2));
        if xb < 0 {
            xb = 0;
        }
        xe = xe.wrapping_add(lq.wrapping_sub(ye).wrapping_add(bw / 2));
        if xe.wrapping_sub(xb).wrapping_sub(lq) > bw {
            xb = xb.wrapping_add(xe.wrapping_sub(xb).wrapping_sub(lq).wrapping_sub(bw) / 2);
            xe = xe.wrapping_sub(xe.wrapping_sub(xb).wrapping_sub(lq).wrapping_sub(bw) / 2);
        }
        // glocal
        self.bq.clear();
        self.bq.extend_from_slice(b.qual());
        self.tseq.clear();
        for &p in b.seq() {
            self.tseq.push(SEQ_NT16_INT[usize::from(p >> 4)]);
            self.tseq.push(SEQ_NT16_INT[usize::from(p & 15)]);
        }
        // bam_seqi past a short sequence field reads 0 here (see `Bam::seqi`).
        self.tseq.resize(l_qseq, SEQ_NT16_INT[0]);
        self.tref.clear();
        let mut i = xb;
        while i < xe {
            if i64::from(i) >= ref_len || rf[i as usize] == 0 {
                xe = i;
                break;
            }
            self.tref.push(ref_code()[rf[i as usize] as usize]);
            i += 1;
        }
        // `xe - xb < 0` in C `int` (wrapping). A span that only looks non-negative after
        // wrapping, longer than the reference read, makes htslib read past its buffer: -4 here.
        let span = xe.wrapping_sub(xb);
        if span < 0 || span as usize > self.tref.len() {
            return -4;
        }
        let tref = std::mem::take(&mut self.tref);
        let tseq = std::mem::take(&mut self.tseq);
        let mut qual = std::mem::take(&mut self.qbuf);
        qual.clear();
        qual.extend_from_slice(b.qual());
        let r = self.glocal(&tref[..span as usize], &tseq, &qual, &conf);
        self.tref = tref;
        self.tseq = tseq;
        // htslib checks for INT_MIN, which a NaN likelihood also gives.
        if matches!(r, None | Some(i32::MIN)) {
            return -4;
        }
        let xb64 = i64::from(xb);
        let (state, q, bq) = (&self.state, &self.q, &mut self.bq);
        let n_cigar = b.cigar.len();
        if !extend {
            let (mut x, mut y) = (pos, 0usize);
            for &c in &b.cigar {
                let (op, mut l) = (c & 0xf, (c >> 4) as usize);
                if l == 0 {
                    continue;
                }
                match op {
                    BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                        if l > l_qseq - y {
                            l = l_qseq - y;
                        }
                        for i in y..y + l {
                            if (state[i] & 3) != 0
                                || i64::from(state[i] >> 2) != x - xb64 + (i - y) as i64
                            {
                                bq[i] = 0;
                            } else {
                                bq[i] = bq[i].min(q[i]);
                            }
                        }
                        x += l as i64;
                        y += l;
                    }
                    BAM_CSOFT_CLIP | BAM_CINS => {
                        if l > l_qseq - y {
                            l = l_qseq - y;
                        }
                        y += l;
                    }
                    BAM_CDEL => x += l as i64,
                    _ => {}
                }
            }
            for i in 0..l_qseq {
                bq[i] = qual[i].wrapping_sub(bq[i]).wrapping_add(64);
            }
        } else {
            let left = &mut self.left;
            if left.len() < l_qseq {
                left.resize(l_qseq, 0);
            }
            let (mut x, mut y) = (pos, 0usize);
            let mut len = 0usize;
            for k in 0..n_cigar {
                let c = b.cigar[k];
                let op = c & 0xf;
                let mut l = (c >> 4) as usize;
                let is_m = matches!(op, BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF);
                if is_m {
                    if k + 1 < n_cigar {
                        let next = b.cigar[k + 1] & 0xf;
                        if matches!(next, BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF) {
                            len += l;
                            continue;
                        }
                    }
                    l += len;
                    len = 0;
                }
                if l == 0 {
                    continue;
                }
                if is_m {
                    if l > l_qseq - y {
                        l = l_qseq - y;
                    }
                    if l > 0 {
                        let base = x - xb64;
                        let bqs = &mut bq[y..y + l];
                        let left = &mut left[..l];
                        for (j, ((o, &st), &qv)) in bqs
                            .iter_mut()
                            .zip(&state[y..y + l])
                            .zip(&q[y..y + l])
                            .enumerate()
                        {
                            *o = if (st & 3) != 0 || i64::from(st >> 2) != base + j as i64 {
                                0
                            } else {
                                qv
                            };
                        }
                        // min(running max from the left, running max from the right)
                        let mut acc = 0u8;
                        for (lv, &v) in left.iter_mut().zip(bqs.iter()) {
                            acc = acc.max(v);
                            *lv = acc;
                        }
                        let mut acc = 0u8;
                        for (o, &lv) in bqs.iter_mut().zip(left.iter()).rev() {
                            acc = acc.max(*o);
                            *o = lv.min(acc);
                        }
                    }
                    x += l as i64;
                    y += l;
                } else if op == BAM_CSOFT_CLIP || op == BAM_CINS {
                    if l > l_qseq - y {
                        l = l_qseq - y;
                    }
                    y += l;
                } else if op == BAM_CDEL {
                    x += l as i64;
                }
            }
            for i in 0..l_qseq {
                // C int arithmetic stored in a uint8_t: wraps above 255.
                bq[i] = qual[i].saturating_sub(bq[i]).wrapping_add(64);
            }
        }
        let mut tag = std::mem::take(&mut self.bq);
        if apply {
            let qm = b.qual_mut();
            for (qv, &t) in qm.iter_mut().zip(&tag) {
                *qv = qv.wrapping_sub(t.wrapping_sub(64));
            }
            tag.push(0);
            b.aux_append(b"ZQ", b'Z', &tag);
        } else {
            tag.push(0);
            b.aux_append(b"BQ", b'Z', &tag);
        }
        tag.clear();
        self.bq = tag;
        self.qbuf = qual;
        0
    }
}

/// `sam_cap_mapq(b, ref, ref_len, thres)`: the capped mapping quality, or -1 to skip the read.
pub fn cap_mapq(b: &Bam, rf: &[u8], thres: i32) -> i32 {
    let thres = if thres < 0 { 40 } else { thres };
    let ref_len = rf.len() as i64;
    let at = |p: i64| -> u8 {
        if p >= ref_len || p < 0 {
            0
        } else {
            rf[p as usize]
        }
    };
    // `mm`, `q`, `len`, `clip_q` and the query offset `y` are C `int`s: they wrap. A wrapped
    // (negative) `y` indexes the bytes before the qualities, as htslib does.
    let (mut mm, mut q, mut len, mut clip_q) = (0i32, 0i32, 0i32, 0i32);
    let (mut x, mut y) = (b.pos(), 0i32);
    'cig: for &c in &b.cigar {
        let (op, l) = (c & 0xf, i64::from(c >> 4));
        match op {
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                let mut j = 0;
                // The bases up to the reference end (or a NUL), all inside the read: one tight
                // loop over the slices. Anything else takes the base-by-base loop below.
                let n = if x < 0 || x >= ref_len || l <= 0 {
                    0
                } else {
                    let s = &rf[x as usize..][..(l.min(ref_len - x)) as usize];
                    s.iter().position(|&c| c == 0).unwrap_or(s.len())
                };
                let y0 = y as usize;
                if n > 0 && y >= 0 && y0 + n <= b.l_qseq() {
                    let (seq, qual) = (b.seq(), &b.qual()[y0..y0 + n]);
                    for (k, (&r, &qz)) in rf[x as usize..][..n].iter().zip(qual).enumerate() {
                        let z = y0 + k;
                        let c1 = (seq[z >> 1] >> ((!z & 1) << 2)) & 0xf;
                        let c2 = SEQ_NT16_TABLE[r as usize];
                        if c2 != 15 && c1 != 15 && qz >= 13 {
                            len = len.wrapping_add(1);
                            if c1 != 0 && c1 != c2 {
                                mm = mm.wrapping_add(1);
                                q = q.wrapping_add(i32::from(qz.min(33)));
                            }
                        }
                    }
                    j = n as i64;
                }
                while j < l {
                    let z = y.wrapping_add(j as i32);
                    if x + j >= ref_len || at(x + j) == 0 {
                        break;
                    }
                    let c1 = b.seqi_c(z);
                    let c2 = SEQ_NT16_TABLE[at(x + j) as usize];
                    let qz = b.qual_at_c(z);
                    // C `int` sums: they wrap.
                    if c2 != 15 && c1 != 15 && qz >= 13 {
                        len = len.wrapping_add(1);
                        if c1 != 0 && c1 != c2 && qz >= 13 {
                            mm = mm.wrapping_add(1);
                            q = q.wrapping_add(i32::from(qz.min(33)));
                        }
                    }
                    j += 1;
                }
                if j < l {
                    break 'cig;
                }
                x += l;
                y = y.wrapping_add(l as i32);
                len = len.wrapping_add(l as i32);
            }
            BAM_CDEL => {
                let mut j = 0;
                while j < l {
                    if x + j >= ref_len || at(x + j) == 0 {
                        break;
                    }
                    j += 1;
                }
                if j < l {
                    break 'cig;
                }
                x += l;
            }
            BAM_CSOFT_CLIP => {
                // `qual[y + j]` for j < l, `y + j` wrapping as a C `int`. Outside the record
                // every quality reads as 0: sum only the bytes that are there (a huge clip
                // would otherwise loop hundreds of millions of times).
                let (lo, hi) = b.qual_c_range();
                let (mut start, mut left) = (i64::from(y), l);
                while left > 0 {
                    // Up to i32::MAX, then on from i32::MIN.
                    let seg = left.min(i64::from(i32::MAX) - start + 1);
                    for z in start.max(lo)..(start + seg).min(hi) {
                        clip_q = clip_q.wrapping_add(i32::from(b.qual_at_c(z as i32)));
                    }
                    left -= seg;
                    start = i64::from(i32::MIN);
                }
                y = y.wrapping_add(l as i32);
            }
            BAM_CHARD_CLIP => clip_q = clip_q.wrapping_add((l as i32).wrapping_mul(13)),
            BAM_CINS => y = y.wrapping_add(l as i32),
            BAM_CREF_SKIP => x += l,
            _ => {}
        }
    }
    let mut t = 1.0f64;
    for i in 0..mm {
        t *= f64::from(len) / f64::from(i + 1);
    }
    t = f64::from(q) - 4.343 * t.ln() + f64::from(clip_q) / 5.0;
    if t > f64::from(thres) {
        return -1;
    }
    if t < 0.0 {
        t = 0.0;
    }
    t = ((f64::from(thres) - t) / f64::from(thres)).sqrt() * f64::from(thres);
    c_int(t + 0.499)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn glocal_rejects_short_iqual() {
        let mut baq = Baq::default();
        let par = Par {
            d: 0.001,
            e: 0.1,
            bw: 10,
        };
        assert_eq!(
            baq.glocal(&[0, 1, 2, 3], &[0, 1, 2, 3], &[30, 30], &par),
            None
        );
    }

    #[test]
    fn glocal_shrinks_oversized_buffers_and_retains_normal_ones() {
        let mut baq = Baq::default();
        let par_small = Par {
            d: 0.001,
            e: 0.1,
            bw: 10,
        };
        let rf_small = vec![0u8; 150];
        let q_small = vec![0u8; 150];
        let iq_small = vec![30u8; 150];
        assert!(
            baq.glocal(&rf_small, &q_small, &iq_small, &par_small)
                .is_some()
        );
        assert!(baq.f.capacity() > 0 && baq.f.capacity() <= MAX_RETAIN_ELEMS);
        assert!(baq.b.capacity() > 0 && baq.b.capacity() <= MAX_RETAIN_ELEMS);

        // 25_001 * (51 * 3 + 6) = 3_975_159 > MAX_RETAIN_ELEMS (1 << 20).
        let par_big = Par {
            d: 0.001,
            e: 0.1,
            bw: 25,
        };
        let rf_big = vec![0u8; 25_000];
        let q_big = vec![0u8; 25_000];
        let iq_big = vec![30u8; 25_000];
        assert!(baq.glocal(&rf_big, &q_big, &iq_big, &par_big).is_some());
        assert_eq!(baq.state.len(), 25_000);
        assert_eq!(baq.q.len(), 25_000);
        assert_eq!(baq.f.capacity(), 0);
        assert_eq!(baq.b.capacity(), 0);

        // Subsequent normal read works cleanly after buffers were released.
        assert!(
            baq.glocal(&rf_small, &q_small, &iq_small, &par_small)
                .is_some()
        );
        assert!(baq.f.capacity() > 0 && baq.f.capacity() <= MAX_RETAIN_ELEMS);
        assert!(baq.b.capacity() > 0 && baq.b.capacity() <= MAX_RETAIN_ELEMS);
    }
}
