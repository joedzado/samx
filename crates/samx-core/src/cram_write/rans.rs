//! rANS Nx16 encoding (CRAM 3.1 block method 5), order 0 and order 1 with 4 interleaved
//! states: a port of htscodecs' scalar `rans_compress_O0_4x16` / `rans_compress_O1_4x16`
//! (`rANS_static4x16pr.c`), including its frequency normalisation and table layout, so htslib
//! reads the output exactly as it reads its own.

const L: u32 = 1 << 15;
const TF_SHIFT: u32 = 12;
const TOTFREQ: u32 = 1 << TF_SHIFT;
const TF_SHIFT_O1: u32 = 12;
const TF_SHIFT_O1_FAST: u32 = 10;
const TOTFREQ_O1: u32 = 1 << TF_SHIFT_O1;
const TOTFREQ_O1_FAST: u32 = 1 << TF_SHIFT_O1_FAST;

/// Flag bits of the first byte.
const ORDER1: u8 = 0x01;
const CAT: u8 = 0x20;

/// `RansEncSymbol`: division-free encoding of one symbol.
#[derive(Clone, Copy, Default)]
struct Sym {
    x_max: u32,
    rcp_freq: u32,
    bias: u32,
    cmpl_freq: u32,
    rcp_shift: u32,
}

impl Sym {
    fn new(start: u32, freq: u32, bits: u32) -> Self {
        let x_max = ((L >> bits) << 16).wrapping_mul(freq).wrapping_sub(1);
        let cmpl_freq = (1u32 << bits).wrapping_sub(freq);
        let (rcp_freq, rcp_shift, bias) = if freq < 2 {
            (!0u32, 0, start + (1 << bits) - 1)
        } else {
            let mut shift = 0;
            while freq > (1u32 << shift) {
                shift += 1;
            }
            let rcp = (((1u64 << (shift + 31)) + u64::from(freq) - 1) / u64::from(freq)) as u32;
            (rcp, shift - 1, start)
        };
        Self {
            x_max,
            rcp_freq,
            bias,
            cmpl_freq,
            rcp_shift: rcp_shift + 32,
        }
    }
}

/// `RansEncPutSymbol`; `out` collects bytes in reverse.
#[inline(always)]
fn put(x: &mut u32, out: &mut Vec<u8>, s: &Sym) {
    if *x > s.x_max {
        out.push((*x >> 8) as u8);
        out.push(*x as u8);
        *x >>= 16;
    }
    let q = ((u64::from(*x) * u64::from(s.rcp_freq)) >> s.rcp_shift) as u32;
    *x = x
        .wrapping_add(s.bias)
        .wrapping_add(q.wrapping_mul(s.cmpl_freq));
}

/// `RansEncFlush`, reversed like [`put`].
fn flush(x: u32, out: &mut Vec<u8>) {
    out.extend_from_slice(&[(x >> 24) as u8, (x >> 16) as u8, (x >> 8) as u8, x as u8]);
}

/// `var_put_u32` (big-endian 7-bit groups).
pub(super) fn put_uint7(out: &mut Vec<u8>, v: u32) {
    let mut n = 1;
    while n < 5 && v >> (7 * n) != 0 {
        n += 1;
    }
    for i in (0..n).rev() {
        let b = ((v >> (7 * i)) & 0x7f) as u8;
        out.push(if i > 0 { b | 0x80 } else { b });
    }
}

fn round2(v: u32) -> u32 {
    v.max(1).next_power_of_two()
}

/// `normalise_freq`: scale `f` (summing to about `size`) to sum exactly to `tot`.
fn normalise(f: &mut [u32; 256], size: u32, tot: u32) -> bool {
    if size == 0 {
        return true;
    }
    let mut size = size;
    let mut lp = 0;
    loop {
        let tr = (u64::from(tot) << 31) / u64::from(size) + (1u64 << 30) / u64::from(size);
        let (mut m, mut mi) = (0u32, 0usize);
        let mut sum: u32 = 0;
        for (j, v) in f.iter_mut().enumerate() {
            if *v == 0 {
                continue;
            }
            if m < *v {
                m = *v;
                mi = j;
            }
            *v = ((u64::from(*v) * tr) >> 31) as u32;
            if *v == 0 {
                *v = 1;
            }
            sum = sum.wrapping_add(*v);
        }
        let mut adjust = i64::from(tot) - i64::from(sum);
        if adjust > 0 {
            f[mi] += adjust as u32;
        } else if adjust < 0 {
            let fm = i64::from(f[mi]);
            if fm > -adjust && (lp == 1 || fm / 2 >= -adjust) {
                f[mi] = (fm + adjust) as u32;
            } else {
                if lp < 1 {
                    lp += 1;
                    size = sum;
                    continue;
                }
                adjust += fm - 1;
                f[mi] = 1;
                for v in f.iter_mut() {
                    if adjust == 0 {
                        break;
                    }
                    if *v < 2 {
                        continue;
                    }
                    let fv = i64::from(*v);
                    let m = if fv > -adjust { adjust } else { 1 - fv };
                    *v = (fv + m) as u32;
                    adjust -= m;
                }
            }
        }
        return f[mi] > 0;
    }
}

/// `normalise_freq_shift`
fn normalise_shift(f: &mut [u32; 256], size: u32, max_tot: u32) {
    if size == 0 || size == max_tot {
        return;
    }
    let mut size = size;
    let mut shift = 0;
    while size < max_tot {
        size *= 2;
        shift += 1;
    }
    for v in f.iter_mut() {
        *v <<= shift;
    }
}

/// `encode_alphabet`
fn encode_alphabet(out: &mut Vec<u8>, f: &[u32; 256]) {
    let mut rle = 0usize;
    for j in 0..256 {
        if f[j] == 0 {
            continue;
        }
        if rle > 0 {
            rle -= 1;
        } else {
            out.push(j as u8);
            if j > 0 && f[j - 1] != 0 {
                let mut r = j + 1;
                while r < 256 && f[r] != 0 {
                    r += 1;
                }
                rle = r - (j + 1);
                out.push(rle as u8);
            }
        }
    }
    out.push(0);
}

/// `encode_freq_d`: the frequencies of `f` over the symbols of `f0`, zero runs as `0, n-1`.
fn encode_freq_d(out: &mut Vec<u8>, f0: &[u32; 256], f: &[u32; 256]) {
    let mut dz = 0usize;
    for j in 0..256 {
        if f0[j] == 0 {
            continue;
        }
        if f[j] != 0 {
            if dz > 0 {
                out.push(0);
                out.push((dz - 1) as u8);
            }
            dz = 0;
            put_uint7(out, f[j]);
        } else {
            dz += 1;
        }
    }
    if dz > 0 {
        out.push(0);
        out.push((dz - 1) as u8);
    }
}

/// `rans_compress_O0_4x16`: frequency table, then the data.
fn order0(src: &[u8]) -> Vec<u8> {
    let n = src.len();
    let mut f = [0u32; 256];
    for &b in src {
        f[b as usize] += 1;
    }
    let max_val = round2(n as u32).min(TOTFREQ);
    normalise(&mut f, n as u32, max_val);
    let mut out = Vec::with_capacity(n + 600);
    encode_alphabet(&mut out, &f);
    for &v in f.iter().filter(|&&v| v != 0) {
        put_uint7(&mut out, v);
    }
    normalise(&mut f, max_val, TOTFREQ);
    let mut syms = [Sym::default(); 256];
    let mut x = 0;
    for j in 0..256 {
        if f[j] != 0 {
            syms[j] = Sym::new(x, f[j], TF_SHIFT);
            x += f[j];
        }
    }
    let mut r = [L; 4];
    let mut rev = Vec::with_capacity(n + 16);
    let tail = n & 3;
    // `in[in_size - (i - k)]` for the last `tail` symbols.
    for k in (0..tail).rev() {
        let s = &syms[src[n - tail + k] as usize];
        put(&mut r[k], &mut rev, s);
    }
    let mut i = n & !3;
    while i > 0 {
        put(&mut r[3], &mut rev, &syms[src[i - 1] as usize]);
        put(&mut r[2], &mut rev, &syms[src[i - 2] as usize]);
        put(&mut r[1], &mut rev, &syms[src[i - 3] as usize]);
        put(&mut r[0], &mut rev, &syms[src[i - 4] as usize]);
        i -= 4;
    }
    for k in (0..4).rev() {
        flush(r[k], &mut rev);
    }
    rev.reverse();
    out.extend_from_slice(&rev);
    out
}

/// `rans_compute_shift`: scaled maxima per context and the 10- or 12-bit choice.
fn compute_shift(t: &[u32; 256], f: &[[u32; 256]], row: &[usize; 256], s: &mut [u32; 256]) -> u32 {
    let (mut e10, mut e12) = (0f64, 0f64);
    let mut max_tot = 0u32;
    for i in 0..256 {
        if t[i] == 0 {
            continue;
        }
        let fi = &f[row[i]];
        let mut max_val = round2(t[i]);
        let (mut sm10, mut sm12) = (0u32, 0u32);
        for &v in fi.iter().filter(|&&v| v != 0) {
            if max_val / v > TOTFREQ_O1_FAST {
                sm10 += 1;
            }
            if max_val / v > TOTFREQ_O1 {
                sm12 += 1;
            }
        }
        let l10 = f64::from(TOTFREQ_O1_FAST + sm10).ln();
        let l12 = f64::from(TOTFREQ_O1 + sm12).ln();
        let t_slow = f64::from(TOTFREQ_O1) / f64::from(t[i]);
        let t_fast = f64::from(TOTFREQ_O1_FAST) / f64::from(t[i]);
        let mut ns = 0;
        for &v in fi.iter().filter(|&&v| v != 0) {
            ns += 1;
            let v = f64::from(v);
            e10 -= v * ((v * t_fast).max(1.0).ln() - l10);
            e12 -= v * ((v * t_slow).max(1.0).ln() - l12);
            e10 += 1.3;
            e12 += 4.7;
        }
        if ns < 64 && max_val > 128 {
            max_val /= 2;
        }
        if max_val > 1024 {
            max_val /= 2;
        }
        max_val = max_val.min(TOTFREQ_O1);
        s[i] = max_val;
        max_tot = max_tot.max(max_val);
    }
    if e10 / e12 < 1.01 || max_tot <= TOTFREQ_O1_FAST {
        TF_SHIFT_O1_FAST
    } else {
        TF_SHIFT_O1
    }
}

/// `rans_compress_O1_4x16` (`in_size >= 8`).
fn order1(src: &[u8]) -> Vec<u8> {
    let n = src.len();
    // Contexts in use get a row each.
    let mut present = [false; 256];
    present[0] = true;
    for &b in src {
        present[b as usize] = true;
    }
    let mut row = [usize::MAX; 256];
    let mut nrows = 0;
    for i in 0..256 {
        if present[i] {
            row[i] = nrows;
            nrows += 1;
        }
    }
    let mut f = vec![[0u32; 256]; nrows];
    let mut t = [0u32; 256];
    // `hist1_4`
    let mut l = 0u8;
    for &c in src {
        f[row[l as usize]][c as usize] += 1;
        l = c;
    }
    t[l as usize] += 1;
    for i in 0..256 {
        if row[i] != usize::MAX {
            t[i] += f[row[i]].iter().sum::<u32>();
        }
    }
    let isz4 = n >> 2;
    for z in 1..4 {
        f[row[0]][src[z * isz4] as usize] += 1;
    }
    t[0] += 3;

    let mut table = vec![0u8];
    let t0 = t[0];
    t[0] = 1;
    encode_alphabet(&mut table, &t);
    t[0] = t0;
    let mut s = [0u32; 256];
    let shift = compute_shift(&t, &f, &row, &mut s);
    let mut syms = vec![[Sym::default(); 256]; nrows];
    for i in 0..256 {
        if t[i] == 0 {
            continue;
        }
        let r = row[i];
        let mut max_val = s[i];
        if shift == TF_SHIFT_O1_FAST && max_val > TOTFREQ_O1_FAST {
            max_val = TOTFREQ_O1_FAST;
        }
        normalise(&mut f[r], t[i], max_val);
        t[i] = max_val;
        encode_freq_d(&mut table, &t, &f[r]);
        normalise_shift(&mut f[r], t[i], 1 << shift);
        t[i] = 1 << shift;
        let mut x = 0;
        for j in 0..256 {
            syms[r][j] = Sym::new(x, f[r][j], shift);
            x += f[r][j];
        }
    }
    table[0] = (shift << 4) as u8;
    if table.len() > 1000 {
        let u = &table[1..];
        let c = order0(u);
        if c.len() + 6 < table.len() {
            let mut t2 = vec![table[0] | 1];
            put_uint7(&mut t2, u.len() as u32);
            put_uint7(&mut t2, c.len() as u32);
            t2.extend_from_slice(&c);
            table = t2;
        }
    }

    let sym = |c: u8, l: u8| -> &Sym { &syms[row[c as usize]][l as usize] };
    let mut r = [L; 4];
    let mut rev = Vec::with_capacity(n + 16);
    let isz4 = isz4 as isize;
    let (mut i0, mut i1, mut i2, mut i3) = (isz4 - 2, 2 * isz4 - 2, 3 * isz4 - 2, 4 * isz4 - 2);
    let mut l0 = src[(i0 + 1) as usize];
    let mut l1 = src[(i1 + 1) as usize];
    let mut l2 = src[(i2 + 1) as usize];
    let mut l3 = src[n - 1];
    let mut k = n as isize - 2;
    while k > 4 * isz4 - 2 {
        let c3 = src[k as usize];
        put(&mut r[3], &mut rev, sym(c3, l3));
        l3 = c3;
        k -= 1;
    }
    while i0 >= 0 {
        let c3 = src[i3 as usize];
        let c2 = src[i2 as usize];
        let c1 = src[i1 as usize];
        let c0 = src[i0 as usize];
        put(&mut r[3], &mut rev, sym(c3, l3));
        put(&mut r[2], &mut rev, sym(c2, l2));
        put(&mut r[1], &mut rev, sym(c1, l1));
        put(&mut r[0], &mut rev, sym(c0, l0));
        l0 = c0;
        l1 = c1;
        l2 = c2;
        l3 = c3;
        i0 -= 1;
        i1 -= 1;
        i2 -= 1;
        i3 -= 1;
    }
    put(&mut r[3], &mut rev, sym(0, l3));
    put(&mut r[2], &mut rev, sym(0, l2));
    put(&mut r[1], &mut rev, sym(0, l1));
    put(&mut r[0], &mut rev, sym(0, l0));
    for k in (0..4).rev() {
        flush(r[k], &mut rev);
    }
    rev.reverse();
    table.extend_from_slice(&rev);
    table
}

/// `rans_compress_to_4x16` with order 0 or 1 (no PACK/RLE/STRIPE/X32).
pub(super) fn encode_nx16(order1_wanted: bool, src: &[u8]) -> Vec<u8> {
    let n = src.len();
    let mut out = vec![if order1_wanted { ORDER1 } else { 0 }];
    put_uint7(&mut out, n as u32);
    let o1 = order1_wanted && n >= 8;
    if !o1 {
        out[0] &= !ORDER1;
    }
    let body = if n == 0 {
        Vec::new()
    } else if o1 {
        order1(src)
    } else {
        order0(src)
    };
    if body.len() >= n {
        out[0] = (out[0] & !3) | CAT;
        out.extend_from_slice(src);
    } else {
        out.extend_from_slice(&body);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn round_trip(order1: bool, src: &[u8]) {
        let enc = encode_nx16(order1, src);
        let dec = noodles::cram::codecs::samx::rans_nx16_decode(&enc, src.len());
        assert_eq!(
            dec.as_deref().ok(),
            Some(src),
            "order1={order1} len={}",
            src.len()
        );
    }

    #[test]
    fn round_trips() {
        let mut seed = 12345u32;
        let mut rnd = || {
            seed = seed.wrapping_mul(1103515245).wrapping_add(12345);
            seed >> 16
        };
        let mut cases: Vec<Vec<u8>> = vec![
            vec![],
            b"a".to_vec(),
            b"abcdefg".to_vec(),
            b"abracadabra".to_vec(),
            vec![b'N'; 1000],
        ];
        let mut c = b"GCATCGGTGTCCAGAAGTGT".to_vec();
        c.extend(vec![b'N'; 80]);
        c.extend_from_slice(b"CATCTGTGCCACCCTTGCCT");
        cases.push(c);
        for len in [9, 15, 64, 1000, 5000, 100_000] {
            cases.push((0..len).map(|_| b"ACGTN"[(rnd() % 5) as usize]).collect());
            cases.push((0..len).map(|_| (rnd() % 256) as u8).collect());
            cases.push((0..len).map(|_| (33 + rnd() % 40) as u8).collect());
        }
        for c in &cases {
            round_trip(false, c);
            round_trip(true, c);
        }
    }
}
