//! htslib 1.25's genotype error model (`errmod.c`: `errmod_init`, `errmod_cal`) and the C
//! library's `drand48`, shared by `targetcut` and `phase`.
//!
//! `errmod_cal` downsamples piles deeper than 255 bases with `ks_shuffle`, which draws from
//! glibc's `drand48` (through `hts_drand48`). samtools `phase` draws from the same generator to
//! pick output files, so both go through one [`Drand48`] that, like glibc's, starts unseeded
//! (state 0).
//!
//! Floating point follows the C code operation by operation (`float` where htslib has `float`,
//! no fused multiply-add) so the likelihoods are bit-identical. The `beta` table (32 MiB in
//! htslib, filled at start-up) is filled one `(qual, depth)` row at a time on first use.

/// glibc `drand48()` without a seed: `X = (0x5DEECE66D * X + 0xB) mod 2^48`, starting from 0,
/// returned as `X / 2^48` (exactly what `erand48_r` builds from the 48 bits).
#[derive(Clone, Debug, Default)]
pub struct Drand48(u64);

impl Drand48 {
    pub fn new() -> Self {
        Drand48(0)
    }

    #[inline]
    pub fn next_f64(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(0x5_DEEC_E66D).wrapping_add(0xB) & ((1u64 << 48) - 1);
        self.0 as f64 / (1u64 << 48) as f64
    }
}

unsafe extern "C" {
    // The C library's lgamma: glibc's on the reference platform. Rust's std has none (stable).
    fn lgamma(x: f64) -> f64;
}

/// `errmod_t` (depcorr 1 - 0.83, eta 0.03, as both samtools commands use it).
pub struct ErrMod {
    fk: [f64; 256],
    /// `logbinomial_table(256)`: `lC[n<<8|k]`.
    lc: Vec<f64>,
    lhet: Vec<f64>,
    /// `beta[q<<16|n<<8|k]`; row `(q, n)` is valid once `done[q<<8|n]`.
    beta: Vec<f64>,
    done: Vec<bool>,
    /// `bases` sorted for the current call.
    aux_c: [u32; 16],
}

impl Default for ErrMod {
    fn default() -> Self {
        Self::new(1.0 - 0.83)
    }
}

impl ErrMod {
    /// `errmod_init(depcorr)` (`cal_coef(em, depcorr, 0.03)`), with `beta` filled lazily.
    pub fn new(depcorr: f64) -> Self {
        let eta = 0.03f64;
        let mut fk = [0f64; 256];
        fk[0] = 1.0;
        for (n, v) in fk.iter_mut().enumerate().skip(1) {
            *v = (1.0 - depcorr).powf(n as f64) * (1.0 - eta) + eta;
        }
        // lfact(n) = lgamma(n + 1); the same values htslib computes inline.
        let mut lf = [0f64; 256];
        for (i, v) in lf.iter_mut().enumerate() {
            // SAFETY: lgamma is a pure libm function.
            *v = unsafe { lgamma((i + 1) as f64) };
        }
        let mut lc = vec![0f64; 256 * 256];
        for n in 1..256usize {
            let lfn = lf[n];
            for k in 1..=n {
                lc[n << 8 | k] = lfn - lf[k] - lf[n - k];
            }
        }
        let mut lhet = vec![0f64; 256 * 256];
        for n in 0..256usize {
            for k in 0..256usize {
                lhet[n << 8 | k] = lc[n << 8 | k] - std::f64::consts::LN_2 * n as f64;
            }
        }
        ErrMod {
            fk,
            lc,
            lhet,
            beta: vec![0f64; 256 * 256 * 64],
            done: vec![false; 64 * 256],
            aux_c: [0; 16],
        }
    }

    /// Fill `beta` row `(q, n)` as `cal_coef` does (q in 1..64, n in 1..=255).
    #[cold]
    fn fill_row(&mut self, q: usize, n: usize) {
        let e = 10f64.powf(-(q as i32) as f64 / 10.0);
        let le = e.ln();
        let le1 = (1.0 - e).ln();
        let base = q << 16 | n << 8;
        let lc = &self.lc;
        let beta = &mut self.beta[base..base + 256];
        let mut sum1 = lc[n << 8 | n] + n as f64 * le;
        beta[n] = f64::INFINITY;
        for k in (0..n).rev() {
            let sum = sum1
                + (lc[n << 8 | k] + k as f64 * le + (n - k) as f64 * le1 - sum1)
                    .exp()
                    .ln_1p();
            beta[k] = -10. / std::f64::consts::LN_10 * (sum1 - sum);
            sum1 = sum;
        }
        self.done[q << 8 | n] = true;
    }

    /// `errmod_cal(em, n, 4, bases, q)`: genotype likelihoods of the bases (`qual<<5 |
    /// strand<<4 | base`). Shuffles and sorts `bases` in place, as htslib does.
    pub fn cal(&mut self, bases: &mut [u16], rng: &mut Drand48) -> [f32; 16] {
        const M: usize = 4;
        let mut q = [0f32; 16];
        let mut n = bases.len();
        if n == 0 {
            return q;
        }
        if n > 255 {
            // ks_shuffle
            let mut i = n;
            while i > 1 {
                let j = (rng.next_f64() * i as f64) as i32 as usize;
                bases.swap(j, i - 1);
                i -= 1;
            }
            n = 255;
        }
        let bases = &mut bases[..n];
        bases.sort_unstable();
        let mut w = [0usize; 32];
        let mut fsum = [0f64; 16];
        let mut bsum = [0f64; 16];
        self.aux_c = [0; 16];
        for j in (0..n).rev() {
            let b = bases[j] as usize;
            let qual = (b >> 5).clamp(4, 63);
            let basestrand = b & 0x1f;
            let base = b & 0xf;
            if !self.done[qual << 8 | n] {
                self.fill_row(qual, n);
            }
            let fk = self.fk[w[basestrand]];
            fsum[base] += fk;
            bsum[base] += fk * self.beta[qual << 16 | n << 8 | self.aux_c[base] as usize];
            self.aux_c[base] += 1;
            w[basestrand] += 1;
        }
        let c = self.aux_c;
        for j in 0..M {
            let (mut tmp1, mut tmp2) = (0f32, 0u32);
            for k in 0..M {
                if k == j {
                    continue;
                }
                tmp1 = (tmp1 as f64 + bsum[k]) as f32;
                tmp2 += c[k];
            }
            if tmp2 != 0 {
                q[j * M + j] = tmp1;
            }
            for k in j + 1..M {
                let cjk = (c[j] + c[k]) as usize;
                let (mut tmp1, mut tmp2) = (0f32, 0u32);
                for i in 0..M {
                    if i == j || i == k {
                        continue;
                    }
                    tmp1 = (tmp1 as f64 + bsum[i]) as f32;
                    tmp2 += c[i];
                }
                let lh = -4.343 * self.lhet[cjk << 8 | c[k] as usize];
                let v = if tmp2 != 0 {
                    (lh + tmp1 as f64) as f32
                } else {
                    lh as f32
                };
                q[j * M + k] = v;
                q[k * M + j] = v;
            }
            for k in 0..M {
                if q[j * M + k] < 0.0 {
                    q[j * M + k] = 0.0;
                }
            }
        }
        q
    }
}

/// C's `(int)x` for a double on x86-64 (`cvttsd2si`): NaN and out-of-range give `INT_MIN`.
#[inline]
pub fn c_int(x: f64) -> i32 {
    if x.is_nan() || x >= 2147483648.0 || x <= -2147483649.0 {
        i32::MIN
    } else {
        x as i32
    }
}
