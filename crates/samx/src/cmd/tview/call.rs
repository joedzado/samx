//! The consensus caller behind tview's second line: samtools 1.25 `bcf_call_init(0.83, 13)` and
//! `bcf_call_glfgen` (`bam2bcf.c`, the bits tview keeps) on htslib's `errmod` (`errmod.c`).
//!
//! Kept exactly as C computes it, because the consensus base and its colour depend on it:
//! - the error model's tables in `double` from `lgamma`, `pow`, `exp`, `log`, `log1p` (the
//!   platform C library's, as htslib calls them; Rust's `f64` methods call the same functions);
//! - likelihoods accumulated in `float` where C stores them in `float`;
//! - more than 255 bases at a position are shuffled with `drand48` (one generator for the whole
//!   run, unseeded, as htslib's `ks_shuffle` uses it) and the first 255 kept.
//!
//! The `beta` table (64 × 256 × 256 doubles in htslib, computed at start-up) is filled one
//! `(quality, depth)` row at a time on first use: each row is computed by the same expressions in
//! the same order, so the values are identical.

use samx_core::pileup::Bam;
use samx_core::pileup::Entry;
use samx_core::pileup::bam::{BAM_FUNMAP, SEQ_NT16_INT};

const DEF_MAPQ: i32 = 20;

unsafe extern "C" {
    /// C99 `lgamma` from the platform C library (glibc on Linux, the UCRT on Windows).
    fn lgamma(x: f64) -> f64;
}

fn lfact(n: i32) -> f64 {
    // SAFETY: `lgamma` is a pure C99 math function; it only writes the global `signgam`.
    unsafe { lgamma(f64::from(n + 1)) }
}

/// glibc `drand48` never seeded (htslib's `hts_drand48` on Linux): glibc's generator state is a
/// zeroed static, so the first value is 11 / 2^48, not POSIX's documented `0x1234abcd330e` start.
#[derive(Default)]
pub struct Drand48(u64);

impl Drand48 {
    pub fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(0x5_deec_e66d).wrapping_add(0xb) & 0xffff_ffff_ffff;
        // erand48: the 48 state bits are the top of the mantissa of a double in [1, 2), minus 1.
        self.0 as f64 / (1u64 << 48) as f64
    }
}

/// `errmod_t` for `depcorr` (eta 0.03).
pub struct ErrMod {
    fk: [f64; 256],
    /// `beta[q<<16 | n<<8 | k]`, filled per `(q, n)` row on first use.
    beta: Vec<f64>,
    have: Vec<bool>,
    /// `lC[n<<8 | k]`: log binomial coefficients.
    lc: Vec<f64>,
    lhet: Vec<f64>,
}

impl ErrMod {
    pub fn new(depcorr: f64) -> ErrMod {
        let eta = 0.03;
        let mut fk = [0f64; 256];
        fk[0] = 1.0;
        for (n, f) in fk.iter_mut().enumerate().skip(1) {
            *f = (1. - depcorr).powf(n as f64) * (1.0 - eta) + eta;
        }
        // `logbinomial_table(256)`: row n, k in 1..=n; k = 0 stays 0 (calloc).
        let mut lc = vec![0f64; 256 * 256];
        for n in 1..256 {
            let lfn = lfact(n);
            for k in 1..=n {
                lc[((n as usize) << 8) | k as usize] = lfn - lfact(k) - lfact(n - k);
            }
        }
        let mut lhet = vec![0f64; 256 * 256];
        for n in 0..256usize {
            for k in 0..256usize {
                lhet[(n << 8) | k] = lc[(n << 8) | k] - std::f64::consts::LN_2 * n as f64;
            }
        }
        ErrMod {
            fk,
            beta: vec![0f64; 64 * 256 * 256],
            have: vec![false; 64 * 256],
            lc,
            lhet,
        }
    }

    /// `cal_coef`'s `beta` row for quality `q` and depth `n`.
    fn row(&mut self, q: usize, n: usize) {
        self.have[(q << 8) | n] = true;
        let e = 10f64.powf(-(q as f64) / 10.0);
        let le = e.ln();
        let le1 = (1.0 - e).ln();
        let lc = &self.lc;
        let base = (q << 16) | (n << 8);
        let beta = &mut self.beta[base..base + 256];
        let mut sum1 = lc[(n << 8) | n] + n as f64 * le;
        beta[n] = f64::INFINITY;
        let mut k = n as i64 - 1;
        while k >= 0 {
            let ku = k as usize;
            let sum = sum1
                + (lc[(n << 8) | ku] + ku as f64 * le + (n - ku) as f64 * le1 - sum1)
                    .exp()
                    .ln_1p();
            beta[ku] = -10. / std::f64::consts::LN_10 * (sum1 - sum);
            sum1 = sum;
            k -= 1;
        }
    }

    fn beta(&mut self, q: usize, n: usize, k: usize) -> f64 {
        // q is 4..=63 and n 1..=255 here; row 0 (q = 0) is never used, as in htslib.
        if !self.have[(q << 8) | n] {
            self.row(q, n);
        }
        self.beta[(q << 16) | (n << 8) | k]
    }

    /// `errmod_cal` with m = 5: phred-scaled genotype likelihoods into `q[25]`.
    pub fn cal(&mut self, rng: &mut Drand48, bases: &mut [u16], q: &mut [f32; 25]) {
        let m = 5usize;
        *q = [0f32; 25];
        let mut n = bases.len();
        if n == 0 {
            return;
        }
        if n > 255 {
            // ks_shuffle
            let mut i = n;
            while i > 1 {
                let j = (rng.next() * i as f64) as i32 as usize;
                bases.swap(j, i - 1);
                i -= 1;
            }
            n = 255;
        }
        let bases = &mut bases[..n];
        bases.sort_unstable();
        let mut bsum = [0f64; 16];
        let mut c = [0u32; 16];
        let mut w = [0usize; 32];
        for j in (0..n).rev() {
            let b = bases[j];
            let mut qual = if (b >> 5) < 4 { 4 } else { (b >> 5) as usize };
            if qual > 63 {
                qual = 63;
            }
            let basestrand = (b & 0x1f) as usize;
            let base = (b & 0xf) as usize;
            let f = self.fk[w[basestrand]];
            let beta = self.beta(qual, n, c[base] as usize);
            bsum[base] += f * beta;
            c[base] += 1;
            w[basestrand] += 1;
        }
        for j in 0..m {
            let mut tmp1: f32 = 0.0;
            let mut tmp2: i32 = 0;
            for k in 0..m {
                if k == j {
                    continue;
                }
                tmp1 = (f64::from(tmp1) + bsum[k]) as f32;
                tmp2 += c[k] as i32;
            }
            if tmp2 != 0 {
                q[j * m + j] = tmp1;
            }
            for k in j + 1..m {
                let cjk = (c[j] + c[k]) as usize;
                let mut tmp1: f32 = 0.0;
                let mut tmp2: i32 = 0;
                for i in 0..m {
                    if i == j || i == k {
                        continue;
                    }
                    tmp1 = (f64::from(tmp1) + bsum[i]) as f32;
                    tmp2 += c[i] as i32;
                }
                let l = self.lhet[(cjk << 8) | c[k] as usize];
                let v = if tmp2 != 0 {
                    (-4.343 * l + f64::from(tmp1)) as f32
                } else {
                    (-4.343 * l) as f32
                };
                q[j * m + k] = v;
                q[k * m + j] = v;
            }
            for k in 0..m {
                if q[j * m + k] < 0.0 {
                    q[j * m + k] = 0.0;
                }
            }
        }
    }
}

/// `bcf_callaux_t` and the scratch `bcf_call_glfgen` uses.
pub struct Caller {
    pub em: ErrMod,
    pub rng: Drand48,
    cap_q: i32,
    min_base_q: i32,
    bases: Vec<u16>,
}

/// `bcf_callret1_t` (the bits tview keeps).
#[derive(Default)]
pub struct CallRet {
    pub qsum: [f32; 4],
    pub p: [f32; 25],
}

impl Caller {
    /// `bcf_call_init(theta, min_baseQ)`
    pub fn new(theta: f64, min_base_q: i32) -> Caller {
        Caller {
            em: ErrMod::new(1. - theta),
            rng: Drand48::default(),
            cap_q: 60,
            min_base_q,
            bases: Vec::new(),
        }
    }

    /// `bcf_call_glfgen(n, pl, ref_base, bca, r)` for a base position (`ref_base >= 0`).
    pub fn glfgen<'a>(
        &mut self,
        pl: &[Entry],
        bam: impl Fn(u32) -> &'a Bam,
        ref_base: i32,
        r: &mut CallRet,
    ) {
        r.qsum = [0.0; 4];
        r.p = [0.0; 25];
        if pl.is_empty() {
            return;
        }
        self.bases.clear();
        for p in pl {
            let b = bam(p.node);
            if p.is_del || p.is_refskip || b.flag() & BAM_FUNMAP != 0 {
                continue;
            }
            let mapq = i32::from(b.mapq());
            let mut map_q = if mapq < 255 { mapq } else { DEF_MAPQ };
            let l_qseq = b.l_qseq() as i32;
            let mut q = if p.qpos < l_qseq {
                i32::from(b.qual()[p.qpos as usize])
            } else {
                0
            };
            let seq_q = 99;
            if q < self.min_base_q {
                continue;
            }
            if q > seq_q {
                q = seq_q;
            }
            map_q = map_q.min(self.cap_q);
            if q > map_q {
                q = map_q;
            }
            q = q.clamp(4, 63);
            let base = if p.qpos < l_qseq {
                let s = b.seqi(p.qpos as usize);
                i32::from(
                    SEQ_NT16_INT[if s != 0 {
                        s as usize
                    } else {
                        ref_base as usize
                    }],
                )
            } else {
                4
            };
            self.bases
                .push(((q << 5) | (i32::from(b.is_rev()) << 4) | base) as u16);
            if base < 4 {
                r.qsum[base as usize] += q as f32;
            }
        }
        self.em.cal(&mut self.rng, &mut self.bases, &mut r.p);
    }
}
