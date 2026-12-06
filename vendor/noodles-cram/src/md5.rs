//! samx patch: MD5 (RFC 1321) for reference checksums, as fast as OpenSSL's assembly.
//!
//! The `md-5` crate (no assembly in 0.11) lets LLVM fold the message and constant terms back
//! into the dependency chain of each step: the round function, then two adds, then the rotate.
//! Here `a + m[i] + K[i]` is computed ahead of the step and kept apart with an empty `asm!`
//! barrier, so only the round function, one add, the rotate and the final add wait on the newest
//! state word (about 25% faster; OpenSSL's `md5-x86_64` does the same with `lea`).

const K: [u32; 64] = [
    0xd76aa478, 0xe8c7b756, 0x242070db, 0xc1bdceee, 0xf57c0faf, 0x4787c62a, 0xa8304613, 0xfd469501,
    0x698098d8, 0x8b44f7af, 0xffff5bb1, 0x895cd7be, 0x6b901122, 0xfd987193, 0xa679438e, 0x49b40821,
    0xf61e2562, 0xc040b340, 0x265e5a51, 0xe9b6c7aa, 0xd62f105d, 0x02441453, 0xd8a1e681, 0xe7d3fbc8,
    0x21e1cde6, 0xc33707d6, 0xf4d50d87, 0x455a14ed, 0xa9e3e905, 0xfcefa3f8, 0x676f02d9, 0x8d2a4c8a,
    0xfffa3942, 0x8771f681, 0x6d9d6122, 0xfde5380c, 0xa4beea44, 0x4bdecfa9, 0xf6bb4b60, 0xbebfbc70,
    0x289b7ec6, 0xeaa127fa, 0xd4ef3085, 0x04881d05, 0xd9d4d039, 0xe6db99e5, 0x1fa27cf8, 0xc4ac5665,
    0xf4292244, 0x432aff97, 0xab9423a7, 0xfc93a039, 0x655b59c3, 0x8f0ccc92, 0xffeff47d, 0x85845dd1,
    0x6fa87e4f, 0xfe2ce6e0, 0xa3014314, 0x4e0811a1, 0xf7537e82, 0xbd3af235, 0x2ad7d2bb, 0xeb86d391,
];

const INIT: [u32; 4] = [0x67452301, 0xefcdab89, 0x98badcfe, 0x10325476];

/// `t` unchanged, but opaque to LLVM, so it is not reassociated into a later sum.
#[inline(always)]
fn opaque(t: u32) -> u32 {
    #[cfg(any(target_arch = "x86_64", target_arch = "x86"))]
    {
        let mut t = t;
        // SAFETY: an empty template; the register is left as it is.
        unsafe {
            core::arch::asm!(
                "/* {0:e} */",
                inout(reg) t,
                options(pure, nomem, nostack, preserves_flags)
            );
        }
        t
    }
    #[cfg(target_arch = "aarch64")]
    {
        let mut t = t;
        // SAFETY: an empty template; the register is left as it is.
        unsafe {
            core::arch::asm!(
                "/* {0:w} */",
                inout(reg) t,
                options(pure, nomem, nostack, preserves_flags)
            );
        }
        t
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "x86", target_arch = "aarch64")))]
    {
        t
    }
}

#[inline(always)]
fn f(t: u32, x: u32, y: u32, z: u32) -> u32 {
    t.wrapping_add(z ^ (x & (y ^ z)))
}

#[inline(always)]
fn g(t: u32, x: u32, y: u32, z: u32) -> u32 {
    // The masked terms do not overlap, so `|` is `+`, and `y & !z` joins `t` early.
    opaque(t.wrapping_add(y & !z)).wrapping_add(x & z)
}

#[inline(always)]
fn h(t: u32, x: u32, y: u32, z: u32) -> u32 {
    t.wrapping_add(x ^ opaque(y ^ z))
}

#[inline(always)]
fn i(t: u32, x: u32, y: u32, z: u32) -> u32 {
    t.wrapping_add(y ^ (x | !z))
}

macro_rules! step {
    ($f:ident, $a:ident, $b:ident, $c:ident, $d:ident, $m:expr, $k:expr, $s:expr) => {
        $a = $f(opaque($a.wrapping_add($m).wrapping_add(K[$k])), $b, $c, $d)
            .rotate_left($s)
            .wrapping_add($b);
    };
}

#[rustfmt::skip]
fn compress(state: &mut [u32; 4], block: &[u8; 64]) {
    let mut m = [0u32; 16];
    for (w, c) in m.iter_mut().zip(block.as_chunks::<4>().0) {
        *w = u32::from_le_bytes(*c);
    }
    let [mut a, mut b, mut c, mut d] = *state;

    step!(f, a, b, c, d, m[0], 0, 7);   step!(f, d, a, b, c, m[1], 1, 12);
    step!(f, c, d, a, b, m[2], 2, 17);  step!(f, b, c, d, a, m[3], 3, 22);
    step!(f, a, b, c, d, m[4], 4, 7);   step!(f, d, a, b, c, m[5], 5, 12);
    step!(f, c, d, a, b, m[6], 6, 17);  step!(f, b, c, d, a, m[7], 7, 22);
    step!(f, a, b, c, d, m[8], 8, 7);   step!(f, d, a, b, c, m[9], 9, 12);
    step!(f, c, d, a, b, m[10], 10, 17); step!(f, b, c, d, a, m[11], 11, 22);
    step!(f, a, b, c, d, m[12], 12, 7); step!(f, d, a, b, c, m[13], 13, 12);
    step!(f, c, d, a, b, m[14], 14, 17); step!(f, b, c, d, a, m[15], 15, 22);

    step!(g, a, b, c, d, m[1], 16, 5);  step!(g, d, a, b, c, m[6], 17, 9);
    step!(g, c, d, a, b, m[11], 18, 14); step!(g, b, c, d, a, m[0], 19, 20);
    step!(g, a, b, c, d, m[5], 20, 5);  step!(g, d, a, b, c, m[10], 21, 9);
    step!(g, c, d, a, b, m[15], 22, 14); step!(g, b, c, d, a, m[4], 23, 20);
    step!(g, a, b, c, d, m[9], 24, 5);  step!(g, d, a, b, c, m[14], 25, 9);
    step!(g, c, d, a, b, m[3], 26, 14); step!(g, b, c, d, a, m[8], 27, 20);
    step!(g, a, b, c, d, m[13], 28, 5); step!(g, d, a, b, c, m[2], 29, 9);
    step!(g, c, d, a, b, m[7], 30, 14); step!(g, b, c, d, a, m[12], 31, 20);

    step!(h, a, b, c, d, m[5], 32, 4);  step!(h, d, a, b, c, m[8], 33, 11);
    step!(h, c, d, a, b, m[11], 34, 16); step!(h, b, c, d, a, m[14], 35, 23);
    step!(h, a, b, c, d, m[1], 36, 4);  step!(h, d, a, b, c, m[4], 37, 11);
    step!(h, c, d, a, b, m[7], 38, 16); step!(h, b, c, d, a, m[10], 39, 23);
    step!(h, a, b, c, d, m[13], 40, 4); step!(h, d, a, b, c, m[0], 41, 11);
    step!(h, c, d, a, b, m[3], 42, 16); step!(h, b, c, d, a, m[6], 43, 23);
    step!(h, a, b, c, d, m[9], 44, 4);  step!(h, d, a, b, c, m[12], 45, 11);
    step!(h, c, d, a, b, m[15], 46, 16); step!(h, b, c, d, a, m[2], 47, 23);

    step!(i, a, b, c, d, m[0], 48, 6);  step!(i, d, a, b, c, m[7], 49, 10);
    step!(i, c, d, a, b, m[14], 50, 15); step!(i, b, c, d, a, m[5], 51, 21);
    step!(i, a, b, c, d, m[12], 52, 6); step!(i, d, a, b, c, m[3], 53, 10);
    step!(i, c, d, a, b, m[10], 54, 15); step!(i, b, c, d, a, m[1], 55, 21);
    step!(i, a, b, c, d, m[8], 56, 6);  step!(i, d, a, b, c, m[15], 57, 10);
    step!(i, c, d, a, b, m[6], 58, 15); step!(i, b, c, d, a, m[13], 59, 21);
    step!(i, a, b, c, d, m[4], 60, 6);  step!(i, d, a, b, c, m[11], 61, 10);
    step!(i, c, d, a, b, m[2], 62, 15); step!(i, b, c, d, a, m[9], 63, 21);

    state[0] = state[0].wrapping_add(a);
    state[1] = state[1].wrapping_add(b);
    state[2] = state[2].wrapping_add(c);
    state[3] = state[3].wrapping_add(d);
}

/// An incremental MD5.
#[derive(Clone)]
pub struct Md5 {
    state: [u32; 4],
    buf: [u8; 64],
    buf_len: usize,
    len: u64,
}

impl Default for Md5 {
    fn default() -> Self {
        Self::new()
    }
}

impl Md5 {
    /// A hasher with no input yet.
    pub fn new() -> Self {
        Self {
            state: INIT,
            buf: [0; 64],
            buf_len: 0,
            len: 0,
        }
    }

    /// Adds `data` to the input.
    pub fn update(&mut self, mut data: &[u8]) {
        self.len = self.len.wrapping_add(data.len() as u64);
        if self.buf_len > 0 {
            let n = (64 - self.buf_len).min(data.len());
            self.buf[self.buf_len..self.buf_len + n].copy_from_slice(&data[..n]);
            self.buf_len += n;
            data = &data[n..];
            if self.buf_len < 64 {
                return;
            }
            let block = self.buf;
            compress(&mut self.state, &block);
            self.buf_len = 0;
        }
        let (blocks, rest) = data.as_chunks::<64>();
        for block in blocks {
            compress(&mut self.state, block);
        }
        self.buf[..rest.len()].copy_from_slice(rest);
        self.buf_len = rest.len();
    }

    /// The digest of the input.
    pub fn finalize(mut self) -> [u8; 16] {
        let bits = self.len.wrapping_mul(8);
        let mut tail = [0u8; 128];
        tail[..self.buf_len].copy_from_slice(&self.buf[..self.buf_len]);
        tail[self.buf_len] = 0x80;
        let n = if self.buf_len < 56 { 64 } else { 128 };
        tail[n - 8..n].copy_from_slice(&bits.to_le_bytes());
        for block in tail[..n].as_chunks::<64>().0 {
            compress(&mut self.state, block);
        }
        let mut out = [0u8; 16];
        for (o, w) in out.as_chunks_mut::<4>().0.iter_mut().zip(self.state) {
            *o = w.to_le_bytes();
        }
        out
    }
}

/// The MD5 of `data`.
pub fn digest(data: &[u8]) -> [u8; 16] {
    let mut h = Md5::new();
    h.update(data);
    h.finalize()
}
