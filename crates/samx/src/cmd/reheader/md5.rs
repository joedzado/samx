//! MD5 (RFC 1321) for the @SQ M5 tags. Each step sums the message word, the round constant and
//! the parts of the round function that do not use the newest state word first, as OpenSSL's
//! assembly does (htslib links OpenSSL's MD5); this runs as fast, where the md-5 crate is about
//! 30% slower.

/// `v`, hidden from the optimiser (no instruction): it would otherwise move the round constant
/// after the round function, onto the dependency chain.
#[inline(always)]
fn opaque(mut v: u32) -> u32 {
    // SAFETY: the template is an assembler comment: no instruction, no memory or flags touched.
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    unsafe {
        core::arch::asm!("/* {0:e} */", inout(reg) v, options(pure, nomem, nostack, preserves_flags))
    };
    // SAFETY: as above.
    #[cfg(target_arch = "aarch64")]
    unsafe {
        core::arch::asm!("/* {0:w} */", inout(reg) v, options(pure, nomem, nostack, preserves_flags))
    };
    v
}

#[inline(always)]
fn ff(a: u32, b: u32, c: u32, d: u32, mk: u32, s: u32) -> u32 {
    opaque(a.wrapping_add(mk))
        .wrapping_add(d ^ (b & (c ^ d)))
        .rotate_left(s)
        .wrapping_add(b)
}
#[inline(always)]
fn gg(a: u32, b: u32, c: u32, d: u32, mk: u32, s: u32) -> u32 {
    // (b & d) | (c & !d): disjoint bits, so a sum; c & !d does not wait for b.
    opaque(a.wrapping_add(mk))
        .wrapping_add(c & !d)
        .wrapping_add(b & d)
        .rotate_left(s)
        .wrapping_add(b)
}
#[inline(always)]
fn hh(a: u32, b: u32, c: u32, d: u32, mk: u32, s: u32) -> u32 {
    opaque(a.wrapping_add(mk))
        .wrapping_add(b ^ (c ^ d))
        .rotate_left(s)
        .wrapping_add(b)
}
#[inline(always)]
fn ii(a: u32, b: u32, c: u32, d: u32, mk: u32, s: u32) -> u32 {
    opaque(a.wrapping_add(mk))
        .wrapping_add(c ^ (b | !d))
        .rotate_left(s)
        .wrapping_add(b)
}

fn compress(st: &mut [u32; 4], block: &[u8; 64]) {
    let mut m = [0u32; 16];
    for (w, c) in m.iter_mut().zip(block.as_chunks::<4>().0) {
        *w = u32::from_le_bytes(*c);
    }
    let [mut a, mut b, mut c, mut d] = *st;
    a = ff(a, b, c, d, m[0].wrapping_add(0xd76aa478), 7);
    d = ff(d, a, b, c, m[1].wrapping_add(0xe8c7b756), 12);
    c = ff(c, d, a, b, m[2].wrapping_add(0x242070db), 17);
    b = ff(b, c, d, a, m[3].wrapping_add(0xc1bdceee), 22);
    a = ff(a, b, c, d, m[4].wrapping_add(0xf57c0faf), 7);
    d = ff(d, a, b, c, m[5].wrapping_add(0x4787c62a), 12);
    c = ff(c, d, a, b, m[6].wrapping_add(0xa8304613), 17);
    b = ff(b, c, d, a, m[7].wrapping_add(0xfd469501), 22);
    a = ff(a, b, c, d, m[8].wrapping_add(0x698098d8), 7);
    d = ff(d, a, b, c, m[9].wrapping_add(0x8b44f7af), 12);
    c = ff(c, d, a, b, m[10].wrapping_add(0xffff5bb1), 17);
    b = ff(b, c, d, a, m[11].wrapping_add(0x895cd7be), 22);
    a = ff(a, b, c, d, m[12].wrapping_add(0x6b901122), 7);
    d = ff(d, a, b, c, m[13].wrapping_add(0xfd987193), 12);
    c = ff(c, d, a, b, m[14].wrapping_add(0xa679438e), 17);
    b = ff(b, c, d, a, m[15].wrapping_add(0x49b40821), 22);
    a = gg(a, b, c, d, m[1].wrapping_add(0xf61e2562), 5);
    d = gg(d, a, b, c, m[6].wrapping_add(0xc040b340), 9);
    c = gg(c, d, a, b, m[11].wrapping_add(0x265e5a51), 14);
    b = gg(b, c, d, a, m[0].wrapping_add(0xe9b6c7aa), 20);
    a = gg(a, b, c, d, m[5].wrapping_add(0xd62f105d), 5);
    d = gg(d, a, b, c, m[10].wrapping_add(0x02441453), 9);
    c = gg(c, d, a, b, m[15].wrapping_add(0xd8a1e681), 14);
    b = gg(b, c, d, a, m[4].wrapping_add(0xe7d3fbc8), 20);
    a = gg(a, b, c, d, m[9].wrapping_add(0x21e1cde6), 5);
    d = gg(d, a, b, c, m[14].wrapping_add(0xc33707d6), 9);
    c = gg(c, d, a, b, m[3].wrapping_add(0xf4d50d87), 14);
    b = gg(b, c, d, a, m[8].wrapping_add(0x455a14ed), 20);
    a = gg(a, b, c, d, m[13].wrapping_add(0xa9e3e905), 5);
    d = gg(d, a, b, c, m[2].wrapping_add(0xfcefa3f8), 9);
    c = gg(c, d, a, b, m[7].wrapping_add(0x676f02d9), 14);
    b = gg(b, c, d, a, m[12].wrapping_add(0x8d2a4c8a), 20);
    a = hh(a, b, c, d, m[5].wrapping_add(0xfffa3942), 4);
    d = hh(d, a, b, c, m[8].wrapping_add(0x8771f681), 11);
    c = hh(c, d, a, b, m[11].wrapping_add(0x6d9d6122), 16);
    b = hh(b, c, d, a, m[14].wrapping_add(0xfde5380c), 23);
    a = hh(a, b, c, d, m[1].wrapping_add(0xa4beea44), 4);
    d = hh(d, a, b, c, m[4].wrapping_add(0x4bdecfa9), 11);
    c = hh(c, d, a, b, m[7].wrapping_add(0xf6bb4b60), 16);
    b = hh(b, c, d, a, m[10].wrapping_add(0xbebfbc70), 23);
    a = hh(a, b, c, d, m[13].wrapping_add(0x289b7ec6), 4);
    d = hh(d, a, b, c, m[0].wrapping_add(0xeaa127fa), 11);
    c = hh(c, d, a, b, m[3].wrapping_add(0xd4ef3085), 16);
    b = hh(b, c, d, a, m[6].wrapping_add(0x04881d05), 23);
    a = hh(a, b, c, d, m[9].wrapping_add(0xd9d4d039), 4);
    d = hh(d, a, b, c, m[12].wrapping_add(0xe6db99e5), 11);
    c = hh(c, d, a, b, m[15].wrapping_add(0x1fa27cf8), 16);
    b = hh(b, c, d, a, m[2].wrapping_add(0xc4ac5665), 23);
    a = ii(a, b, c, d, m[0].wrapping_add(0xf4292244), 6);
    d = ii(d, a, b, c, m[7].wrapping_add(0x432aff97), 10);
    c = ii(c, d, a, b, m[14].wrapping_add(0xab9423a7), 15);
    b = ii(b, c, d, a, m[5].wrapping_add(0xfc93a039), 21);
    a = ii(a, b, c, d, m[12].wrapping_add(0x655b59c3), 6);
    d = ii(d, a, b, c, m[3].wrapping_add(0x8f0ccc92), 10);
    c = ii(c, d, a, b, m[10].wrapping_add(0xffeff47d), 15);
    b = ii(b, c, d, a, m[1].wrapping_add(0x85845dd1), 21);
    a = ii(a, b, c, d, m[8].wrapping_add(0x6fa87e4f), 6);
    d = ii(d, a, b, c, m[15].wrapping_add(0xfe2ce6e0), 10);
    c = ii(c, d, a, b, m[6].wrapping_add(0xa3014314), 15);
    b = ii(b, c, d, a, m[13].wrapping_add(0x4e0811a1), 21);
    a = ii(a, b, c, d, m[4].wrapping_add(0xf7537e82), 6);
    d = ii(d, a, b, c, m[11].wrapping_add(0xbd3af235), 10);
    c = ii(c, d, a, b, m[2].wrapping_add(0x2ad7d2bb), 15);
    b = ii(b, c, d, a, m[9].wrapping_add(0xeb86d391), 21);
    st[0] = st[0].wrapping_add(a);
    st[1] = st[1].wrapping_add(b);
    st[2] = st[2].wrapping_add(c);
    st[3] = st[3].wrapping_add(d);
}

/// An MD5 hasher fed in pieces.
pub(super) struct Md5 {
    st: [u32; 4],
    buf: [u8; 64],
    n: usize,
    len: u64,
}

impl Default for Md5 {
    fn default() -> Self {
        Self {
            st: [0x67452301, 0xefcdab89, 0x98badcfe, 0x10325476],
            buf: [0; 64],
            n: 0,
            len: 0,
        }
    }
}

impl Md5 {
    pub(super) fn update(&mut self, mut data: &[u8]) {
        self.len = self.len.wrapping_add(data.len() as u64);
        if self.n > 0 {
            let take = (64 - self.n).min(data.len());
            self.buf[self.n..self.n + take].copy_from_slice(&data[..take]);
            self.n += take;
            data = &data[take..];
            if self.n < 64 {
                return;
            }
            let b = self.buf;
            compress(&mut self.st, &b);
            self.n = 0;
        }
        let (blocks, rest) = data.as_chunks::<64>();
        for b in blocks {
            compress(&mut self.st, b);
        }
        self.buf[..rest.len()].copy_from_slice(rest);
        self.n = rest.len();
    }

    pub(super) fn finish(mut self) -> [u8; 16] {
        let bits = self.len.wrapping_mul(8);
        let mut pad = [0u8; 72];
        pad[0] = 0x80;
        let n = if self.n < 56 {
            56 - self.n
        } else {
            120 - self.n
        };
        self.update(&pad[..n]);
        self.update(&bits.to_le_bytes());
        let mut out = [0u8; 16];
        for (o, w) in out.as_chunks_mut::<4>().0.iter_mut().zip(self.st) {
            *o = w.to_le_bytes();
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::Md5;

    fn hex(data: &[&[u8]]) -> String {
        let mut h = Md5::default();
        for d in data {
            h.update(d);
        }
        h.finish().iter().map(|b| format!("{b:02x}")).collect()
    }

    #[test]
    fn rfc1321_vectors() {
        let v: [(&[u8], &str); 7] = [
            (b"", "d41d8cd98f00b204e9800998ecf8427e"),
            (b"a", "0cc175b9c0f1b6a831c399e269772661"),
            (b"abc", "900150983cd24fb0d6963f7d28e17f72"),
            (b"message digest", "f96b697d7cb7938d525a2f31aaf161d0"),
            (
                b"abcdefghijklmnopqrstuvwxyz",
                "c3fcd3d76192e4007dfb496cca67e13b",
            ),
            (
                b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789",
                "d174ab98d277d9f5a5611c2c9f419d9f",
            ),
            (
                b"12345678901234567890123456789012345678901234567890123456789012345678901234567890",
                "57edf4a22be3c955ac49da2e2107b67a",
            ),
        ];
        for (input, want) in v {
            assert_eq!(hex(&[input]), want);
            // The same bytes fed in pieces of every split.
            for cut in 0..input.len() {
                assert_eq!(hex(&[&input[..cut], &input[cut..]]), want);
            }
        }
        let million = vec![b'a'; 1_000_000];
        assert_eq!(hex(&[&million]), "7707d6ae4e027c70eea2a935c2296f21");
        assert_eq!(
            hex(&[&million[..333], &million[333..999_999], b"a"]),
            "7707d6ae4e027c70eea2a935c2296f21"
        );
    }
}
