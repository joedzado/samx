//! `hts_crc32`: zlib's CRC-32 with the running value carried between calls. htslib calls
//! libdeflate's `libdeflate_crc32`, and so does this (the library is linked in through
//! `samx-core`'s `libdeflate-sys`, so no extra dependency is needed).

/// The byte-wise table of the reflected CRC-32 polynomial 0xEDB88320 (zlib's).
const TABLE: [u32; 256] = {
    let mut t = [0u32; 256];
    let mut i = 0;
    while i < 256 {
        let mut c = i as u32;
        let mut k = 0;
        while k < 8 {
            c = if c & 1 != 0 {
                0xedb8_8320 ^ (c >> 1)
            } else {
                c >> 1
            };
            k += 1;
        }
        t[i] = c;
        i += 1;
    }
    t
};

unsafe extern "C" {
    fn libdeflate_crc32(crc: u32, buf: *const u8, len: usize) -> u32;
}

/// `hts_crc32(crc, data, data.len())`; `crc32(0, ..)` starts a new checksum. An empty `data`
/// leaves `crc` alone (htslib guarantees a non-NULL pointer, so a zero length never restarts).
#[inline]
pub fn crc32(crc: u32, data: &[u8]) -> u32 {
    if data.is_empty() {
        return crc;
    }
    // A few bytes (the flag byte, counts, positions) cost less by table than by a library call.
    if data.len() < 16 {
        let mut c = !crc;
        for &b in data {
            c = TABLE[((c ^ u32::from(b)) & 0xff) as usize] ^ (c >> 8);
        }
        return !c;
    }
    // SAFETY: the pointer and length describe a live slice; libdeflate only reads it.
    unsafe { libdeflate_crc32(crc, data.as_ptr(), data.len()) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn known_values() {
        // CRC-32 of "123456789"
        assert_eq!(crc32(0, b"123456789"), 0xcbf4_3926);
        // carrying the running value equals one pass
        assert_eq!(crc32(crc32(0, b"1234"), b"56789"), 0xcbf4_3926);
        assert_eq!(crc32(7, b""), 7);
        assert_eq!(crc32(0, b""), 0);
        // the table path (under 16 bytes) and libdeflate agree
        let data: Vec<u8> = (0..40u8).map(|i| i.wrapping_mul(37)).collect();
        for len in 0..data.len() {
            for start in [0u32, 1, 0xdead_beef] {
                let lib = if len == 0 {
                    start
                } else {
                    // SAFETY: a live slice, read only.
                    unsafe { libdeflate_crc32(start, data.as_ptr(), len) }
                };
                assert_eq!(crc32(start, &data[..len]), lib, "len {len}");
            }
        }
    }
}
