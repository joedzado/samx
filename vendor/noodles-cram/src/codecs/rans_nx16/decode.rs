pub mod bit_pack;
mod fast;
mod order_0;
mod order_1;
mod rle;
mod stripe;

use std::io;

use super::{ALPHABET_SIZE, Flags};
use crate::io::reader::num::{read_u8, read_u32_le, read_uint7_as};

pub fn decode(mut src: &[u8], mut uncompressed_size: usize) -> io::Result<Vec<u8>> {
    let flags = read_flags(&mut src)?;

    let state_count = flags.state_count();

    if flags.has_uncompressed_size() {
        uncompressed_size = read_uncompressed_size(&mut src)?;
    }

    // samx patch: as htslib, an output of `INT_MAX` bytes or more is an error (checked again
    // after the RLE / bit-pack sizes).
    check_size(uncompressed_size)?;

    if flags.is_striped() {
        return stripe::decode(&mut src, uncompressed_size);
    }

    let bit_pack_context = if flags.is_bit_packed() {
        let (ctx, len) = bit_pack::read_context(&mut src, uncompressed_size)?;
        uncompressed_size = len;
        Some(ctx)
    } else {
        None
    };

    let rle_context = if flags.is_rle() {
        let (ctx, len) = rle::read_context(&mut src, state_count, uncompressed_size)?;
        uncompressed_size = len;
        Some(ctx)
    } else {
        None
    };

    check_size(uncompressed_size)?;

    // samx patch: a CAT (uncompressed) block shorter than its stored size is an error, as in
    // htslib (checked before allocating); a longer one is cut to the stored size.
    if flags.is_uncompressed() && src.len() < uncompressed_size {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "uncompressed block shorter than its stored size",
        ));
    }

    let mut dst = vec![0; uncompressed_size];

    if flags.is_uncompressed() {
        dst.copy_from_slice(&src[..uncompressed_size]);
    } else if flags.order() == 0 {
        order_0::decode(&mut src, &mut dst, state_count)?;
    } else {
        order_1::decode(&mut src, &mut dst, state_count)?;
    };

    if let Some(ctx) = rle_context {
        dst = rle::decode(&dst, &ctx)?;
    }

    if let Some(ctx) = bit_pack_context {
        dst = bit_pack::decode(&dst, &ctx)?;
    }

    Ok(dst)
}

pub(super) fn check_size(uncompressed_size: usize) -> io::Result<()> {
    if uncompressed_size >= i32::MAX as usize {
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid uncompressed size",
        ))
    } else {
        Ok(())
    }
}

fn read_flags(src: &mut &[u8]) -> io::Result<Flags> {
    read_u8(src).map(Flags::from)
}

fn read_uncompressed_size(src: &mut &[u8]) -> io::Result<usize> {
    read_uint7_as(src)
}

fn read_alphabet(src: &mut &[u8]) -> io::Result<[bool; ALPHABET_SIZE]> {
    const NUL: u8 = 0x00;

    let mut alphabet = [false; ALPHABET_SIZE];

    let mut sym = read_u8(src)?;
    let mut prev_sym = sym;

    loop {
        alphabet[usize::from(sym)] = true;

        sym = read_u8(src)?;

        if sym == NUL {
            break;
        }

        if sym - 1 == prev_sym {
            let len = read_u8(src)?;

            for _ in 0..len {
                alphabet[usize::from(sym)] = true;
                // samx patch: a run past 255 is an error (htslib `decode_alphabet`), not an
                // overflow panic.
                sym = sym.checked_add(1).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "invalid alphabet run")
                })?;
            }
        }

        prev_sym = sym;
    }

    Ok(alphabet)
}

fn read_states(src: &mut &[u8], state_count: usize) -> io::Result<Vec<u32>> {
    // samx patch: as htslib (`RansDecInit` then `R < RANS_BYTE_L`), a state below the lower bound
    // is an error.
    (0..state_count)
        .map(|_| {
            let s = read_u32_le(src)?;
            if s < (1 << 15) {
                return Err(io::Error::new(io::ErrorKind::InvalidData, "invalid rANS state"));
            }
            Ok(s)
        })
        .collect()
}

/// samx patch: htslib's check after `normalise_freq_shift`: the frequencies must add up to exactly
/// `1 << bits` (malformed tables are errors instead of overflowing the state arithmetic).
fn check_frequencies(frequencies: &[u32; ALPHABET_SIZE], bits: u32) -> io::Result<()> {
    let total = 1u32 << bits;
    let mut x = 0u32;

    for &f in frequencies {
        if f > total - x {
            return Err(invalid_frequencies());
        }
        x += f;
    }

    if x == total {
        Ok(())
    } else {
        Err(invalid_frequencies())
    }
}

fn invalid_frequencies() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "invalid rANS frequency table")
}

fn state_cumulative_frequency(s: u32, bits: u32) -> u32 {
    s & ((1 << bits) - 1)
}

/// samx patch: a frequency -> symbol lookup table (htslib does the same) instead of a linear scan
/// over the alphabet per decoded symbol. Entry `f` is exactly what
/// the linear scan `cumulative_frequencies_symbol` returned for `f` (255 where no symbol covers it).
fn build_symbol_table(cumulative_frequencies: &[u32; ALPHABET_SIZE], bits: u32) -> Vec<u8> {
    let n = 1usize << bits;
    let mut table = vec![255; n];

    for sym in 0..255 {
        let start = (cumulative_frequencies[sym] as usize).min(n);
        let end = (cumulative_frequencies[sym + 1] as usize).min(n);

        if start < end {
            table[start..end].fill(sym as u8);
        }
    }

    table
}

#[cfg(test)]
fn cumulative_frequencies_symbol(cumulative_frequencies: &[u32], frequency: u32) -> u8 {
    let mut sym = 0;

    while sym < 255 && frequency >= cumulative_frequencies[usize::from(sym + 1)] {
        sym += 1;
    }

    sym
}

// samx patch: unsigned 32-bit arithmetic that wraps, as htslib's.
fn state_step(s: u32, f: u32, g: u32, bits: u32) -> u32 {
    f.wrapping_mul(s >> bits)
        .wrapping_add(s & ((1 << bits) - 1))
        .wrapping_sub(g)
}

fn state_renormalize(mut s: u32, src: &mut &[u8]) -> io::Result<u32> {
    if s < (1 << 15) {
        s = (s << 16) + read_u16_le(src).map(u32::from)?;
    }

    Ok(s)
}

fn read_u16_le(src: &mut &[u8]) -> io::Result<u16> {
    let (buf, rest) = src
        .split_first_chunk()
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))?;

    *src = rest;

    Ok(u16::from_le_bytes(*buf))
}

fn split_off<'a>(src: &mut &'a [u8], len: usize) -> io::Result<&'a [u8]> {
    let (buf, rest) = src
        .split_at_checked(len)
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))?;

    *src = rest;

    Ok(buf)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_push_context_matches_push_entries() {
        let mut cases: Vec<[u32; ALPHABET_SIZE]> = vec![[0; ALPHABET_SIZE], [16; ALPHABET_SIZE]];
        let mut f = [0; ALPHABET_SIZE];
        f[b'A' as usize] = 1000;
        f[b'C' as usize] = 1000;
        f[b'G' as usize] = 2000;
        f[255] = 96;
        cases.push(f);
        let mut short = [0; ALPHABET_SIZE];
        short[3] = 7;
        cases.push(short);
        cases.push([100; ALPHABET_SIZE]); // sums past 4096
        let mut big = [0; ALPHABET_SIZE];
        big[9] = 70_000; // frequency too large for an entry
        cases.push(big);
        let mut wrap = [0; ALPHABET_SIZE];
        wrap[1] = u32::MAX; // cumulative frequencies wrap
        wrap[2] = 5;
        cases.push(wrap);
        for f in cases {
            let cf: [u32; ALPHABET_SIZE] = {
                let mut c = [0u32; ALPHABET_SIZE];
                for i in 1..ALPHABET_SIZE {
                    c[i] = c[i - 1].wrapping_add(f[i - 1]);
                }
                c
            };
            for bits in [10, 12] {
                let (mut a, mut b) = (Vec::new(), Vec::new());
                let ok_a = fast::push_context(&f, &cf, bits, &mut a);
                let ok_b = fast::push_entries(&f, &cf, &build_symbol_table(&cf, bits), &mut b);
                assert_eq!(ok_a, ok_b);
                if ok_a {
                    let key = |e: &fast::Entry| (e.freq, e.bias, e.sym);
                    assert_eq!(
                        a.iter().map(key).collect::<Vec<_>>(),
                        b.iter().map(key).collect::<Vec<_>>()
                    );
                }
            }
        }
    }

    #[test]
    fn test_read_alphabet_run_past_255() {
        // 0xfd, then 0xfe starts a run of 1: 0xfd..=0xff.
        let mut src = &[0xfd, 0xfe, 0x01, 0x00][..];
        let alphabet = read_alphabet(&mut src).unwrap();
        assert!(alphabet[0xfd] && alphabet[0xfe] && alphabet[0xff]);
        assert_eq!(alphabet.iter().filter(|&&a| a).count(), 3);

        // A run of 2 from 0xfe would end at 0x100.
        let mut src = &[0xfd, 0xfe, 0x02, 0x00][..];
        assert_eq!(
            read_alphabet(&mut src).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
    }

    #[test]
    fn test_symbol_table_matches_scan() {
        let mut cases: Vec<[u32; ALPHABET_SIZE]> = Vec::new();
        let mut f = [0; ALPHABET_SIZE];
        f[b'A' as usize] = 1000;
        f[b'C' as usize] = 1000;
        f[b'G' as usize] = 2000;
        f[255] = 96;
        cases.push(f);
        cases.push([0; ALPHABET_SIZE]);
        cases.push([16; ALPHABET_SIZE]);
        cases.push([100; ALPHABET_SIZE]); // sums past 4096
        let mut short = [0; ALPHABET_SIZE];
        short[3] = 7;
        cases.push(short);
        for f in cases {
            let cf = order_0::build_cumulative_frequencies(&f);
            let table = build_symbol_table(&cf, 12);
            for x in 0..4096u32 {
                assert_eq!(table[x as usize], cumulative_frequencies_symbol(&cf, x), "f={x}");
            }
        }
    }

    #[test]
    fn test_decode_order_0() -> io::Result<()> {
        let src = [
            0x00, // flags = {empty}
            0x07, // uncompressed len = 7
            0x64, 0x65, 0x00, 0x6c, 0x6e, 0x6f, 0x00, 0x73, 0x00, 0x01, 0x01, 0x01, 0x01, 0x03,
            0x01, 0x00, 0x26, 0x20, 0x00, 0x00, 0xb8, 0x0a, 0x00, 0x00, 0xd8, 0x0a, 0x00, 0x00,
            0x00, 0x04, 0x00,
        ];

        assert_eq!(decode(&src, 0)?, b"noodles");

        Ok(())
    }

    #[test]
    fn test_decode_order_1() -> io::Result<()> {
        let src = [
            0x01, // flags = ORDER
            0x4d, // uncompressed len = 77
            0xa0, 0x00, 0x64, 0x65, 0x00, 0x6c, 0x6e, 0x6f, 0x00, 0x73, 0x00, 0x00, 0x00, 0x01,
            0x01, 0x00, 0x00, 0x01, 0x01, 0x00, 0x00, 0x00, 0x00, 0x0f, 0x00, 0x00, 0x01, 0x00,
            0x02, 0x00, 0x01, 0x0f, 0x00, 0x02, 0x01, 0x00, 0x01, 0x01, 0x0f, 0x00, 0x02, 0x00,
            0x03, 0x0f, 0x01, 0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x02, 0x0f, 0x00, 0x00, 0x00,
            0x05, 0x10, 0x80, 0x72, 0x60, 0x00, 0x80, 0x8b, 0x5f, 0x00, 0xc0, 0xb0, 0x60, 0x00,
            0x40, 0x49, 0x39, 0x00,
        ];

        assert_eq!(
            decode(&src, 0)?,
            b"nnnnnnnnnnnnooooooooooooooooddddddddddddddllllllllllllllleeeeeeeeeessssssssss"
        );

        Ok(())
    }

    #[test]
    fn test_decode_stripe() -> io::Result<()> {
        let src = [
            0x08, // flags = STRIPE
            0x07, // uncompressed len = 7
            0x04, 0x17, 0x17, 0x17, 0x15, 0x00, 0x02, 0x6c, 0x6e, 0x00, 0x01, 0x01, 0x00, 0x08,
            0x01, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x80, 0x00, 0x00,
            0x00, 0x02, 0x65, 0x6f, 0x00, 0x01, 0x01, 0x00, 0x08, 0x01, 0x00, 0x00, 0x00, 0x01,
            0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x02, 0x6f, 0x73, 0x00,
            0x01, 0x01, 0x00, 0x00, 0x01, 0x00, 0x00, 0x08, 0x01, 0x00, 0x00, 0x80, 0x00, 0x00,
            0x00, 0x80, 0x00, 0x00, 0x00, 0x01, 0x64, 0x00, 0x01, 0x00, 0x80, 0x00, 0x00, 0x00,
            0x80, 0x00, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x02, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x22, 0x00, 0x81, 0x11, 0x01, 0x7f, 0x00,
        ];

        assert_eq!(decode(&src, 0)?, b"noodles");

        Ok(())
    }

    #[test]
    fn test_decode_uncompressed() -> io::Result<()> {
        let src = [
            0x20, // flags = CAT
            0x07, // uncompressed len = 7
            0x6e, 0x6f, 0x6f, 0x64, 0x6c, 0x65, 0x73,
        ];

        assert_eq!(decode(&src, 0)?, b"noodles");

        Ok(())
    }

    #[test]
    fn test_decode_rle() -> io::Result<()> {
        let src = [
            0x40, // flags = RLE
            0x0d, // uncompressed len = 13
            0x06, 0x06, 0x17, 0x01, 0x07, 0x6f, 0x00, 0x02, 0x01, 0x01, 0x00, 0x00, 0x01, 0x00,
            0x00, 0x0c, 0x02, 0x00, 0x00, 0x08, 0x02, 0x00, 0x00, 0x80, 0x00, 0x00, 0x64, 0x65,
            0x00, 0x6c, 0x6e, 0x6f, 0x00, 0x73, 0x00, 0x03, 0x01, 0x01, 0x01, 0x01, 0x01, 0x00,
            0x3a, 0x20, 0x00, 0x00, 0x7c, 0x20, 0x00, 0x00, 0x52, 0x01, 0x00, 0x00, 0x08, 0x04,
            0x00,
        ];

        assert_eq!(decode(&src, 0)?, b"noooooooodles");

        Ok(())
    }

    #[test]
    fn test_decode_bit_packing_with_6_symbols() -> io::Result<()> {
        let src = [
            0x80, // flags = PACK
            0x07, // uncompressed len = 7
            0x06, 0x64, 0x65, 0x6c, 0x6e, 0x6f, 0x73, 0x04, 0x04, 0x05, 0x00, 0x12, 0x43, 0x00,
            0x01, 0x01, 0x01, 0x01, 0x00, 0x0c, 0x02, 0x00, 0x00, 0x00, 0x02, 0x00, 0x00, 0x08,
            0x02, 0x00, 0x00, 0x04, 0x02, 0x00,
        ];

        assert_eq!(decode(&src, 0)?, b"noodles");

        Ok(())
    }
}
