use std::{
    io::{self, Read},
    num::NonZero,
};

use crate::io::reader::num::{read_u8, read_uint7_as};

pub(super) fn decode(src: &mut &[u8], uncompressed_size: usize) -> io::Result<Vec<u8>> {
    let chunk_count = read_chunk_count(src)?;

    let compressed_sizes = read_compressed_sizes(src, chunk_count)?;
    let uncompressed_sizes = build_uncompressed_sizes(uncompressed_size, chunk_count);

    let chunks: Vec<_> = compressed_sizes
        .into_iter()
        .zip(uncompressed_sizes)
        .map(|(compressed_size, uncompressed_size)| {
            let buf = split_off(src, compressed_size)?;
            super::decode(buf, uncompressed_size)
        })
        .collect::<io::Result<_>>()?;

    // samx patch: 4-way interleaving (the common case) without bounds checks per byte.
    if let [a, b, c, d] = &chunks[..]
        && let Some(dst) = transpose4([a, b, c, d], uncompressed_size)
    {
        return Ok(dst);
    }

    Ok(transpose(&chunks, uncompressed_size))
}

/// [`transpose`] for four chunks whose lengths are those [`build_uncompressed_sizes`] gives;
/// `None` otherwise.
fn transpose4(chunks: [&Vec<u8>; 4], uncompressed_size: usize) -> Option<Vec<u8>> {
    let sizes = build_uncompressed_sizes(uncompressed_size, const { NonZero::new(4).unwrap() });
    if chunks.iter().zip(&sizes).any(|(c, &n)| c.len() != n) {
        return None;
    }
    let full = uncompressed_size / 4;
    let mut dst = vec![0; uncompressed_size];
    let (body, tail) = dst.split_at_mut(full * 4);
    let [a, b, c, d] = chunks.map(|c| &c[..full]);
    for ((((row, &w), &x), &y), &z) in body.chunks_exact_mut(4).zip(a).zip(b).zip(c).zip(d) {
        row.copy_from_slice(&[w, x, y, z]);
    }
    for (t, chunk) in tail.iter_mut().zip(chunks) {
        *t = chunk[full];
    }
    Some(dst)
}

fn read_chunk_count<R>(reader: &mut R) -> io::Result<NonZero<usize>>
where
    R: Read,
{
    read_u8(reader).and_then(|n| {
        NonZero::try_from(usize::from(n)).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
    })
}

fn read_compressed_sizes<R>(reader: &mut R, chunk_count: NonZero<usize>) -> io::Result<Vec<usize>>
where
    R: Read,
{
    (0..chunk_count.get())
        .map(|_| read_uint7_as(reader))
        .collect()
}

// § 3.6 "Striped rANS Nx16" (2023-03-15): "The uncompressed data length may not necessary be an
// exact multiple of _N_, in which case the latter uncompressed sub-streams may be 1 byte shorter."
fn build_uncompressed_sizes(len: usize, chunk_count: NonZero<usize>) -> Vec<usize> {
    let n = chunk_count.get();

    (0..n)
        .map(|i| {
            // SAFETY: `n` > 0.
            let (q, r) = (len / n, len % n);
            if r > i { q + 1 } else { q }
        })
        .collect()
}

fn transpose<T>(chunks: &[T], uncompressed_size: usize) -> Vec<u8>
where
    T: AsRef<[u8]>,
{
    let mut dst = vec![0; uncompressed_size];

    for (i, chunk) in chunks.iter().enumerate() {
        // samx patch: a sub-stream longer than its share (RLE / bit-packed lengths come from the
        // data) is cut instead of indexing out of bounds.
        for (j, s) in chunk.as_ref().iter().enumerate() {
            if let Some(d) = dst.get_mut(j * chunks.len() + i) {
                *d = *s;
            }
        }
    }

    dst
}

fn split_off<'a>(src: &mut &'a [u8], len: usize) -> io::Result<&'a [u8]> {
    src.split_off(..len)
        .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_read_chunk_count() -> io::Result<()> {
        let src = [0x04];
        assert_eq!(
            read_chunk_count(&mut &src[..])?,
            const { NonZero::new(4).unwrap() }
        );

        let src = [];
        assert!(matches!(
            read_chunk_count(&mut &src[..]),
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof
        ));

        Ok(())
    }

    #[test]
    fn test_read_compressed_sizes() -> io::Result<()> {
        let src = [0x05, 0x04, 0x04];

        assert_eq!(
            read_compressed_sizes(&mut &src[..], const { NonZero::new(3).unwrap() })?,
            [5, 4, 4]
        );

        Ok(())
    }

    #[test]
    fn test_build_uncompressed_sizes() {
        assert_eq!(
            build_uncompressed_sizes(13, const { NonZero::new(3).unwrap() }),
            [5, 4, 4]
        );
    }

    #[test]
    fn test_transpose4_matches_transpose() {
        for len in 0..40 {
            let sizes = build_uncompressed_sizes(len, const { NonZero::new(4).unwrap() });
            let chunks: Vec<Vec<u8>> = sizes
                .iter()
                .enumerate()
                .map(|(i, &n)| (0..n).map(|j| (i * 64 + j) as u8).collect())
                .collect();
            let fast = transpose4([&chunks[0], &chunks[1], &chunks[2], &chunks[3]], len);
            assert_eq!(fast, Some(transpose(&chunks, len)), "len {len}");
        }
        let short = vec![vec![1u8; 2], vec![2; 2], vec![3; 2], vec![4; 1]];
        assert_eq!(transpose4([&short[0], &short[1], &short[2], &short[3]], 8), None);
    }

    #[test]
    fn test_transpose() {
        // § 3.6 "Striped rANS Nx16" (2023-03-15)
        let chunks = [&b"abcde"[..], &b"ABCD"[..], &b"1234"[..]];
        let actual = transpose(&chunks, 13);
        let expected = b"aA1bB2cC3dD4e";
        assert_eq!(actual, expected);
    }
}
