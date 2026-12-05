mod context;

use std::io;

pub use self::context::{Context, read_context};
use crate::{
    codecs::rans_nx16::ALPHABET_SIZE,
    io::reader::num::{read_u8, read_uint7_slice},
};

pub fn decode(mut src: &[u8], ctx: &Context<'_>) -> io::Result<Vec<u8>> {
    let mut context_src = &ctx.src[..];

    let rle_alphabet = read_rle_alphabet(&mut context_src)?;

    let mut dst = vec![0; ctx.len];

    // samx patch: index the input and fill runs instead of reading one byte at a time through
    // `io::Read` (same output and errors).
    let mut i = 0;
    let mut o = 0;

    while o < dst.len() {
        let Some(&sym) = src.get(i) else {
            src = &src[src.len()..];
            read_u8(&mut src)?;
            unreachable!("reading past the end fails");
        };
        i += 1;

        dst[o] = sym;
        o += 1;

        if rle_alphabet[usize::from(sym)] {
            let len = usize::try_from(read_uint7_slice(&mut context_src)?)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
            let end = o.saturating_add(len).min(dst.len());
            if let Some(run) = dst.get_mut(o..o + 16) {
                // Short runs (most of them) take one 16-byte store instead of a `memset` call;
                // bytes past `end` are overwritten by what follows.
                run.copy_from_slice(&[sym; 16]);
                if end > o + 16 {
                    dst[o + 16..end].fill(sym);
                }
            } else {
                dst[o..end].fill(sym);
            }
            o = end;
        }
    }

    Ok(dst)
}

fn read_rle_alphabet(src: &mut &[u8]) -> io::Result<[bool; ALPHABET_SIZE]> {
    let mut alphabet = [false; ALPHABET_SIZE];

    let symbol_count = {
        let n = read_u8(src).map(usize::from)?;
        if n == 0 { ALPHABET_SIZE } else { n }
    };

    for _ in 0..symbol_count {
        let sym = read_u8(src)?;
        alphabet[usize::from(sym)] = true;
    }

    Ok(alphabet)
}
