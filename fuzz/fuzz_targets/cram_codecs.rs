//! CRAM's own codecs on one block each: `[method, size lo, size hi, data...]`, where `method % 5`
//! picks rANS 4x8, rANS Nx16, arithmetic coding, fqzcomp or tok3, and the size is the block's
//! uncompressed size for the codecs that don't store it. Must never panic. The `cram_raw` target
//! only reaches these through CRC-checked blocks; this one finds codec bugs much faster.
//!
//! Inputs that declare a top-level output or name count over `MAX_SIZE` are skipped, as htslib's
//! codecs skip sizes over 100000 in fuzzing builds: the decoders allocate what the data declares
//! (htslib does too, per name for tok3), so a billion-name tok3 block is an OOM, not a bug.
#![no_main]

use libfuzzer_sys::fuzz_target;

const MAX_SIZE: usize = 1 << 20;

/// htslib's `var_get_u32` (CRAM 3.1 uint7).
fn uint7(src: &[u8]) -> Option<usize> {
    let mut n = 0usize;
    for &b in src.iter().take(5) {
        n = (n << 7) | usize::from(b & 0x7f);
        if b & 0x80 == 0 {
            return Some(n);
        }
    }
    None
}

fn u32_le(src: &[u8], at: usize) -> Option<usize> {
    let b = src.get(at..at + 4)?;
    Some(u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as usize)
}

fn too_big(method: u8, src: &[u8]) -> bool {
    const NO_SIZE: u8 = 0x10;
    let big = |n: Option<usize>| n.is_some_and(|n| n > MAX_SIZE);
    match method % 5 {
        // order, compressed size, uncompressed size
        0 => big(u32_le(src, 5)),
        // flags, then the size unless NOSZ
        1 | 2 => src
            .split_first()
            .is_some_and(|(&flags, rest)| flags & NO_SIZE == 0 && big(uint7(rest))),
        3 => big(uint7(src)),
        // uncompressed size, name count
        _ => big(u32_le(src, 0)) || big(u32_le(src, 4)),
    }
}

fuzz_target!(|data: &[u8]| {
    let [method, lo, hi, src @ ..] = data else {
        return;
    };
    if too_big(*method, src) {
        return;
    }
    let size = usize::from(u16::from_le_bytes([*lo, *hi]));
    let _ = noodles_cram::codecs::samx::decode(*method, src, size);
});
