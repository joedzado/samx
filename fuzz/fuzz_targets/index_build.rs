//! `samx index` builder on arbitrary input. The first byte picks the mode: odd means "the rest is
//! a decompressed BAM/SAM stream" (wrapped in BGZF here so the fuzzer reaches the record
//! parsers), even means "the rest is the raw file". Must never panic or hang.
#![no_main]

use libfuzzer_sys::fuzz_target;
use samx_core::index::{BuildOptions, bgzf_compress, build};

fuzz_target!(|data: &[u8]| {
    let Some((&mode, rest)) = data.split_first() else {
        return;
    };
    let input = if mode & 1 == 1 {
        match bgzf_compress(rest) {
            Ok(z) => z,
            Err(_) => return,
        }
    } else {
        rest.to_vec()
    };
    let min_shift = if mode & 2 == 2 { 14 } else { 0 };
    let threads = i32::from(mode & 4 == 4);
    // Bit 3: threads as samx's default (no `-@`) instead of an explicit `-@`.
    let threads_given = mode & 8 == 0;
    let _ = build(
        &input[..],
        BuildOptions {
            min_shift,
            threads,
            threads_given,
        },
    );
});
