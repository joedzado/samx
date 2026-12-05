//! `samx quickcheck` on arbitrary file bytes: format detection (`hts_detect_format2`, including
//! gzip/xz peeking and text sniffing), the SAM/BAM/CRAM header checks and the EOF checks. The
//! first byte picks the file name (bits 0-2; its extension steers detection) and `-u` (bit 7);
//! with bit 6 the rest is BGZF-compressed first so the fuzzer reaches the BAM and BGZF-SAM header
//! parsers. Must never panic or hang.
#![no_main]

use libfuzzer_sys::fuzz_target;
use samx_core::index::bgzf_compress;

fuzz_target!(|data: &[u8]| {
    let Some((&mode, rest)) = data.split_first() else {
        return;
    };
    let mut input = vec![mode & !0x40];
    if mode & 0x40 != 0 {
        match bgzf_compress(rest) {
            Ok(z) => input.extend_from_slice(&z),
            Err(_) => return,
        }
    } else {
        input.extend_from_slice(rest);
    }
    samx::cmd::quickcheck::fuzzing::fuzz_quickcheck(&input);
});
