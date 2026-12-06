//! `samx consensus` on arbitrary BAM bytes (every mode, format and the block-parallel path).
//! Layout: three option bytes, then the uncompressed BAM stream. Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::consensus::fuzzing::fuzz_consensus(data);
});
