//! `samx depth` on arbitrary BAM bytes (raw BAM parser, record conversion and the depth engine).
//! Layout: three option bytes, then the uncompressed BAM stream. Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::depth::fuzzing::fuzz_depth(data);
});
