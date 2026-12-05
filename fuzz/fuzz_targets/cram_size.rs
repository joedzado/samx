//! `samx cram-size` on arbitrary bytes taken as a CRAM file (container and block headers,
//! compression headers): must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::cram_size::fuzzing::fuzz(data);
});
