//! `samx bedcov` on arbitrary BAM bytes (index query, pileup engine, every option). Layout:
//! three option bytes, then the uncompressed BAM stream. Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::bedcov::fuzzing::fuzz_bedcov(data);
});
