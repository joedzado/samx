//! `samx mpileup` on arbitrary BAM bytes (pileup engine, BAQ, every output column). Layout:
//! three option bytes, then the uncompressed BAM stream. Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::mpileup::fuzzing::fuzz_mpileup(data);
});
