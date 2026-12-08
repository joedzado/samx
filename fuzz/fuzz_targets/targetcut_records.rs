//! `samx targetcut` on arbitrary BAM bytes (pileup engine, BAQ, error model, HMM). Layout: three
//! option bytes, then the uncompressed BAM stream. Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::targetcut::fuzzing::fuzz_records(data);
});
