//! `samx phase` on arbitrary BAM bytes (pileup engine, variant calls, phasing, -l, -b writers).
//! Layout: three option bytes, then the uncompressed BAM stream. Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::phase::fuzzing::fuzz_records(data);
});
