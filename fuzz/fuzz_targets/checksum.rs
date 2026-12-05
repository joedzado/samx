//! `samx checksum -m` on arbitrary report text (layout in `samx::cmd::checksum::fuzzing::fuzz`).
//! Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::checksum::fuzzing::fuzz(data);
});
