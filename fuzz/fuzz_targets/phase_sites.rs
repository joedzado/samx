//! `samx phase`'s -l site-list reader (plain or gzip) on arbitrary bytes. Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::phase::fuzzing::fuzz_sites(data);
});
