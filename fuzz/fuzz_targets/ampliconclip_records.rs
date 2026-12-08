//! `samx ampliconclip` on arbitrary BAM records and primers: matching, soft/hard clipping, OA,
//! the length filters and the writers (layout in `samx::cmd::ampliconclip::fuzzing::fuzz_records`).
//! Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::ampliconclip::fuzzing::fuzz_records(data);
});
