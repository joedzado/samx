//! `samx calmd` on arbitrary BAM records: BAQ, MAPQ capping, MD/NM filling and the writers (layout in
//! `samx::cmd::calmd::fuzzing::fuzz_records`). Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::calmd::fuzzing::fuzz_records(data);
});
