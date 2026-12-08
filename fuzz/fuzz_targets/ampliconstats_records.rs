//! `samx ampliconstats` on arbitrary BAM records, primers and settings: amplicon lookup,
//! accumulation, combining and the report (layout in
//! `samx::cmd::ampliconstats::fuzzing::fuzz_records`). Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::ampliconstats::fuzzing::fuzz_records(data);
});
