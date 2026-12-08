//! `samx view -z / -B / -x / -P` record edits and region parsing on arbitrary BAM records (layout
//! in `samx::cmd::view::fuzzing::fuzz_records`). Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::view::fuzzing::fuzz_records(data);
});
