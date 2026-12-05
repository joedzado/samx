//! `samx markdup` internals on arbitrary BAM records (layout in
//! `samx::cmd::markdup::fuzzing::fuzz_records`). Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::markdup::fuzzing::fuzz_records(data);
});
