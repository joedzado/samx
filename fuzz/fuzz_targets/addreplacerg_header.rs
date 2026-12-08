//! `samx addreplacerg` -r line parsing and header edits on arbitrary headers (layout in
//! `samx::cmd::addreplacerg::fuzzing::fuzz_header`). Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::addreplacerg::fuzzing::fuzz_header(data);
});
