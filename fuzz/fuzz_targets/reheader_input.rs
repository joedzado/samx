//! `samx reheader` on arbitrary input files: BAM header and BGZF blocks, CRAM file head, header
//! container and in-place rewrite (layout in `samx::cmd::reheader::fuzzing::fuzz_input`). Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::reheader::fuzzing::fuzz_input(data);
});
