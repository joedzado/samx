//! `samx reheader`'s CRAM @SQ M5 step on arbitrary headers, `.fai` files and FASTA files (layout
//! in `samx::cmd::reheader::fuzzing::fuzz_m5`). Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::reheader::fuzzing::fuzz_m5(data);
});
