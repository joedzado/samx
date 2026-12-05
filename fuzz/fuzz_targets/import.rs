//! `samx import` on arbitrary FASTQ/FASTA files (layout in `samx::cmd::import::fuzzing::fuzz`).
//! Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::import::fuzzing::fuzz(data);
});
