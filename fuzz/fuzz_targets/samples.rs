//! `samx samples` on arbitrary SAM/BAM/CRAM inputs, index files (BAI/CSI/CRAI), and FASTA
//! dictionaries (layout in `samx::cmd::samples::fuzzing::fuzz_input`). Must never panic or OOM.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::samples::fuzzing::fuzz_input(data);
});
