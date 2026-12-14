//! `samx dict` on arbitrary FASTA/FASTQ/gzip/BGZF inputs with `-H`, `-A`, `-a`, `-s`, `-u`, and
//! `-l` (layout in `samx::cmd::dict::fuzzing::fuzz_input`). Must never panic or OOM.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::dict::fuzzing::fuzz_input(data);
});
