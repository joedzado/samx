//! `samx reset` on arbitrary alignment inputs (SAM, BGZF-wrapped BAM, raw BAM, CRAM): record
//! mutation, tag keep/remove, `--dupflag`, `--no-RG`, `--no-PG`, `--reject-PG`, reverse-complement,
//! and aux filtering (layout in `samx::cmd::reset::fuzzing::fuzz_input`). Must never panic or OOM.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::reset::fuzzing::fuzz_input(data);
});
