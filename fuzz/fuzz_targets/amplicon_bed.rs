//! The primer BED reader of `samx ampliconclip` / `ampliconstats` (samtools' `kgetline` + `sscanf`
//! line handling) and the `--primer-counts` table, on arbitrary bytes. Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::ampliconclip::fuzzing::fuzz_bed(data);
});
