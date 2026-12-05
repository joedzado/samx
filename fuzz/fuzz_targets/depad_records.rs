//! `samx depad` on arbitrary BAM bytes with a padded FASTA. Layout: three option bytes, then
//! the uncompressed BAM stream. Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::depad::fuzzing::fuzz_depad(data);
});
