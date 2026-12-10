//! `samx reference`: `-e` on arbitrary CRAM bytes, or MD:Z mode on arbitrary BAM bytes
//! (first byte odd or even). Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::reference::fuzzing::fuzz_reference(data);
});
