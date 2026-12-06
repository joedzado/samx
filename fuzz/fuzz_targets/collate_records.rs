//! `samx collate` internals on arbitrary input. Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::collate::fuzz(data);
});
