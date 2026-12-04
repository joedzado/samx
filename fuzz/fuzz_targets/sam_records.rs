//! The `depth`/`coverage` SAM fast path against noodles: every line the fast parser accepts
//! must parse with noodles to the same fields. Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::depth::fuzzing::fuzz_sam_lines(data);
});
