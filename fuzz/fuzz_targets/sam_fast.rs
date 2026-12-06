//! The shared fast SAM parser (`samx_core::samfast` behind `AlignmentReader::for_each_sam`, used
//! by `sort::Input` and `view`) against the noodles path on the same bytes: raw records byte for
//! byte, SAM text, fallback records and errors. Layout in `samx_core::samfast::fuzz`.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx_core::samfast::fuzz(data);
});
