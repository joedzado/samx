//! `samx sort` internals on arbitrary input: the `-m` size parser, then BAM record bodies through
//! `bam_read1` validation, every sort order's key and comparison (klib merge sort and the
//! chunked heap merge) and the BAM/SAM writers. Layout: `<-m argument>\n<2-byte tag><records>`,
//! each record a little-endian u32 length plus body. Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx_core::sort::fuzzing::fuzz_records(data);
});
