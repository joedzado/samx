//! `samx merge` internals on arbitrary input: two header texts through the header merge (@SQ
//! order, @RG/@PG id collisions and their random renames, @PG links) and BAM record bodies through
//! `bam_translate` and the aux tag edits. Layout: `<flags><seed>` header A `\0\0` header B `\0\0`
//! records, each a little-endian u32 length plus body. Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx_core::sort::fuzzing::fuzz_merge(data);
});
