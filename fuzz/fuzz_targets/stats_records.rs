//! `samx stats` on arbitrary SAM / BAM bytes: record decoding, every collector (filters, base and
//! quality tables, coverage, GC-depth with a synthetic reference, insert sizes, `-S` split hash,
//! regions, `--ref-stats`) and the output of every section. Layout in
//! `samx::cmd::stats::fuzzing`. Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::stats::fuzzing::fuzz_stats(data);
});
