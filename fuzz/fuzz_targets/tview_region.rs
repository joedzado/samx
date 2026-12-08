//! `samx tview -p` region parsing (hts_parse_region rules: braces, `,` separators, `AN:`
//! aliases, names containing `:` and `-`). Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::tview::fuzzing::fuzz_region(data);
});
