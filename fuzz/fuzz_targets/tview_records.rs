//! `samx tview -d T/-d H` on arbitrary BAM bytes (pileup, level allocation, consensus caller,
//! both writers). Layout: three option bytes, then the uncompressed BAM stream. Must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::tview::fuzzing::fuzz_tview(data);
});
