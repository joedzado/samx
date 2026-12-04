//! Region strings against a small header: must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;
use samx_core::header::Header;

fuzz_target!(|data: &[u8]| {
    let Ok(s) = std::str::from_utf8(data) else {
        return;
    };
    let header = Header::from_text(
        b"@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr1:1-2\tLN:5\n@SQ\tSN:{x}\tLN:5\n".to_vec(),
    )
    .unwrap();
    let _ = samx_core::region::parse(s, &header);
});
