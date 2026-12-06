//! `samx head` on arbitrary file bytes: header text per format (`sam_hdr_str`, BAM sanitising,
//! CRAM rebuild), SAM record lines with htslib's repairs, raw BAM/CRAM records and the
//! FASTA/FASTQ record reader. Layout: a byte picking the file name (bits 0-1; its extension
//! steers detection) and, with bit 7, BGZF-compressing the file first; then the header count
//! (0xff: all) and the record count; then the file. Must never panic or hang.
#![no_main]

use libfuzzer_sys::fuzz_target;
use samx_core::index::bgzf_compress;

fuzz_target!(|data: &[u8]| {
    let [mode, h, n, rest @ ..] = data else {
        return;
    };
    let mut input = vec![mode & 0x7f, *h, *n];
    if mode & 0x80 != 0 {
        match bgzf_compress(rest) {
            Ok(z) => input.extend_from_slice(&z),
            Err(_) => return,
        }
    } else {
        input.extend_from_slice(rest);
    }
    samx::cmd::head::fuzzing::fuzz_head(&input);
});
