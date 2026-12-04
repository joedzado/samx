//! `samx view -e` filter expressions: the first line is the expression, the rest are SAM record
//! lines evaluated against a fixed header. Compiling and evaluating must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;
use samx::cmd::view::expr::Filter;
use samx_core::io::{AlignmentReader, ReaderOptions};

const HEADER: &[u8] = b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:g1\tLB:lib\n";

fuzz_target!(|data: &[u8]| {
    let (expr, records) = match data.iter().position(|&b| b == b'\n') {
        Some(i) => (&data[..i], &data[i + 1..]),
        None => (data, &b"r1\t0\tchr1\t10\t30\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:1\n"[..]),
    };
    let Ok(expr) = std::str::from_utf8(expr) else {
        return;
    };
    let Ok(filter) = Filter::compile(expr) else {
        return;
    };
    let mut sam = HEADER.to_vec();
    sam.extend_from_slice(records);
    let input: Box<dyn std::io::BufRead> = Box::new(std::io::Cursor::new(sam));
    let Ok(mut reader) = AlignmentReader::from_reader(input, &ReaderOptions::default()) else {
        return;
    };
    let Ok(header) = reader.read_header() else {
        return;
    };
    let parsed = header.parsed().clone();
    let _ = reader.for_each_record(&parsed, |r| {
        let _ = filter.passes(&header, r);
        Ok(true)
    });
});
