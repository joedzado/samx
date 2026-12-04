//! `samx view -e` filter expressions: the first line is the expression, the rest are SAM record
//! lines evaluated against a fixed header. Compiling and evaluating must never panic, and a
//! decoded record and its raw BAM bytes (the two paths `samx view` takes) must give the same
//! result.
#![no_main]

use std::io::Write;
use std::sync::{Arc, Mutex};

use libfuzzer_sys::fuzz_target;
use samx::cmd::view::expr::Filter;
use samx_core::io::{AlignmentReader, AlignmentWriter, OutFormat, ReaderOptions, WriterOptions};

const HEADER: &[u8] = b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:g1\tLB:lib\n";

/// A `Write` whose bytes stay readable after the writer that owns it is gone.
#[derive(Clone, Default)]
struct Shared(Arc<Mutex<Vec<u8>>>);

impl Write for Shared {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.0.lock().expect("unpoisoned").extend_from_slice(buf);
        Ok(buf.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

fn reader(bytes: Vec<u8>) -> Option<AlignmentReader> {
    let input: Box<dyn std::io::BufRead> = Box::new(std::io::Cursor::new(bytes));
    AlignmentReader::from_reader(input, &ReaderOptions::default()).ok()
}

fuzz_target!(|data: &[u8]| {
    let (expr, records) = match data.iter().position(|&b| b == b'\n') {
        Some(i) => (&data[..i], &data[i + 1..]),
        None => (
            data,
            &b"r1\t0\tchr1\t10\t30\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:1\n"[..],
        ),
    };
    let Ok(expr) = std::str::from_utf8(expr) else {
        return;
    };
    let Ok(filter) = Filter::compile(expr) else {
        return;
    };
    let mut sam = HEADER.to_vec();
    sam.extend_from_slice(records);
    let Some(mut r) = reader(sam) else { return };
    let Ok(header) = r.read_header() else { return };
    let parsed = header.parsed().clone();

    // SAM records, evaluated decoded, and written to BAM.
    let bam = Shared::default();
    let opts = WriterOptions {
        format: OutFormat::Bam,
        ..Default::default()
    };
    let Ok(mut w) = AlignmentWriter::new(Box::new(bam.clone()), opts) else {
        return;
    };
    let _ = w.write_header(&header);
    let _ = r.for_each_record(&parsed, |rec| {
        let _ = filter.passes(&header, rec);
        let _ = w.write_record(&header, rec);
        Ok(true)
    });
    if w.finish().is_err() {
        return;
    }
    let bam = bam.0.lock().expect("unpoisoned").clone();

    // The BAM records: decoded (as `view -e` with edits) and raw (as plain `view -e`).
    let decoded_filter = Filter::compile(expr).expect("compiled once already");
    let mut decoded = Vec::new();
    if let Some(mut r) = reader(bam.clone())
        && let Ok(h) = r.read_header()
    {
        let p = h.parsed().clone();
        let _ = r.for_each_record(&p, |rec| {
            decoded.push(decoded_filter.passes(&h, rec).map_err(|e| e.to_string()));
            Ok(true)
        });
    }
    let raw_filter = Filter::compile(expr).expect("compiled once already");
    let mut raw = Vec::new();
    if let Some(mut r) = reader(bam)
        && let Ok(h) = r.read_header()
    {
        let n_targets = h.parsed().reference_sequences().len() as i32;
        let mut rec = Vec::new();
        if let Some(stream) = r.bam_stream() {
            while let Ok(true) = samx_core::raw::next_record(stream, n_targets, &mut rec) {
                raw.push(raw_filter.passes_raw(&h, &rec).map_err(|e| e.to_string()));
            }
        }
    }
    assert_eq!(decoded, raw, "decoded and raw records evaluate differently");
});
