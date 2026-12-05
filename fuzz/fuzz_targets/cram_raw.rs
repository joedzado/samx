//! CRAM records as raw BAM records (the path `samx view` takes for CRAM input): for any bytes,
//! the records encoded straight from the CRAM fields (`for_each_raw_cram`) must equal the decoded
//! records (`RecordBuf` with the htslib fix-ups) written as BAM and read back raw, up to the first
//! record either path rejects. Minimal decoding (`view -c`) must never panic or hang either.
#![no_main]

use std::io::Write;
use std::sync::{Arc, Mutex};

use libfuzzer_sys::fuzz_target;
use samx_core::io::{AlignmentReader, AlignmentWriter, OutFormat, ReaderOptions, WriterOptions};

const MAX_RECORDS: usize = 10_000;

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

fn reader(bytes: Vec<u8>, minimal: bool) -> Option<AlignmentReader> {
    let input: Box<dyn std::io::BufRead> = Box::new(std::io::Cursor::new(bytes));
    let opts = ReaderOptions {
        minimal,
        ..Default::default()
    };
    AlignmentReader::from_reader(input, &opts).ok()
}

fuzz_target!(|data: &[u8]| {
    if !data.starts_with(b"CRAM") {
        return;
    }

    // Raw path.
    let mut raw = Vec::new();
    if let Some(mut r) = reader(data.to_vec(), false)
        && let Ok(h) = r.read_header()
    {
        let _ = r.for_each_raw_cram(h.parsed(), |rec| {
            raw.push(rec.to_vec());
            Ok(raw.len() < MAX_RECORDS)
        });
    }

    // Decoded path, written as BAM, read back raw (as htslib holds the records).
    let bam = Shared::default();
    let mut decoded = Vec::new();
    if let Some(mut r) = reader(data.to_vec(), false)
        && let Ok(h) = r.read_header()
        && let Ok(mut w) = AlignmentWriter::new(
            Box::new(bam.clone()),
            WriterOptions {
                format: OutFormat::Bam,
                ..Default::default()
            },
        )
        && w.write_header(&h).is_ok()
    {
        let parsed = h.parsed().clone();
        let mut n = 0;
        let _ = r.for_each_record(&parsed, |rec| {
            w.write_record(&h, rec)?;
            n += 1;
            Ok(n < MAX_RECORDS)
        });
        if w.finish().is_ok()
            && let Some(mut r) = reader(bam.0.lock().expect("unpoisoned").clone(), false)
            && let Ok(h) = r.read_header()
        {
            let n_targets = h.parsed().reference_sequences().len() as i32;
            if let Some(stream) = r.bam_stream() {
                let mut rec = Vec::new();
                while let Ok(true) = samx_core::raw::next_record(stream, n_targets, &mut rec) {
                    decoded.push(rec.clone());
                }
            }
        }
    }
    let n = raw.len().min(decoded.len());
    for i in 0..n {
        assert_eq!(raw[i], decoded[i], "record {i}: raw and decoded CRAM records differ");
    }

    // Minimal decoding through the raw path.
    if let Some(mut r) = reader(data.to_vec(), true)
        && let Ok(h) = r.read_header()
    {
        let mut n = 0;
        let _ = r.for_each_raw_cram(h.parsed(), |rec| {
            let _ = samx_core::raw::endpos(rec);
            n += 1;
            Ok(n < MAX_RECORDS)
        });
    }
});
