//! Any bytes → format detection, header, records (SAM / BGZF-SAM / BAM / CRAM), then write the
//! records back out as SAM and BAM. CRAM input is also decoded minimally (`view -c`). Must never
//! panic or hang.
#![no_main]

use libfuzzer_sys::fuzz_target;
use samx_core::io::{AlignmentReader, AlignmentWriter, OutFormat, ReaderOptions, WriterOptions};

fuzz_target!(|data: &[u8]| {
    let input: Box<dyn std::io::BufRead> = Box::new(std::io::Cursor::new(data.to_vec()));
    let Ok(mut reader) = AlignmentReader::from_reader(input, &ReaderOptions::default()) else {
        return;
    };
    let Ok(mut header) = reader.read_header() else {
        return;
    };
    let _ = header.add_pg("samx fuzz");
    // Alternate output formats by input length so both writers get exercised.
    let format = if data.len().is_multiple_of(2) {
        OutFormat::Sam
    } else {
        OutFormat::Bam
    };
    let sink: samx_core::io::Output = Box::new(std::io::sink());
    let opts = WriterOptions {
        format,
        ..Default::default()
    };
    let Ok(mut w) = AlignmentWriter::new(sink, opts) else {
        return;
    };
    let _ = w.write_header(&header);
    let parsed = header.parsed().clone();
    let mut n = 0;
    let _ = reader.for_each_record(&parsed, |r| {
        let _ = w.write_record(&header, r);
        n += 1;
        Ok(n < 10_000)
    });
    let _ = w.finish();
    if data.starts_with(b"CRAM") {
        count_minimal(data);
    }
    raw_records(data);
});

/// BAM input through the raw record path (`samx view` without record edits): `bam_read1`, the
/// in-memory view htslib holds, and SAM text.
fn raw_records(data: &[u8]) {
    let input: Box<dyn std::io::BufRead> = Box::new(std::io::Cursor::new(data.to_vec()));
    let Ok(mut reader) = AlignmentReader::from_reader(input, &ReaderOptions::default()) else {
        return;
    };
    let Ok(header) = reader.read_header() else {
        return;
    };
    let names = samx_core::raw::ref_names(&header);
    let n_targets = names.len() as i32;
    let Some(stream) = reader.bam_stream() else {
        return;
    };
    let mut rec = Vec::new();
    let mut line = Vec::new();
    for _ in 0..10_000 {
        let Ok(true) = samx_core::raw::next_record(stream, n_targets, &mut rec) else {
            return;
        };
        let _ = samx_core::raw::mem_view(&rec);
        let _ = samx_core::raw::endpos(&rec);
        line.clear();
        let _ = samx_core::raw::sam::format_record(&names, &rec, &mut line);
    }
}

/// Minimal CRAM decoding (only the series counting needs), as `samx view -c` uses it.
fn count_minimal(data: &[u8]) {
    let input: Box<dyn std::io::BufRead> = Box::new(std::io::Cursor::new(data.to_vec()));
    let opts = ReaderOptions {
        minimal: true,
        ..Default::default()
    };
    let Ok(mut reader) = AlignmentReader::from_reader(input, &opts) else {
        return;
    };
    let Ok(header) = reader.read_header() else {
        return;
    };
    let parsed = header.parsed().clone();
    let mut n = 0;
    let _ = reader.for_each_record(&parsed, |_| {
        n += 1;
        Ok(n < 10_000)
    });
}
