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
    let format = if data.len().is_multiple_of(2) { OutFormat::Sam } else { OutFormat::Bam };
    let sink: samx_core::io::Output = Box::new(std::io::sink());
    let opts = WriterOptions { format, ..Default::default() };
    let Ok(mut w) = AlignmentWriter::new(sink, opts) else { return };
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
});

/// Minimal CRAM decoding (only the series counting needs), as `samx view -c` uses it.
fn count_minimal(data: &[u8]) {
    let input: Box<dyn std::io::BufRead> = Box::new(std::io::Cursor::new(data.to_vec()));
    let opts = ReaderOptions { minimal: true, ..Default::default() };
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
