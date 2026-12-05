//! Every input that ever crashed a fuzz target stays here as a permanent test
//! (`fuzz/regressions/<target>/`). The bodies mirror `fuzz/fuzz_targets/*.rs`.

use std::path::Path;

use samx_core::header::Header;
use samx_core::io::{AlignmentReader, AlignmentWriter, OutFormat, ReaderOptions, WriterOptions};

fn inputs(target: &str) -> Vec<Vec<u8>> {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../fuzz/regressions")
        .join(target);
    let mut v: Vec<_> = std::fs::read_dir(dir)
        .map(|d| {
            d.filter_map(|e| e.ok())
                .map(|e| std::fs::read(e.path()).unwrap())
                .collect()
        })
        .unwrap_or_default();
    v.sort();
    v
}

fn read_alignment(data: &[u8]) {
    let input: Box<dyn std::io::BufRead> = Box::new(std::io::Cursor::new(data.to_vec()));
    let Ok(mut reader) = AlignmentReader::from_reader(input, &ReaderOptions::default()) else {
        return;
    };
    let Ok(mut header) = reader.read_header() else {
        return;
    };
    let _ = header.add_pg("samx fuzz");
    // Alternate output formats by input length, as the fuzz target does.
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
    let _ = reader.for_each_record(&parsed, |r| {
        let _ = w.write_record(&header, r);
        Ok(true)
    });
    let _ = w.finish();
}

#[test]
fn read_alignment_regressions() {
    let all = inputs("read_alignment");
    assert!(!all.is_empty());
    for data in all {
        read_alignment(&data);
    }
}

#[test]
fn parse_region_regressions() {
    let header = Header::from_text(
        b"@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr1:1-2\tLN:5\n@SQ\tSN:{x}\tLN:5\n".to_vec(),
    )
    .unwrap();
    for data in inputs("parse_region") {
        if let Ok(s) = std::str::from_utf8(&data) {
            let _ = samx_core::region::parse(s, &header);
        }
    }
}

#[test]
fn sort_records_regressions() {
    let all = inputs("sort_records");
    assert!(!all.is_empty());
    for data in all {
        samx_core::sort::fuzzing::fuzz_records(&data);
    }
}

/// The raw CRAM path (`for_each_raw_cram`, full and minimal decoding) and the decoded path, as
/// the `cram_raw` fuzz target runs them; none may panic.
#[test]
fn cram_raw_regressions() {
    let all = inputs("cram_raw");
    assert!(!all.is_empty());
    for data in all {
        for minimal in [false, true] {
            let input: Box<dyn std::io::BufRead> = Box::new(std::io::Cursor::new(data.clone()));
            let opts = ReaderOptions {
                minimal,
                ..Default::default()
            };
            if let Ok(mut r) = AlignmentReader::from_reader(input, &opts)
                && let Ok(h) = r.read_header()
            {
                let _ = r.for_each_raw_cram(h.parsed(), |rec| {
                    let _ = samx_core::raw::endpos(rec);
                    Ok(true)
                });
            }
        }
        read_alignment(&data);
    }
}
