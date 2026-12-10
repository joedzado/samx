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

/// CRAM's own codecs on one block each (`[method, size lo, size hi, data...]`), as the
/// `cram_codecs` fuzz target runs them; none may panic.
#[test]
fn cram_codecs_regressions() {
    let all = inputs("cram_codecs");
    assert!(!all.is_empty());
    for data in all {
        if let [method, lo, hi, src @ ..] = &data[..] {
            let size = usize::from(u16::from_le_bytes([*lo, *hi]));
            let _ = noodles::cram::codecs::samx::decode(*method, src, size);
        }
    }
}

/// The raw CRAM path (`for_each_raw_cram`, full and minimal decoding) and the decoded path, as
/// the `cram_raw` fuzz target runs them; none may panic.
/// Every `.cram` under `tests/data/small`.
fn small_crams() -> Vec<Vec<u8>> {
    fn walk(dir: &Path, out: &mut Vec<Vec<u8>>) {
        let Ok(entries) = std::fs::read_dir(dir) else {
            return;
        };
        for e in entries.flatten() {
            let path = e.path();
            if path.is_dir() {
                walk(&path, out);
            } else if path.extension().is_some_and(|x| x == "cram") {
                out.push(std::fs::read(&path).unwrap());
            }
        }
    }
    let mut v = Vec::new();
    walk(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/small"),
        &mut v,
    );
    v
}

#[test]
fn cram_raw_regressions() {
    let all = inputs("cram_raw");
    assert!(!all.is_empty());
    let small = small_crams();
    assert!(small.len() > 5);
    for data in all.into_iter().chain(small) {
        for minimal in [false, true] {
            let run = |threads| {
                let input: Box<dyn std::io::BufRead> = Box::new(std::io::Cursor::new(data.clone()));
                let opts = ReaderOptions {
                    minimal,
                    threads,
                    ..Default::default()
                };
                let mut recs = Vec::new();
                let mut err = None;
                if let Ok(mut r) = AlignmentReader::from_reader(input, &opts)
                    && let Ok(h) = r.read_header()
                {
                    let result = r.for_each_raw_cram(h.parsed(), |rec| {
                        let _ = samx_core::raw::endpos(rec);
                        recs.push(rec.to_vec());
                        Ok(true)
                    });
                    err = result.err().map(|e| e.to_string());
                }
                (recs, err)
            };
            assert!(run(0) == run(2), "threaded CRAM decoding differs");
        }
        read_alignment(&data);
    }
}

/// The `stats` fuzz target body: first byte picks an index file, or an alignment stream.
fn stats(data: &[u8]) {
    use samx_core::index::bgzf_compress;
    use samx_core::stats::{StatReader, load_index_bytes};

    let Some((&mode, rest)) = data.split_first() else {
        return;
    };
    if mode & 1 == 1 {
        if let Some(stats) = load_index_bytes(rest) {
            let _ = (stats.get(0), stats.get(1), stats.n_no_coor());
        }
        return;
    }
    let bytes = if mode & 2 == 2 {
        match bgzf_compress(rest) {
            Ok(z) => z,
            Err(_) => return,
        }
    } else {
        rest.to_vec()
    };
    let input: Box<dyn std::io::BufRead + Send> = Box::new(std::io::Cursor::new(bytes));
    let Ok(mut reader) = StatReader::from_input(input, usize::from(mode & 4 == 4), true) else {
        return;
    };
    let _ = reader.targets().len();
    let mut n = 0;
    let _ = reader.for_each(|_| {
        n += 1;
        n < 10_000
    });
}

#[test]
fn stats_regressions() {
    let all = inputs("stats");
    assert!(!all.is_empty());
    for data in all {
        stats(&data);
    }
}

#[test]
fn sam_fast_regressions() {
    let all = inputs("sam_fast");
    assert!(!all.is_empty());
    for data in all {
        samx_core::samfast::fuzz(&data);
    }
}
