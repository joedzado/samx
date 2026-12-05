//! Inputs that crashed the `view_expr` fuzz target (`fuzz/regressions/view_expr/`) stay here as
//! permanent tests. The body mirrors `fuzz/fuzz_targets/view_expr.rs`.

use std::path::Path;

use samx::cmd::view::expr::Filter;
use samx_core::io::{AlignmentReader, ReaderOptions};

const HEADER: &[u8] = b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:g1\tLB:lib\n";

fn view_expr(data: &[u8]) {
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
}

#[test]
fn view_expr_regressions_and_seeds() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fuzz");
    for dir in ["regressions/view_expr", "seeds/view_expr"] {
        for entry in std::fs::read_dir(root.join(dir))
            .into_iter()
            .flatten()
            .flatten()
        {
            view_expr(&std::fs::read(entry.path()).unwrap());
        }
    }
}

/// Inputs that crashed `fixmate_records` / `markdup_records` (bodies are the fuzz targets').
fn regressions(target: &str) -> Vec<Vec<u8>> {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../fuzz/regressions")
        .join(target);
    let mut v: Vec<_> = std::fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .map(|e| std::fs::read(e.path()).unwrap())
        .collect();
    v.sort();
    v
}

#[test]
fn fixmate_records_regressions() {
    for data in regressions("fixmate_records") {
        samx::cmd::fixmate::fuzzing::fuzz_records(&data);
    }
}

#[test]
fn markdup_records_regressions() {
    for data in regressions("markdup_records") {
        samx::cmd::markdup::fuzzing::fuzz_records(&data);
    }
}
