//! Inputs that crashed or stalled the calmd_records, reheader_input, reheader_m5, view_edits and
//! addreplacerg_header fuzz targets (`fuzz/regressions/<target>/`), and their seeds, run as
//! permanent tests through the same entry points as `fuzz/fuzz_targets/*.rs`.

use std::path::Path;
use std::time::{Duration, Instant};

fn each(target: &str, f: fn(&[u8])) {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fuzz");
    for dir in ["regressions", "seeds"] {
        for entry in std::fs::read_dir(root.join(dir).join(target))
            .into_iter()
            .flatten()
            .flatten()
        {
            let data = std::fs::read(entry.path()).unwrap();
            let t = Instant::now();
            f(&data);
            // The stalled inputs ran past libFuzzer's 20 s limit; a debug build gets plenty.
            assert!(
                t.elapsed() < Duration::from_secs(20),
                "{} took {:?}",
                entry.path().display(),
                t.elapsed()
            );
        }
    }
}

#[test]
fn calmd_records() {
    each("calmd_records", samx::cmd::calmd::fuzzing::fuzz_records);
}

#[test]
fn reheader_input() {
    each("reheader_input", samx::cmd::reheader::fuzzing::fuzz_input);
}

#[test]
fn reheader_m5() {
    each("reheader_m5", samx::cmd::reheader::fuzzing::fuzz_m5);
}

#[test]
fn view_edits() {
    each("view_edits", samx::cmd::view::fuzzing::fuzz_records);
}

#[test]
fn addreplacerg_header() {
    each(
        "addreplacerg_header",
        samx::cmd::addreplacerg::fuzzing::fuzz_header,
    );
}
