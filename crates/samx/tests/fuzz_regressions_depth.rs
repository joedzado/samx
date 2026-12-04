//! Inputs that crashed or hung the `depth_records`, `coverage_records` and `sam_records` fuzz
//! targets (`fuzz/regressions/<target>/`), plus their seeds, stay here as permanent tests.

use std::path::Path;

fn each(target: &str, f: fn(&[u8])) {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fuzz");
    for dir in [format!("regressions/{target}"), format!("seeds/{target}")] {
        for entry in std::fs::read_dir(root.join(dir))
            .into_iter()
            .flatten()
            .flatten()
        {
            f(&std::fs::read(entry.path()).unwrap());
        }
    }
}

#[test]
fn depth_records() {
    each("depth_records", samx::cmd::depth::fuzzing::fuzz_depth);
}

#[test]
fn coverage_records() {
    each(
        "coverage_records",
        samx::cmd::coverage::fuzzing::fuzz_coverage,
    );
}

#[test]
fn sam_records() {
    each("sam_records", samx::cmd::depth::fuzzing::fuzz_sam_lines);
}
