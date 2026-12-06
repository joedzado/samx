//! Inputs that crashed or hung the `stats_records` fuzz target (`fuzz/regressions/stats_records/`),
//! plus its seeds, stay here as permanent tests.

use std::path::Path;

#[test]
fn stats_records() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fuzz");
    let mut n = 0;
    for dir in ["regressions/stats_records", "seeds/stats_records"] {
        for entry in std::fs::read_dir(root.join(dir))
            .into_iter()
            .flatten()
            .flatten()
        {
            samx::cmd::stats::fuzzing::fuzz_stats(&std::fs::read(entry.path()).unwrap());
            n += 1;
        }
    }
    assert!(n > 0, "no stats_records seeds found");
}
