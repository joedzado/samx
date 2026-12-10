//! Inputs that crashed the amplicon_bed, ampliconclip_records and ampliconstats_records fuzz
//! targets (`fuzz/regressions/<target>/`), and their seeds, run as permanent tests through the same
//! entry points as `fuzz/fuzz_targets/*.rs`.

use std::path::Path;

fn each(target: &str, f: fn(&[u8])) {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fuzz");
    for dir in ["regressions", "seeds"] {
        for entry in std::fs::read_dir(root.join(dir).join(target))
            .into_iter()
            .flatten()
            .flatten()
        {
            f(&std::fs::read(entry.path()).unwrap());
        }
    }
}

#[test]
fn amplicon_bed() {
    each("amplicon_bed", samx::cmd::ampliconclip::fuzzing::fuzz_bed);
}

#[test]
fn ampliconclip_records() {
    each(
        "ampliconclip_records",
        samx::cmd::ampliconclip::fuzzing::fuzz_records,
    );
}

/// A read ending before position 0 (negative depth range) panicked here; BED coordinates near the
/// `i64` limits overflowed the coverage index and made the dump walk ~2^63 positions.
#[test]
fn ampliconstats_records() {
    each(
        "ampliconstats_records",
        samx::cmd::ampliconstats::fuzzing::fuzz_records,
    );
}
