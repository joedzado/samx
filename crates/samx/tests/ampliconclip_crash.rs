//! KNOWN_DIFFERENCES #2: inputs on which `samtools ampliconclip` segfaults (exit 139); samx prints a
//! message and exits 1. The suites cannot hold these cases (they compare against samtools' exit
//! status), so they live here.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn edge(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data/small/amplicon/edge")
        .join(name)
}

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_samx"))
        .arg("ampliconclip")
        .args(args)
        .output()
        .expect("run samx")
}

fn s(p: &Path) -> &str {
    p.to_str().expect("utf-8 path")
}

/// Hard clipping more bases than a read has (here SEQ `*`): samtools writes past the record.
#[test]
fn hard_clip_past_the_bases() {
    let (bed, sam) = (edge("edge.bed"), edge("noseq.sam"));
    let out = run(&["--hard-clip", "-O", "sam", "-b", s(&bed), s(&sam)]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(1), "{err}");
    assert!(
        err.contains(
            "samx ampliconclip: read \"q0001\" has fewer bases than its CIGAR clips, which \
             samtools crashes on"
        ),
        "{err}"
    );
    // Soft clipping the same reads works in both (suite case noseq-soft).
    let out = run(&["-O", "sam", "-b", s(&bed), s(&sam)]);
    assert!(out.status.success());
}

/// `-f` / `--primer-counts` to a file that cannot be created: samtools warns, then writes to the
/// NULL `FILE *`.
#[test]
fn report_file_cannot_be_created() {
    let (bed, sam) = (edge("edge.bed"), edge("edge.sam"));
    let missing = Path::new(env!("CARGO_TARGET_TMPDIR")).join("no/such/dir/report.txt");
    for (opt, what) in [("-f", "stats"), ("--primer-counts", "count summary")] {
        let out = run(&[opt, s(&missing), "-O", "sam", "-b", s(&bed), s(&sam)]);
        let err = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(1), "{opt}: {err}");
        assert!(
            err.contains(&format!(
                "[ampliconclip] warning: cannot write {what} to {}.",
                missing.display()
            )),
            "{opt}: {err}"
        );
        assert!(err.contains("which samtools crashes on"), "{opt}: {err}");
        // The clipped reads were all written before the report.
        assert!(!out.stdout.is_empty(), "{opt}");
    }
}
