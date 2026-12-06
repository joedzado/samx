//! KNOWN_DIFFERENCES #2: a read that samtools consensus never finishes on (a zero-length `D` or
//! `N` reached inside its position walk) makes samx exit 1 with a message instead of hanging.
//! The suites cannot hold these cases (the reference run would not finish), so they live here.

use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};
use std::time::{Duration, Instant};

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data/small/consensus")
        .join(name)
}

/// Run samx with `args`; fail the test if it has not finished within a minute.
fn samx(args: &[&str]) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_samx"))
        .args(args)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn samx");
    let start = Instant::now();
    while child.try_wait().expect("wait").is_none() {
        if start.elapsed() > Duration::from_secs(60) {
            let _ = child.kill();
            panic!("samx {args:?} did not finish");
        }
        std::thread::sleep(Duration::from_millis(20));
    }
    child.wait_with_output().expect("output")
}

fn assert_stuck(out: &Output, read: &str, op: char) {
    let err = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(1), "stderr: {err}");
    assert!(
        err.contains(&format!(
            "samx consensus: read \"{read}\" has a zero-length {op} CIGAR operation, which \
             samtools never finishes on"
        )),
        "stderr: {err}"
    );
}

#[test]
fn zero_length_first_op() {
    let f = data("zero_len_first.sam");
    let out = samx(&["consensus", "-o", "/dev/null", f.to_str().unwrap()]);
    assert_stuck(&out, "r2", 'D');
}

#[test]
fn zero_length_after_clip_all_formats() {
    // The 0D between two M operations (r2 on c1) is passed over, as in samtools; r3's 0N comes
    // right after a soft clip and is the one samtools never finishes on.
    let f = data("zero_len_ops.sam");
    for fmt in ["fasta", "fastq", "pileup"] {
        let out = samx(&["consensus", "-f", fmt, "-a", f.to_str().unwrap()]);
        assert_stuck(&out, "r3", 'N');
    }
}

#[test]
fn zero_length_block_parallel() {
    // `-@` with an index runs the block algorithm on worker threads.
    let dir = std::env::temp_dir().join(format!("samx-consensus-stuck-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let bam = dir.join("z.bam");
    let bam_s = bam.to_str().unwrap();
    let sam = data("zero_len_ops.sam");
    assert!(
        samx(&["view", "-b", "-o", bam_s, sam.to_str().unwrap()])
            .status
            .success()
    );
    assert!(samx(&["index", bam_s]).status.success());
    let out = samx(&["consensus", "-@", "2", "-o", "/dev/null", bam_s]);
    let _ = std::fs::remove_dir_all(&dir);
    assert_stuck(&out, "r3", 'N');
}
