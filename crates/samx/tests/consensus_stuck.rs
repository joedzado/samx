//! KNOWN_DIFFERENCES #2: a read that samtools consensus never finishes on (a zero-length `D` or
//! `N` reached inside its position walk, or a CIGAR operation past `X` of non-zero length) makes
//! samx exit 1 with a message instead of hanging.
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

fn assert_msg(out: &Output, msg: &str) {
    let err = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(1), "stderr: {err}");
    assert!(err.contains(msg), "stderr: {err}");
}

fn assert_stuck(out: &Output, read: &str, op: char) {
    assert_msg(
        out,
        &format!(
            "samx consensus: read \"{read}\" has a zero-length {op} CIGAR operation, which \
             samtools never finishes on"
        ),
    );
}

fn assert_unhandled(out: &Output, read: &str, op: u8) {
    assert_msg(
        out,
        &format!(
            "samx consensus: read \"{read}\" has CIGAR operation {op}, which samtools never \
             finishes on (\"Unhandled cigar_op {op}\")"
        ),
    );
}

fn scratch(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("samx-consensus-{tag}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir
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
    let dir = scratch("stuck");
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

#[test]
fn unhandled_op_every_place() {
    // A `B` (op 9) of non-zero length wherever the walk meets it: samtools prints "Unhandled
    // cigar_op 9" at every later column forever. 0..9 are the only ops it steps through.
    let dir = scratch("unhandled");
    let head = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:40\n\
                r1\t0\tc1\t1\t60\t30M\t*\t0\t0\tACGTACGTACGTACGTACGTACGTACGTAC\t*\n";
    for (cigar, seq) in [
        ("5M3B5M", "ACGTACGTAC"),
        ("3B10M", "ACGTACGTAC"),
        ("10M3B", "ACGTACGTAC"),
        ("2S3B8M", "ACGTACGTAC"),
        ("5M2I3B5M", "ACGTACGTACGT"),
        ("5M2D3B5M", "ACGTACGTAC"),
    ] {
        let sam = dir.join(format!("{cigar}.sam"));
        std::fs::write(
            &sam,
            format!("{head}r2\t0\tc1\t3\t60\t{cigar}\t*\t0\t0\t{seq}\t*\n"),
        )
        .unwrap();
        for args in [
            &["-f", "fasta"][..],
            &["-a", "-f", "fastq"],
            &["-f", "pileup", "--show-ins", "yes"],
            &["-m", "simple"],
        ] {
            let mut a = vec!["consensus"];
            a.extend_from_slice(args);
            a.push(sam.to_str().unwrap());
            let out = samx(&a);
            assert!(out.stdout.len() < 1 << 20, "{cigar} {args:?}");
            assert_unhandled(&out, "r2", 9);
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn unhandled_op_region_and_block_parallel() {
    // samtools also never finishes with a region that ends before the `B`, or with `-@`.
    let dir = scratch("unhandled-bam");
    let bam = dir.join("u.bam");
    let bam_s = bam.to_str().unwrap();
    let sam = data("unhandled_op.sam");
    assert!(
        samx(&["view", "-b", "-o", bam_s, sam.to_str().unwrap()])
            .status
            .success()
    );
    assert!(samx(&["index", bam_s]).status.success());
    let region = samx(&["consensus", "-r", "c2:1-5", "-o", "/dev/null", bam_s]);
    let par = samx(&["consensus", "-@", "2", "-o", "/dev/null", bam_s]);
    let _ = std::fs::remove_dir_all(&dir);
    assert_unhandled(&region, "r2", 9);
    assert_unhandled(&par, "r2", 9);
}
