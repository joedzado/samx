//! Regression test for issue #14: `quickcheck` failed with exit 40 on regular BAM files whose
//! compressed header exceeded the 64 KiB peek buffer because `bgzf_check_eof` sought a cloned
//! `File` handle to EOF without restoring the shared OS file offset.

use std::fs::{self, File};
use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Stdio};

struct TempDir(PathBuf);

impl TempDir {
    fn new(tag: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("samx-{tag}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).expect("create temp dir");
        Self(dir)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn make_large_header_sam() -> Vec<u8> {
    const LETTERS: &[u8] = b"abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ";
    let mut sam = String::from("@HD\tVN:1.6\n@SQ\tSN:x\tLN:1\n");
    let mut state: u64 = 0x1234_5678_9abc_def0;
    for _ in 0..1000 {
        sam.push_str("@CO\t");
        for _ in 0..100 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            sam.push(LETTERS[(state as usize) % LETTERS.len()] as char);
        }
        sam.push('\n');
    }
    sam.into_bytes()
}

#[test]
fn large_compressed_header_bam_valid_and_missing_eof() {
    let bin = env!("CARGO_BIN_EXE_samx");
    let tmp = TempDir::new("qc-large-hdr");
    let valid = tmp.0.join("valid.bam");
    let no_eof = tmp.0.join("no_eof.bam");

    let mut child = Command::new(bin)
        .args(["view", "--no-PG", "-b", "-o", valid.to_str().unwrap(), "-"])
        .stdin(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn samx view");
    child
        .stdin
        .take()
        .unwrap()
        .write_all(&make_large_header_sam())
        .expect("write SAM");
    let view_out = child.wait_with_output().expect("wait samx view");
    assert!(
        view_out.status.success(),
        "samx view failed: {}",
        String::from_utf8_lossy(&view_out.stderr)
    );

    let bam_bytes = fs::read(&valid).expect("read valid BAM");
    assert!(
        bam_bytes.len() > 65_536,
        "expected compressed BAM > 64 KiB, got {} bytes",
        bam_bytes.len()
    );

    // 1. Regular file path.
    let out = Command::new(bin)
        .args(["quickcheck", "-v", valid.to_str().unwrap()])
        .output()
        .expect("run quickcheck on path");
    assert_eq!(
        out.status.code(),
        Some(0),
        "path failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );

    // 2. Seekable regular file redirected on stdin (`samx quickcheck - < valid.bam`).
    let fh = File::open(&valid).expect("open valid BAM");
    let out = Command::new(bin)
        .args(["quickcheck", "-v", "-"])
        .stdin(Stdio::from(fh))
        .output()
        .expect("run quickcheck on redirected stdin");
    assert_eq!(
        out.status.code(),
        Some(0),
        "redirected stdin failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );

    // 3. Non-seekable pipe on stdin.
    let mut child = Command::new(bin)
        .args(["quickcheck", "-"])
        .stdin(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn quickcheck on pipe");
    child
        .stdin
        .take()
        .unwrap()
        .write_all(&bam_bytes)
        .expect("pipe BAM");
    let out = child.wait_with_output().expect("wait quickcheck on pipe");
    assert_eq!(
        out.status.code(),
        Some(0),
        "pipe failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );

    // 4. Same BAM without the 28-byte BGZF EOF marker: only QC_NO_EOF_BLOCK (16), not 40.
    fs::write(&no_eof, &bam_bytes[..bam_bytes.len() - 28]).expect("write truncated BAM");
    let out = Command::new(bin)
        .args(["quickcheck", no_eof.to_str().unwrap()])
        .output()
        .expect("run quickcheck on missing-EOF BAM");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(16), "missing-EOF stderr: {stderr}");
    assert!(stderr.contains("missing EOF block"), "{stderr}");
}
