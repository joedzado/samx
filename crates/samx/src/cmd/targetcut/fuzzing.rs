//! Entry point for the `targetcut_records` fuzz target (not a public API). Layout as `depth`'s
//! target: three option bytes, then the uncompressed BAM stream. The BAM and a FASTA over its
//! references go to a per-process scratch directory and `targetcut` runs on them with the
//! options the bytes pick (-Q, -i, -0, -1, -2 and -f, which turns BAQ on), through the pileup
//! engine, the error model and the HMM. Must never panic.

use std::io;

use crate::cmd::mpileup::fuzzing::{fasta, scratch, small};

pub fn fuzz_records(data: &[u8]) {
    let Some(([o0, o1, o2], z)) = crate::cmd::depth::fuzzing::prepare(data) else {
        return;
    };
    if !small(&z) {
        return;
    }
    let Some(dir) = scratch() else {
        return;
    };
    let bam = dir.join("tc.bam");
    let fa = dir.join("tc.fa");
    let _ = std::fs::remove_file(dir.join("tc.fa.fai"));
    if std::fs::write(&bam, &z).is_err() {
        return;
    }
    let Some(seq) = fasta(&z, o2) else {
        return;
    };
    if std::fs::write(&fa, seq).is_err() {
        return;
    }
    let bit = |o: u8, m: u8| o & m != 0;
    let p = |x: &std::path::Path| x.to_string_lossy().into_owned();
    let mut a: Vec<String> = Vec::new();
    let mut push = |s: &[&str]| a.extend(s.iter().map(|x| x.to_string()));
    push(&["-Q", &(u32::from(o0 & 0x0f) * 4).to_string()]);
    if bit(o0, 0x10) {
        push(&["-f", &p(&fa)]);
    }
    if bit(o0, 0x20) {
        push(&["-i", &(i32::from(o1) * 200).to_string()]);
    }
    if bit(o0, 0x40) {
        push(&["-0", &(i32::from(o1 & 0x0f) - 8).to_string()]);
    }
    if bit(o0, 0x80) {
        push(&["-1", &(i32::from(o1 >> 4) - 8).to_string()]);
    }
    if bit(o2, 0x80) {
        push(&["-2", &(i32::from(o2 & 0x1f) - 8).to_string()]);
    }
    a.push(p(&bam));
    // No extra threads: detached workers read as leaks to LeakSanitizer.
    let _ = super::run_to(&a, &mut io::sink(), 0);
}
