//! `samx depad` on arbitrary BAM bytes, for the fuzz crate. Layout as `mpileup`'s target: three
//! option bytes, then the uncompressed BAM stream. The BAM and a padded FASTA made from its header
//! (`*` and `-` pads) go to a per-process scratch directory, so the embedded-reference walk, the
//! FASTA path, mates on other references, header fix-up, every output format and `--write-index`
//! run. Must never panic.

use std::path::PathBuf;

use crate::cmd::consensus::fuzzing::{fasta, refs, stage};
use crate::cmd::mpileup::fuzzing::{scratch, small};

pub fn fuzz_depad(data: &[u8]) {
    let Some(([o0, o1, o2], z)) = crate::cmd::depth::fuzzing::prepare(data) else {
        return;
    };
    if !small(&z) {
        return;
    }
    let Some(refs) = refs(&z) else {
        return;
    };
    let Some((bam, fa)) = stage(&z, &fasta(&refs, o2, true)) else {
        return;
    };
    let Some(dir) = scratch() else {
        return;
    };
    let bit = |o: u8, b: u8| o & b != 0;
    let p = |x: &PathBuf| x.to_string_lossy().into_owned();
    let mut a: Vec<String> = Vec::new();
    let mut push = |s: &[&str]| a.extend(s.iter().map(|x| x.to_string()));
    if bit(o0, 1) {
        push(&["-T", &p(&fa)]);
    }
    if bit(o0, 2) {
        push(&["--no-PG"]);
    }
    let out = match o1 & 3 {
        0 => dir.join("o.bam"),
        1 => dir.join("o.sam"),
        2 => dir.join("o.sam.gz"),
        _ => dir.join("o.xyz"),
    };
    match o0 >> 2 & 3 {
        1 => push(&["-s"]),
        2 => push(&["-u"]),
        3 => push(&["-1"]),
        _ => {}
    }
    if bit(o0, 32) {
        // An index only next to a file in the scratch directory (never `/dev/null.csi`).
        if bit(o0, 16) {
            push(&["--write-index"]);
        }
        push(&["-o", &p(&out)]);
    } else {
        push(&["-o", "/dev/null"]);
    }
    a.push(p(&bam));
    let _ = super::run_threads(&a, false);
}
