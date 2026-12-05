//! `samx bedcov` on arbitrary BAM bytes, for the fuzz crate. Layout as `depth`'s target: three
//! option bytes, then the uncompressed BAM stream (BGZF-compressed here). The BAM, its index and
//! a BED of windows over the header's references go to a per-process scratch directory and the
//! command runs on them (index query, pileup engine, every option). Must never panic.

use std::io;

use samx_core::index::{BuildOptions, build};
use samx_core::rawbam::RawBamReader;

use crate::cmd::mpileup::fuzzing::{scratch, small};

pub fn fuzz_bedcov(data: &[u8]) {
    let Some(([o0, o1, o2], z)) = crate::cmd::depth::fuzzing::prepare(data) else {
        return;
    };
    if !small(&z) {
        return;
    }
    let Some(dir) = scratch() else {
        return;
    };
    let mut r = RawBamReader::new(io::Cursor::new(&z[..]), 0);
    let Ok((_, refs)) = r.read_header() else {
        return;
    };
    drop(r);
    let opts = BuildOptions {
        min_shift: if o0 & 0x80 != 0 { 14 } else { 0 },
        threads: 0,
        threads_given: false,
    };
    // Inputs whose index samtools cannot build are rejected the same way by both tools.
    let Ok(idx) = build(&z[..], opts) else {
        return;
    };
    let bam = dir.join("bc.bam");
    let bai = dir.join("bc.idx");
    let bed = dir.join("bc.bed");
    // Windows of 1..=256 bases (o2) over every reference, but no more than ~64 of them (each
    // line is an index query and a fresh pileup), a whole-reference line, an empty and a
    // reversed interval, an unknown name and a short line.
    let total: i64 = refs.iter().map(|r| r.len.max(0)).sum();
    let w = (i64::from(o2) + 1).max(total / 64 + 1);
    let mut b = Vec::new();
    for rf in &refs {
        let name = String::from_utf8_lossy(&rf.name);
        b.extend_from_slice(format!("{name}\t0\t{}\n", rf.len).as_bytes());
        let mut s = 0;
        while s < rf.len.max(0) {
            b.extend_from_slice(format!("{name}\t{s}\t{}\tw{s}\t0\t+\n", s + w).as_bytes());
            s += w;
        }
        b.extend_from_slice(format!("{name}\t5\t5\n{name}\t9\t3\n{name}\t-3\t7\n").as_bytes());
    }
    b.extend_from_slice(b"nosuch\t1\t2\nshort\t1\n");
    let p = |x: &std::path::Path| x.to_string_lossy().into_owned();
    if std::fs::write(&bam, &z).is_err()
        || std::fs::write(&bai, &idx).is_err()
        || std::fs::write(&bed, &b).is_err()
    {
        return;
    }
    let bit = |o: u8, m: u8| o & m != 0;
    let mut a: Vec<String> = Vec::new();
    let mut push = |s: &[&str]| a.extend(s.iter().map(|x| x.to_string()));
    let q = (o0 & 0x1f).to_string();
    push(&["-Q", &q]);
    if bit(o0, 0x20) {
        push(&["-j"]);
    }
    if bit(o0, 0x40) {
        push(&["-c"]);
    }
    if bit(o1, 1) {
        push(&["-H"]);
    }
    if bit(o1, 2) {
        push(&["-g", "0x400"]);
    }
    if bit(o1, 4) {
        push(&["-G", "0x10"]);
    }
    let d = (o1 >> 4 & 3).to_string();
    if bit(o1, 8) {
        push(&["-d", &d]);
    }
    if bit(o1, 0x40) {
        push(&["--max-depth", "4"]);
    }
    a.push(p(&bed));
    let two = bit(o1, 0x80);
    a.push(p(&bam));
    if two {
        a.push(p(&bam));
    }
    if bit(o0, 0x80) {
        // -X with the index files after the BAMs
        a.insert(0, "-X".into());
        a.push(p(&bai));
        if two {
            a.push(p(&bai));
        }
    } else if std::fs::write(dir.join("bc.bam.bai"), &idx).is_err() {
        return;
    }
    // No decode threads: detached BGZF workers read as leaks to LeakSanitizer.
    let _ = super::run_to(&a, &mut io::sink(), 0);
}
