//! Entry points for the `phase_records` and `phase_sites` fuzz targets (not a public API).
//!
//! `phase_records`: three option bytes, then the uncompressed BAM stream (as `depth`'s target).
//! The BAM and a site list over its references go to a per-process scratch directory and
//! `phase` runs on them with the options the bytes pick (-k, -q, -Q, -D, -F, -A, -e, -l, and
//! -b in BAM, SAM or CRAM), through the pileup engine, the variant calls, the phasing and the
//! -b writers. `phase_sites`: the bytes are a site list (`-l`), read against a fixed header with
//! alternative names. Must never panic.

use std::fmt::Write as _;
use std::io;

use samx_core::header::Header;
use samx_core::rawbam::RawBamReader;

use crate::cmd::mpileup::fuzzing::{scratch, small};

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
    let mut r = RawBamReader::new(io::Cursor::new(&z[..]), 0);
    let Ok((_, refs)) = r.read_header() else {
        return;
    };
    drop(r);
    let bam = dir.join("ph.bam");
    let sites = dir.join("ph.sites");
    // A site every o2+1 bases (at most ~256 per reference), plus an unknown name and a short line.
    let mut s = String::new();
    let step = i64::from(o2) + 1;
    for rf in &refs {
        let name = String::from_utf8_lossy(&rf.name);
        let mut p = 1;
        while p <= rf.len.max(0) && p <= 256 * step {
            let _ = writeln!(s, "{name}\t{p}");
            p += step;
        }
    }
    s.push_str("nosuch\t5\nshort\n");
    if std::fs::write(&bam, &z).is_err() || std::fs::write(&sites, s).is_err() {
        return;
    }
    let bit = |o: u8, m: u8| o & m != 0;
    let p = |x: &std::path::Path| x.to_string_lossy().into_owned();
    let mut a: Vec<String> = Vec::new();
    let mut push = |s: &[&str]| a.extend(s.iter().map(|x| x.to_string()));
    // -k 1..=30 (the range samtools handles), the default 13 when the bits are 0.
    let k = match o0 & 0x1f {
        0 => 13,
        n => u32::from(n).min(30),
    };
    push(&["-k", &k.to_string()]);
    push(&["-q", &(u32::from(o1 & 0x0f) * 5).to_string()]);
    push(&["-Q", &(u32::from(o1 >> 4) * 4).to_string()]);
    if bit(o0, 0x20) {
        push(&["-D", &(u32::from(o2 & 0x0f) * 3).to_string()]);
    }
    if bit(o0, 0x40) {
        push(&["-F"]);
    }
    if bit(o0, 0x80) {
        push(&["-A"]);
    }
    if bit(o2, 0x10) {
        push(&["-l", &p(&sites)]);
        if bit(o2, 0x20) {
            push(&["-e"]);
        }
    }
    if bit(o2, 0x40) {
        let pre = p(&dir.join("ph.out"));
        push(&["-b", &pre]);
        match o2 >> 7 | (o1 & 1) << 1 {
            1 => push(&["--output-fmt", "sam"]),
            2 => push(&["--output-fmt", "cram"]),
            _ => {}
        }
    }
    a.push(p(&bam));
    // No extra threads: detached workers read as leaks to LeakSanitizer.
    let _ = super::run_to(&a, &mut io::sink(), 0);
}

const SITES_HEADER: &str = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\tAN:1,one\n@SQ\tSN:chr2\tLN:500\n\
@SQ\tSN:x y\tLN:10\tAN:alt\n";

pub fn fuzz_sites(data: &[u8]) {
    let Some(dir) = scratch() else {
        return;
    };
    let Ok(h) = Header::from_text(SITES_HEADER.as_bytes().to_vec()) else {
        return;
    };
    let f = dir.join("sites.txt");
    if std::fs::write(&f, data).is_err() {
        return;
    }
    let _ = super::loadpos(&f.to_string_lossy(), &h);
}
