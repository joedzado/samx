//! `samx consensus` on arbitrary BAM bytes, for the fuzz crate. Layout as `mpileup`'s target:
//! three option bytes, then the uncompressed BAM stream. The BAM, a FASTA made from its header and
//! (when the input sorts) an index go to a per-process scratch directory, so option parsing, the
//! serial (with and without consensus workers) and the block-parallel (`-@`) paths, every mode
//! and every output format run. Must never
//! panic. Reads samtools never finishes on (a zero-length `D` or `N` inside the position walk,
//! a CIGAR operation past `X` of non-zero length) are samx's error exit, so nothing is skipped.

use std::io;
use std::path::{Path, PathBuf};

use samx_core::rawbam::RawBamReader;

use crate::cmd::mpileup::fuzzing::{scratch, small};

/// The references of a BGZF BAM (`name`, `len`), or `None` when the header does not parse.
pub(crate) fn refs(z: &[u8]) -> Option<Vec<(Vec<u8>, i64)>> {
    let mut r = RawBamReader::new(io::Cursor::new(z), 0);
    let (_, refs) = r.read_header().ok()?;
    Some(refs.into_iter().map(|r| (r.name, r.len)).collect())
}

/// A FASTA with one sequence per reference (bases from `seed`; some `N`, lower case and, with
/// `pads`, `*` pads), its length the header's.
pub(crate) fn fasta(refs: &[(Vec<u8>, i64)], seed: u8, pads: bool) -> Vec<u8> {
    let mut fa = Vec::new();
    let mut x = u32::from(seed) | 1;
    let alphabet: &[u8; 16] = if pads {
        b"ACGT*ACGT*acgN-T"
    } else {
        b"ACGTACGTACGTacgN"
    };
    for (name, len) in refs {
        fa.push(b'>');
        fa.extend_from_slice(name);
        fa.push(b'\n');
        for i in 0..(*len).max(0) {
            x ^= x << 13;
            x ^= x >> 17;
            x ^= x << 5;
            fa.push(alphabet[(x & 15) as usize]);
            if i % 60 == 59 {
                fa.push(b'\n');
            }
        }
        fa.push(b'\n');
    }
    fa
}

/// Write the BAM and FASTA into the scratch directory (a stale `.fai` and index removed).
pub(crate) fn stage(z: &[u8], fa: &[u8]) -> Option<(PathBuf, PathBuf)> {
    let dir = scratch()?;
    let bam = dir.join("in.bam");
    let fasta = dir.join("ref.fa");
    for f in ["ref.fa.fai", "in.bam.bai", "in.bam.csi"] {
        let _ = std::fs::remove_file(dir.join(f));
    }
    std::fs::write(&bam, z).ok()?;
    std::fs::write(&fasta, fa).ok()?;
    Some((bam, fasta))
}

/// `samx index` on one thread (fails quietly on unsorted input).
pub(crate) fn index(bam: &Path) {
    let a = [
        "-@".to_string(),
        "0".into(),
        bam.to_string_lossy().into_owned(),
    ];
    let _ = crate::cmd::index::run(&a);
}

pub fn fuzz_consensus(data: &[u8]) {
    let Some(([o0, o1, o2], z)) = crate::cmd::depth::fuzzing::prepare(data) else {
        return;
    };
    if !small(&z) {
        return;
    }
    let Some(refs) = refs(&z) else {
        return;
    };
    let Some((bam, fa)) = stage(&z, &fasta(&refs, o2, false)) else {
        return;
    };
    let bit = |o: u8, b: u8| o & b != 0;
    let p = |x: &PathBuf| x.to_string_lossy().into_owned();
    let mut a: Vec<String> = vec!["-o".into(), "/dev/null".into()];
    let mut push = |s: &[&str]| a.extend(s.iter().map(|x| x.to_string()));
    if bit(o0, 1) {
        push(&["-T", &p(&fa)]);
    }
    for _ in 0..(o0 >> 1 & 3) {
        push(&["-a"]);
    }
    if bit(o0, 8) {
        push(&["--show-ins", "no"]);
    }
    if bit(o0, 16) {
        push(&["--show-del", "yes"]);
    }
    if bit(o0, 32) {
        push(&["-A"]);
    }
    if bit(o0, 64) {
        push(&["--mark-ins"]);
    }
    if bit(o0, 128) {
        push(&["-5"]);
    }
    push(&[
        "-f",
        ["fasta", "fastq", "pileup", "fasta"][usize::from(o1 & 3)],
    ]);
    if o1 & 3 == 3 {
        push(&["-l", "7"]);
    }
    match o1 >> 2 & 7 {
        1 => push(&["-m", "simple"]),
        2 => push(&["-X", "hifi"]),
        3 => push(&["-X", "hiseq"]),
        4 => push(&["-X", "r10.4_sup"]),
        5 => push(&["-X", "ultima"]),
        6 => push(&["-m", "simple", "-c", "0.6", "-H", "0.3", "--min-depth", "2"]),
        _ => {}
    }
    if bit(o1, 32) {
        push(&[
            "--rf", "0x2", "--ff", "0x400", "--min-MQ", "10", "--min-BQ", "10",
        ]);
    }
    if bit(o1, 64) {
        push(&["--het-only", "--P-het", "1e-2", "--P-indel", "1e-3"]);
    }
    if bit(o1, 128) {
        push(&[
            "--no-use-MQ",
            "--no-adj-qual",
            "--NM-halo",
            "5",
            "--SC-cost",
            "20",
        ]);
    }
    if bit(o2, 1) {
        index(&bam);
        if let Some((name, len)) = refs.first() {
            let r = format!(
                "{}:{}-{}",
                String::from_utf8_lossy(name),
                1 + len / 4,
                len / 2 + 1
            );
            push(&["-r", &r]);
        }
    }
    if bit(o2, 2) {
        index(&bam);
        push(&["-@", "2", "-Z", "37"]);
    }
    if bit(o2, 4) {
        push(&["-C", "5", "-d", "1"]);
    }
    a.push(p(&bam));
    // No decode threads: detached BGZF workers read as leaks to LeakSanitizer. Consensus
    // workers are scoped threads.
    let workers = if bit(o2, 8) { 2 } else { 0 };
    let _ = super::run_threads(&a, 0, workers);
}
