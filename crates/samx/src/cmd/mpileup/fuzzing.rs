//! `samx mpileup` on arbitrary BAM bytes, for the fuzz crate. Layout as `depth`'s target: three
//! option bytes, then the uncompressed BAM stream (BGZF-compressed here). The BAM and a FASTA
//! made from its header go to a per-process scratch directory and the command runs on them, so
//! the whole path is covered: option parsing, the input thread, the pileup engine, BAQ, base
//! modifications and every output column. Must never panic.

use std::io;
use std::path::PathBuf;
use std::sync::OnceLock;

use samx_core::rawbam::{RawBamReader, RawRecord, cigar_rlen};

/// Tighter bounds than `depth`'s for the pileup targets: every position a read spans is a
/// pileup step for each read under it (and, in `bedcov`, again for each BED window it overlaps),
/// and `mpileup` prints insertions in full, so long reads, long CIGAR operations and long
/// references only slow the fuzzer down.
pub(crate) fn small(z: &[u8]) -> bool {
    let mut r = RawBamReader::new(io::Cursor::new(z), 0);
    let Ok((_, refs)) = r.read_header() else {
        return false;
    };
    if refs.iter().map(|r| r.len.max(0)).sum::<i64>() > 1 << 16 {
        return false;
    }
    let mut buf = Vec::new();
    while let Ok(true) = r.read_record(&mut buf) {
        let cigar = RawRecord(&buf).cigar().unwrap_or(&[]);
        // Long insertions are printed in full at every position (mpileup's insertion column).
        let long_op = cigar
            .as_chunks::<4>()
            .0
            .iter()
            .any(|c| u32::from_le_bytes(*c) >> 4 > 2048);
        if long_op || cigar_rlen(cigar) > 2048 {
            return false;
        }
    }
    true
}

/// A scratch directory for this process (under `TMPDIR`).
pub(crate) fn scratch() -> Option<&'static PathBuf> {
    static DIR: OnceLock<Option<PathBuf>> = OnceLock::new();
    DIR.get_or_init(|| {
        let d = std::env::temp_dir().join(format!("samx-fuzz-{}", std::process::id()));
        std::fs::create_dir_all(&d).ok().map(|_| d)
    })
    .as_ref()
}

/// A FASTA with one sequence per reference of the BAM header (bases from `seed`, some `N` and
/// lower case).
pub(crate) fn fasta(z: &[u8], seed: u8) -> Option<Vec<u8>> {
    let mut r = RawBamReader::new(io::Cursor::new(z), 0);
    let (_, refs) = r.read_header().ok()?;
    let mut fa = Vec::new();
    let mut x = u32::from(seed) | 1;
    for rf in &refs {
        fa.push(b'>');
        fa.extend_from_slice(&rf.name);
        fa.push(b'\n');
        for i in 0..rf.len.max(0) {
            x ^= x << 13;
            x ^= x >> 17;
            x ^= x << 5;
            fa.push(b"ACGTACGTACGTacgN"[(x & 15) as usize]);
            if i % 60 == 59 {
                fa.push(b'\n');
            }
        }
        fa.push(b'\n');
    }
    Some(fa)
}

pub fn fuzz_mpileup(data: &[u8]) {
    let Some(([o0, o1, o2], z)) = crate::cmd::depth::fuzzing::prepare(data) else {
        return;
    };
    if !small(&z) {
        return;
    }
    let Some(dir) = scratch() else {
        return;
    };
    let bam = dir.join("in.bam");
    let fa = dir.join("ref.fa");
    let _ = std::fs::remove_file(dir.join("ref.fa.fai"));
    if std::fs::write(&bam, &z).is_err() {
        return;
    }
    let Some(seq) = fasta(&z, o2) else {
        return;
    };
    if std::fs::write(&fa, seq).is_err() {
        return;
    }
    let bit = |o: u8, b: u8| o & b != 0;
    let p = |x: &PathBuf| x.to_string_lossy().into_owned();
    let mut a: Vec<String> = vec!["-o".into(), "/dev/null".into()];
    let mut push = |s: &[&str]| a.extend(s.iter().map(|x| x.to_string()));
    if bit(o0, 1) {
        push(&["-f", &p(&fa)]);
    }
    if bit(o0, 2) {
        push(&["-B"]);
    }
    if bit(o0, 4) {
        push(&["-E"]);
    }
    if bit(o0, 8) {
        push(&["-C", "50"]);
    }
    if bit(o0, 4) && bit(o0, 8) {
        push(&["-6"]);
    }
    if bit(o0, 16) {
        push(&["-A"]);
    }
    if bit(o0, 32) {
        push(&["-x"]);
    }
    for _ in 0..(o0 >> 6) {
        push(&["-a"]);
    }
    if bit(o1, 1) {
        push(&["-s"]);
    }
    if bit(o1, 2) {
        push(&["-O"]);
    }
    if bit(o1, 1) && bit(o1, 2) {
        push(&["--output-BP-5"]);
    }
    if bit(o1, 4) {
        push(&["--output-QNAME"]);
    }
    if bit(o1, 8) {
        push(&[
            "--output-extra",
            "FLAG,POS,MAPQ,RNEXT,PNEXT,RLEN,ENDPOS,CIGAR,RG,NM,MD,XA",
        ]);
    }
    if bit(o1, 16) {
        push(&["-M"]);
    }
    if bit(o1, 32) {
        push(&["--no-output-ins"]);
    }
    if bit(o1, 64) {
        push(&["--no-output-del"]);
    }
    if bit(o1, 128) {
        push(&["--no-output-ends", "--reverse-del"]);
    }
    let q = (o2 & 0x1f).to_string();
    push(&["-Q", &q]);
    if bit(o2, 0x20) {
        push(&["-q", "20", "--rf", "0x2", "--ff", "0x400"]);
    }
    if bit(o2, 0x40) {
        push(&["-d", "3"]);
    }
    a.push(p(&bam));
    if bit(o2, 0x80) {
        a.push(p(&bam));
    }
    // No decode threads: detached BGZF workers read as leaks to LeakSanitizer.
    let _ = super::run_threads(&a, 0);
}
