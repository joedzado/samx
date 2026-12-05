//! The CRAM encoder (`samx-core` `cram_write`) on generated records. The input picks the
//! `--output-fmt-option`s and builds BAM records (names from a small set so pairs form, any flag,
//! positions in or out of order, CIGARs, bases, qualities, mate fields and tags) under a fixed
//! header. The encoder must never panic; encoding on worker threads must give the same bytes as
//! encoding in order; and what samx's reader decodes must have the same names and bases. (htslib's
//! decoder changes flags, positions, MAPQ and CIGARs in places, e.g. a "mapped" read without a
//! reference decodes unmapped; samtools' decoding of the saved samples checks those.)
//!
//! An input samx's CRAM reader rejects is not a failure here (htslib rejects some of what it
//! writes too); with `SAMX_CRAM_FUZZ_SAMPLES=<dir>` such inputs are saved there under `reader-*`,
//! and a sample of all inputs under `<pid>-<n>`, each as `.sam` plus `.opts` (one
//! `--output-fmt-option` argument per line), for `fuzz/cram_write_samples.sh` to check that
//! samtools decodes samx's CRAM of each sample exactly as its own.
#![no_main]

use std::io::Write;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex};

use libfuzzer_sys::fuzz_target;
use samx_core::cram_write::{CramOptions, CramWriter};
use samx_core::header::Header;
use samx_core::io::{AlignmentReader, ReaderOptions};
use samx_core::sort::{OutKind, RecordWriter};

const HEADER: &[u8] = b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:5000\n@SQ\tSN:chr2\tLN:3000\n\
@SQ\tSN:chr3\tLN:800\n@RG\tID:rg1\tSM:s\n@RG\tID:rg2\tSM:t\n";
const N_REFS: i64 = 3;
const LENS: [i64; 3] = [5000, 3000, 800];
const MAX_RECORDS: usize = 300;

#[derive(Clone, Default)]
struct Shared(Arc<Mutex<Vec<u8>>>);

impl Write for Shared {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.0.lock().expect("unpoisoned").extend_from_slice(buf);
        Ok(buf.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

struct Bytes<'a>(&'a [u8]);

impl Bytes<'_> {
    fn u8(&mut self) -> u8 {
        match self.0.split_first() {
            Some((&b, rest)) => {
                self.0 = rest;
                b
            }
            None => 0,
        }
    }
    fn u16(&mut self) -> u16 {
        u16::from(self.u8()) | (u16::from(self.u8()) << 8)
    }
    fn below(&mut self, n: u32) -> u32 {
        if n == 0 { 0 } else { u32::from(self.u16()) % n }
    }
    fn done(&self) -> bool {
        self.0.is_empty()
    }
}

/// The encoder options from one selector byte pair, as `name=value` arguments.
fn options(b: &mut Bytes) -> Vec<(String, String)> {
    let s = b.u16();
    let mut o: Vec<(&str, String)> = Vec::new();
    if s & 1 != 0 {
        o.push(("version", "3.0".into()));
    }
    let spc = [10000, 1, 2, 3, 7, 25][(s >> 1) as usize % 6];
    if spc != 10000 {
        o.push(("seqs_per_slice", spc.to_string()));
    }
    let no_ref = s & 0x10 != 0;
    if no_ref {
        o.push(("no_ref", "1".into()));
        // htslib 1.25 writes broken files for several slices per container with embed_ref=2.
        if s & 0x20 != 0 {
            o.push(("slices_per_container", "3".into()));
        }
    }
    if s & 0x40 != 0 {
        o.push(("multi_seq_per_slice", "1".into()));
    }
    if s & 0x80 != 0 {
        o.push(("lossy_names", "1".into()));
    }
    match (s >> 8) & 7 {
        1 => o.push(("archive", "1".into())),
        2 => o.push(("fast", "1".into())),
        3 => o.push(("use_arith", "1".into())),
        4 => o.push(("use_bzip2", "1".into())),
        5 => {
            o.push(("use_rans", "0".into()));
            o.push(("use_tok", "0".into()));
        }
        6 => o.push(("level", "0".into())),
        _ => {}
    }
    if s & 0x800 != 0 {
        o.push(("bases_per_slice", "400".into()));
    }
    if s & 0x1000 != 0 {
        o.push(("pos_delta", "0".into()));
    }
    o.into_iter().map(|(k, v)| (k.to_string(), v)).collect()
}

/// One BAM record body (no length prefix).
fn record(b: &mut Bytes) -> Vec<u8> {
    let name: Vec<u8> = match b.u8() % 8 {
        0 => {
            let n = 1 + b.below(40) as usize;
            (0..n)
                .map(|_| b"ABCDXYZabc0123:_#"[b.below(17) as usize])
                .collect()
        }
        k => format!("r{}", (u32::from(k) * 7 + b.below(12)) % 23).into_bytes(),
    };
    let flag = b.u16() & 0x0fff;
    let unmapped = flag & 4 != 0;
    let tid = b.below(N_REFS as u32 + 1) as i32 - 1;
    let ln = if tid >= 0 { LENS[tid as usize] } else { 1000 };
    let pos = if tid < 0 && b.u8() & 3 != 0 {
        -1
    } else {
        b.below(ln as u32 + 20) as i32 - 1
    };
    let mapq = b.u8();
    // CIGAR.
    let mut cigar: Vec<u32> = Vec::new();
    let mut qlen = 0u32;
    if !unmapped || b.u8() & 1 != 0 {
        let n = b.below(6);
        for _ in 0..n {
            let op = [0u32, 0, 0, 1, 2, 3, 4, 5, 6, 7, 8][b.below(11) as usize];
            let len = 1 + b.below(if op == 3 { 300 } else { 60 });
            if matches!(op, 0 | 1 | 4 | 7 | 8) {
                qlen += len;
            }
            cigar.push((len << 4) | op);
        }
    }
    let with_seq = b.u8() & 7 != 0;
    let l_seq = match (with_seq, cigar.is_empty()) {
        (false, _) => 0,
        (true, true) => b.below(80),
        (true, false) => qlen,
    };
    let mtid = b.below(N_REFS as u32 + 1) as i32 - 1;
    let mpos = b.below(5020) as i32 - 1;
    let tlen = (b.u16() as i16) as i32;
    let mut r = Vec::new();
    r.extend_from_slice(&tid.to_le_bytes());
    r.extend_from_slice(&pos.to_le_bytes());
    r.push((name.len() + 1) as u8);
    r.push(mapq);
    r.extend_from_slice(&0u16.to_le_bytes()); // bin: htslib recomputes
    r.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
    r.extend_from_slice(&flag.to_le_bytes());
    r.extend_from_slice(&l_seq.to_le_bytes());
    r.extend_from_slice(&mtid.to_le_bytes());
    r.extend_from_slice(&mpos.to_le_bytes());
    r.extend_from_slice(&tlen.to_le_bytes());
    r.extend_from_slice(&name);
    r.push(0);
    for c in &cigar {
        r.extend_from_slice(&c.to_le_bytes());
    }
    // Bases: mostly ACGT, some N and '='.
    let mut packed = vec![0u8; (l_seq as usize).div_ceil(2)];
    for i in 0..l_seq as usize {
        let nt = [1u8, 2, 4, 8, 1, 2, 4, 8, 15, 0][b.below(10) as usize];
        packed[i / 2] |= if i % 2 == 0 { nt << 4 } else { nt };
    }
    r.extend_from_slice(&packed);
    let no_qual = b.u8() & 7 == 0;
    for _ in 0..l_seq {
        r.push(if no_qual { 0xff } else { b.below(50) as u8 });
    }
    // Tags.
    let n_tags = b.below(4);
    for _ in 0..n_tags {
        match b.below(9) {
            0 => r.extend_from_slice(b"RGZrg1\0"),
            1 => r.extend_from_slice(b"RGZrg2\0"),
            2 => r.extend_from_slice(b"RGZnope\0"),
            3 => {
                r.extend_from_slice(b"NMC");
                r.push(b.u8() % 10);
            }
            4 => r.extend_from_slice(b"MDZ10A5\0"),
            5 => {
                r.extend_from_slice(b"XIi");
                r.extend_from_slice(&i32::from(b.u16() as i16).to_le_bytes());
            }
            6 => r.extend_from_slice(b"XZZhello\0"),
            7 => {
                r.extend_from_slice(b"XBBs");
                let n = b.below(4);
                r.extend_from_slice(&n.to_le_bytes());
                for _ in 0..n {
                    r.extend_from_slice(&(b.u16() as i16).to_le_bytes());
                }
            }
            _ => {
                r.extend_from_slice(b"TCi");
                r.extend_from_slice(&(b.below(4) as i32).to_le_bytes());
            }
        }
    }
    r
}

fn encode(
    header: &Header,
    recs: &[Vec<u8>],
    opts: &CramOptions,
    threads: usize,
) -> Option<Vec<u8>> {
    let out = Shared::default();
    let mut w = CramWriter::new(Box::new(out.clone()), "fuzz.cram", opts.clone(), threads);
    w.write_header(header).ok()?;
    for r in recs {
        w.write_record(r).ok()?;
    }
    w.finish().ok()?;
    let bytes = out.0.lock().expect("unpoisoned").clone();
    Some(bytes)
}

fn le_i32(b: &[u8], at: usize) -> i32 {
    i32::from_le_bytes([b[at], b[at + 1], b[at + 2], b[at + 3]])
}

/// Name, flag without the mate bits, ref, pos, MAPQ, CIGAR and bases ('=' aside).
fn core(r: &[u8], names: bool) -> (Vec<u8>, u16, i32, i32, u8, Vec<u32>, Vec<u8>) {
    let l_name = r[8] as usize;
    let n_cigar = u16::from_le_bytes([r[12], r[13]]) as usize;
    let full = u16::from_le_bytes([r[14], r[15]]);
    let flag = full & !(0x1 | 0x8 | 0x20);
    let l_seq = le_i32(r, 16) as usize;
    let name = if names {
        r[32..32 + l_name].to_vec()
    } else {
        Vec::new()
    };
    let c0 = 32 + l_name;
    // CRAM keeps no `=`/`X` (they decode as `M`) and merges neighbouring equal operations.
    let mut cigar: Vec<u32> = Vec::new();
    for c in r[c0..c0 + 4 * n_cigar].chunks_exact(4) {
        let c = u32::from_le_bytes([c[0], c[1], c[2], c[3]]);
        let op = match c & 15 {
            7 | 8 => 0,
            o => o,
        };
        match cigar.last_mut() {
            Some(l) if *l & 15 == op => *l += c & !15,
            _ => cigar.push((c & !15) | op),
        }
    }
    let s0 = c0 + 4 * n_cigar;
    let seq: Vec<u8> = (0..l_seq)
        .map(|i| {
            let b = r[s0 + i / 2];
            let nt = if i % 2 == 0 { b >> 4 } else { b & 15 };
            if nt == 0 { 0xff } else { nt }
        })
        .collect();
    // CRAM keeps no CIGAR or MAPQ for unmapped reads.
    if full & 4 != 0 {
        return (name, flag, le_i32(r, 0), le_i32(r, 4), 0, Vec::new(), seq);
    }
    (name, flag, le_i32(r, 0), le_i32(r, 4), r[9], cigar, seq)
}

static SEEN: AtomicU64 = AtomicU64::new(0);
static READER_ERRORS: AtomicU64 = AtomicU64::new(0);

/// Save a sample: the first 20 and every 20000th input (`reader_error` None), or one samx's reader rejected (the
/// first 50 per process).
fn save_sample(
    header: &Header,
    recs: &[Vec<u8>],
    opts: &[(String, String)],
    reader_error: Option<&str>,
) {
    let Ok(dir) = std::env::var("SAMX_CRAM_FUZZ_SAMPLES") else {
        return;
    };
    let id = match reader_error {
        None => {
            let n = SEEN.fetch_add(1, Ordering::Relaxed);
            if n >= 20 && n % 20000 != 0 {
                return;
            }
            format!("{}-{n}", std::process::id())
        }
        Some(e) => {
            let n = READER_ERRORS.fetch_add(1, Ordering::Relaxed);
            if n >= 50 {
                return;
            }
            let id = format!("reader-{}-{n}", std::process::id());
            let _ = std::fs::write(format!("{dir}/{id}.err"), e);
            id
        }
    };
    let sam = Shared::default();
    let mut w = RecordWriter::new(Box::new(sam.clone()), OutKind::Sam, -1, 0);
    if w.write_header(header).is_err() {
        return;
    }
    for r in recs {
        if w.write_record(header, r).is_err() {
            return;
        }
    }
    if w.finish().is_err() {
        return;
    }
    let _ = std::fs::write(
        format!("{dir}/{id}.sam"),
        &*sam.0.lock().expect("unpoisoned"),
    );
    let o: String = opts.iter().map(|(k, v)| format!("{k}={v}\n")).collect();
    let _ = std::fs::write(format!("{dir}/{id}.opts"), o);
}

fuzz_target!(|data: &[u8]| {
    let mut b = Bytes(data);
    let opt_args = options(&mut b);
    let sorted = b.u8() & 1 != 0;
    let mut recs = Vec::new();
    while !b.done() && recs.len() < MAX_RECORDS {
        recs.push(record(&mut b));
    }
    if sorted {
        // Coordinate order with unmapped (tid -1) last, as samtools sort.
        recs.sort_by_key(|r| {
            let t = le_i32(r, 0);
            ((if t < 0 { i64::MAX } else { i64::from(t) }), le_i32(r, 4))
        });
    }
    let Ok(header) = Header::from_text(HEADER.to_vec()) else {
        return;
    };
    let mut opts = CramOptions::new(None);
    if opts.apply(&opt_args).is_err() {
        return;
    }
    let lossy = opt_args.iter().any(|(k, _)| k == "lossy_names");
    let one = encode(&header, &recs, &opts, 0);
    let two = encode(&header, &recs, &opts, 2);
    assert!(one == two, "threaded CRAM encoding differs");
    let Some(cram) = one else {
        return;
    };
    save_sample(&header, &recs, &opt_args, None);

    // Decode with samx.
    let input: Box<dyn std::io::BufRead> = Box::new(std::io::Cursor::new(cram));
    let mut got = Vec::new();
    let decoded =
        AlignmentReader::from_reader(input, &ReaderOptions::default()).and_then(|mut r| {
            let h = r.read_header()?;
            r.for_each_raw_cram(h.parsed(), |rec| {
                got.push(rec.to_vec());
                Ok(true)
            })
        });
    if let Err(e) = decoded {
        save_sample(&header, &recs, &opt_args, Some(&e.to_string()));
        return;
    }
    assert_eq!(got.len(), recs.len(), "record count");
    for (i, (a, g)) in recs.iter().zip(&got).enumerate() {
        let (mut ca, cg) = (core(a, !lossy), core(g, !lossy));
        // '=' decodes to the reference base: compare the rest.
        for (j, x) in ca.6.iter_mut().enumerate() {
            if *x == 0xff {
                *x = cg.6.get(j).copied().unwrap_or(0xff);
            }
        }
        assert_eq!(
            (&ca.0, &ca.6),
            (&cg.0, &cg.6),
            "record {i}: name or bases decode differently"
        );
    }
});
