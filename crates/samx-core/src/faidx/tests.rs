use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use super::bgzf::{BLOCK_SIZE, Writer, compress_block, gzi_bytes, parse_gzi};
use super::index::{Format, POS_MAX};
use super::{Faidx, build3, parse_region};

static N: AtomicU32 = AtomicU32::new(0);

struct Tmp(PathBuf);

impl Tmp {
    fn new(tag: &str) -> Self {
        let d = std::env::temp_dir().join(format!(
            "samx-faidx-{}-{}-{tag}",
            std::process::id(),
            N.fetch_add(1, Ordering::Relaxed)
        ));
        std::fs::create_dir_all(&d).unwrap();
        Tmp(d)
    }

    fn path(&self, n: &str) -> String {
        self.0.join(n).to_str().unwrap().to_string()
    }
}

impl Drop for Tmp {
    fn drop(&mut self) {
        std::fs::remove_dir_all(&self.0).ok();
    }
}

fn names(n: &[u8]) -> Option<usize> {
    match n {
        b"chr1" => Some(0),
        b"chr2" => Some(1),
        b"a:b" => Some(2),
        b"a" => Some(3),
        _ => None,
    }
}

#[test]
fn region_parsing_matches_htslib() {
    let p = |s: &str| parse_region(s.as_bytes(), &names);
    assert_eq!(p("chr1"), Some((0, 0, POS_MAX)));
    assert_eq!(p("chr1:5-10"), Some((0, 4, 10)));
    assert_eq!(p("chr1:5"), Some((0, 4, POS_MAX)));
    assert_eq!(p("chr1:5-"), Some((0, 4, POS_MAX)));
    assert_eq!(p("chr1:-7"), Some((0, 0, 7)));
    assert_eq!(p("chr1:1,000-2,000"), Some((0, 999, 2000)));
    assert_eq!(p("chr1:0-5"), Some((0, -1, 5)));
    assert_eq!(p("chr1:5-3"), None);
    assert_eq!(p("chr1:x"), None);
    assert_eq!(p("nope"), None);
    assert_eq!(p("{chr1}:2-3"), Some((0, 1, 3)));
    assert_eq!(p("{chr1}"), Some((0, 0, POS_MAX)));
    assert_eq!(p("{chr1"), None);
    // The whole string is a name, but so is its prefix: ambiguous.
    assert_eq!(p("a:b"), None);
    assert_eq!(p("{a:b}:1-2"), Some((2, 0, 2)));
    assert_eq!(p(""), None);
    assert_eq!(p(":"), None);
    assert_eq!(p("chr1:"), Some((0, 0, POS_MAX)));
}

fn write(path: &str, data: &[u8]) {
    std::fs::write(path, data).unwrap();
}

#[test]
fn crlf_fasta_offsets_and_fetch() {
    let t = Tmp::new("crlf");
    let fa = t.path("x.fa");
    write(&fa, b">s desc\r\nACGTAC\r\nGTACGT\r\nAC\r\n>t\r\nGG\r\n");
    build3(&fa, None, None).unwrap();
    let fai = std::fs::read_to_string(t.path("x.fa.fai")).unwrap();
    assert_eq!(fai, "s\t14\t9\t6\t8\nt\t2\t33\t2\t4\n");
    let mut f = Faidx::load3(&fa, None, None, Format::Fasta).unwrap();
    assert_eq!(f.fetch(b"s").unwrap(), b"ACGTACGTACGTAC");
    assert_eq!(f.fetch(b"s:5-9").unwrap(), b"ACGTA");
    assert_eq!(f.fetch(b"t").unwrap(), b"GG");
    assert_eq!(f.line_length(b"s"), 6);
}

#[test]
fn fastq_fetch_seq_and_qual() {
    let t = Tmp::new("fq");
    let fq = t.path("r.fq");
    write(&fq, b"@r1 x\nACGT\n+\nIIJJ\n@r2\nGG\n+\n!!\n");
    build3(&fq, None, None).unwrap();
    let mut f = Faidx::load3(&fq, None, None, Format::Fastq).unwrap();
    assert_eq!(f.fetch(b"r1:2-3").unwrap(), b"CG");
    assert_eq!(f.fetch_qual(b"r1:2-3").unwrap(), b"IJ");
    assert_eq!(f.fetch_qual(b"r2").unwrap(), b"!!");
}

#[test]
fn bgzf_roundtrip_with_gzi_matches_plain() {
    let t = Tmp::new("bgzf");
    // Several blocks of FASTA text.
    let mut text = Vec::new();
    for s in 0..3 {
        text.extend_from_slice(format!(">seq{s}\n").as_bytes());
        for i in 0..4000 {
            let line: Vec<u8> = (0..60).map(|j| b"ACGT"[(i * 7 + j * 3 + s) % 4]).collect();
            text.extend_from_slice(&line);
            text.push(b'\n');
        }
    }
    let plain = t.path("p.fa");
    write(&plain, &text);
    for level in [0u8, 1, 5, 9] {
        let gz = t.path(&format!("g{level}.fa.gz"));
        let sink = Box::new(std::fs::File::create(&gz).unwrap());
        let mut w = Writer::bgzf(sink, level, true);
        w.write_all(&text).unwrap();
        w.flush().unwrap();
        let entries = w.gzi().unwrap().to_vec();
        w.close().unwrap();
        assert!(entries.len() > 3, "expected several blocks");
        for (i, e) in entries.iter().enumerate() {
            assert_eq!(e.uaddr, (i * BLOCK_SIZE) as u64);
        }
        // Build the index from the compressed file; the .gzi built while reading equals the one
        // recorded while writing.
        build3(&gz, None, None).unwrap();
        assert_eq!(
            std::fs::read(format!("{gz}.gzi")).unwrap(),
            gzi_bytes(&entries)
        );
        assert_eq!(std::fs::read(format!("{gz}.fai")).unwrap(), {
            build3(&plain, None, None).unwrap();
            std::fs::read(format!("{plain}.fai")).unwrap()
        });
        let mut a = Faidx::load3(&gz, None, None, Format::Fasta).unwrap();
        let mut b = Faidx::load3(&plain, None, None, Format::Fasta).unwrap();
        for region in [
            "seq0",
            "seq1:1000-2000",
            "seq2:239000-240000",
            "seq1:100000-300000",
            "seq0:1-1",
        ] {
            assert_eq!(
                a.fetch(region.as_bytes()).unwrap(),
                b.fetch(region.as_bytes()).unwrap(),
                "{region} level {level}"
            );
        }
    }
}

#[test]
fn level0_block_is_stored_deflate() {
    let b = compress_block(b"hello", 0).unwrap();
    assert_eq!(&b[..4], &[0x1f, 0x8b, 8, 4]);
    assert_eq!(b[18], 1);
    assert_eq!(&b[19..21], &5u16.to_le_bytes());
    assert_eq!(&b[23..28], b"hello");
    assert_eq!(b.len(), 18 + 5 + 5 + 8);
}

#[test]
fn gzi_parse_rejects_garbage() {
    assert!(parse_gzi(&[1, 0, 0, 0, 0, 0, 0, 0]).is_err());
    assert!(parse_gzi(&[0xff; 8]).is_err());
    assert_eq!(parse_gzi(&[0; 8]).unwrap().len(), 1);
}

/// Deterministic pseudo-random mutations of valid inputs must never panic.
#[test]
fn malformed_input_never_panics() {
    let t = Tmp::new("fuzz");
    let seeds: [&[u8]; 3] = [
        b">a b\nACGTACGT\nACGTACGT\nAC\n>c\nGG\n",
        b"@r\nACGT\n+\nIIII\n@q\nAC\n+\n!!\n",
        b">x\r\nAC\r\n\r\n>y\r\nG\r\n",
    ];
    let mut state = 0x9e3779b97f4a7c15u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    for round in 0..400 {
        let mut d = seeds[round % seeds.len()].to_vec();
        for _ in 0..(next() % 6) {
            if d.is_empty() {
                break;
            }
            let i = (next() % d.len() as u64) as usize;
            match next() % 4 {
                0 => d[i] = (next() & 0xff) as u8,
                1 => {
                    d.remove(i);
                }
                2 => d.insert(i, b"\n>@+\r "[(next() % 6) as usize]),
                _ => d.truncate(i),
            }
        }
        let p = t.path("m.fa");
        write(&p, &d);
        let _ = std::fs::remove_file(format!("{p}.fai"));
        if build3(&p, None, None).is_ok() {
            for fmt in [Format::Fasta, Format::Fastq] {
                if let Ok(mut f) = Faidx::load3(&p, None, None, fmt) {
                    for r in ["a", "r:1-2", "x:2-", "c", "q:1-1", "y:-5", "nosuch"] {
                        let _ = f.fetch(r.as_bytes());
                        let _ = f.fetch_qual(r.as_bytes());
                        let _ = f.line_length(r.as_bytes());
                    }
                }
            }
        }
    }
}

/// Garbage `.fai` and `.gzi` files must be rejected or tolerated, never panic.
#[test]
fn malformed_index_files_never_panic() {
    let t = Tmp::new("badidx");
    let fa = t.path("x.fa");
    write(&fa, b">s\nACGTACGT\nACGT\n");
    let fai = format!("{fa}.fai");
    for body in [
        &b"s\t12\t3\t8\t9\n"[..],
        b"s\t12\t3\t0\t1\n",
        b"s\t18446744073709551615\t3\t8\t9\n",
        b"s\t12\t18446744073709551615\t8\t9\n",
        b"s\t12\t3\t9223372036854775807\t9223372036854775807\n",
        b"s\t12\t3\t8\t4294967400\n",
        b"\t12\t3\t8\t9\n",
        b"s\t-1\t3\t8\t9\n",
        b"s\n",
        b"",
        b"\0\0\0\n",
    ] {
        write(&fai, body);
        if let Ok(mut f) = Faidx::load3(&fa, None, None, Format::Fasta) {
            for r in ["s", "s:1-5", "s:3-", "s:100-200", "s:0-1", ""] {
                let _ = f.fetch(r.as_bytes());
            }
        }
    }
}
