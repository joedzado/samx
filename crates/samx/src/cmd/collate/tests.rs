use std::io;
use std::sync::{Arc, Mutex};

use super::*;
use crate::cmd::rawbam::MemRecords;

struct Shared(Arc<Mutex<Vec<u8>>>);

impl Write for Shared {
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        self.0.lock().expect("lock").extend_from_slice(b);
        Ok(b.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

const HEADER: &[u8] = b"@HD\tVN:1.6\tSO:unsorted\tGO:query\n@SQ\tSN:a\tLN:1000\n";

/// An unmapped record without sequence.
fn rec(name: &[u8], flag: u16) -> Vec<u8> {
    let mut r = Vec::new();
    r.extend_from_slice(&(-1i32).to_le_bytes());
    r.extend_from_slice(&(-1i32).to_le_bytes());
    r.push((name.len() + 1) as u8);
    r.push(0);
    r.extend_from_slice(&4680u16.to_le_bytes());
    r.extend_from_slice(&0u16.to_le_bytes());
    r.extend_from_slice(&(flag | 4).to_le_bytes());
    r.extend_from_slice(&0u32.to_le_bytes());
    r.extend_from_slice(&(-1i32).to_le_bytes());
    r.extend_from_slice(&(-1i32).to_le_bytes());
    r.extend_from_slice(&0i32.to_le_bytes());
    r.extend_from_slice(name);
    r.push(0);
    r
}

/// Pairs, singletons, secondaries and repeated names, in a scrambled order.
fn records(n: usize) -> Vec<Vec<u8>> {
    let mut v = Vec::new();
    let mut x: u32 = 7;
    for i in 0..n {
        x = x.wrapping_mul(1_103_515_245).wrapping_add(12345);
        let name = format!("r{}", (x >> 8) % (n as u32 / 2 + 1));
        let flag = match i % 7 {
            0 => 0x41,
            1 => 0x81,
            2 => 0x141,
            3 => 0x801,
            4 => 0xc1,
            5 => 0,
            _ => 0x41 | ((i as u16 & 1) << 7),
        };
        v.push(rec(name.as_bytes(), flag));
    }
    v
}

fn temp_dir(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("samx-collate-test-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).expect("temp dir");
    d
}

fn cfg(dir: &std::path::Path, fast: bool, n: u32, workers: usize, store_max: i32) -> Config {
    Config {
        input: String::new(),
        prefix: dir.join("t").to_string_lossy().into_owned(),
        out_path: "-".into(),
        is_stdout: true,
        output_file: None,
        out_kind: OutKind::Sam,
        level: 1,
        cram: None,
        n_files: n,
        fast,
        store_max,
        no_pg: true,
        reference: None,
        decode_md: true,
        filter_expr: None,
        read_threads: 1,
        write_threads: 1,
        workers,
        out_opts: Vec::new(),
    }
}

fn run(recs: &[Vec<u8>], c: &Config, budget: usize) -> (Vec<u8>, Result<(), Vec<String>>) {
    let header = Header::from_text(HEADER.to_vec()).expect("header");
    let buf = Arc::new(Mutex::new(Vec::new()));
    let mut w = open_out(Box::new(Shared(Arc::clone(&buf))), c);
    w.write_header(&header).expect("header");
    let mut input = MemRecords(recs.to_vec());
    let res = collate(&mut input, &header, &mut w, c, budget);
    w.finish().expect("finish");
    let out = buf.lock().expect("lock").clone();
    (out, res)
}

fn files_in(dir: &std::path::Path) -> Vec<String> {
    let mut v: Vec<String> = std::fs::read_dir(dir)
        .expect("read dir")
        .map(|e| e.expect("entry").file_name().to_string_lossy().into_owned())
        .collect();
    v.sort();
    v
}

#[test]
fn spilling_and_threads_do_not_change_the_output() {
    let recs = records(3000);
    for fast in [false, true] {
        let dir = temp_dir(if fast { "same-f" } else { "same" });
        let (base, r) = run(&recs, &cfg(&dir, fast, 5, 0, 50), MEM_BUDGET);
        assert!(r.is_ok());
        assert!(!base.is_empty());
        for (budget, workers) in [(300, 0), (5000, 2), (MEM_BUDGET, 3), (1, 1)] {
            let (out, r) = run(&recs, &cfg(&dir, fast, 5, workers, 50), budget);
            assert!(r.is_ok());
            assert!(out == base, "budget {budget} workers {workers} fast {fast}");
            assert!(files_in(&dir).is_empty());
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}

#[test]
fn sam_text_matches_the_record_writer() {
    let header = Header::from_text(HEADER.to_vec()).expect("header");
    let mut recs = records(2000);
    // Mapped records with sequence, qualities, CIGAR and tags.
    for i in 0..500u32 {
        let mut r = rec(format!("m{i}").as_bytes(), 0x63);
        r[0..4].copy_from_slice(&0i32.to_le_bytes());
        r[4..8].copy_from_slice(&(i as i32 % 900).to_le_bytes());
        r[12..14].copy_from_slice(&1u16.to_le_bytes());
        r[14..16].copy_from_slice(&0x23u16.to_le_bytes());
        r[16..20].copy_from_slice(&4u32.to_le_bytes());
        r.extend_from_slice(&(4u32 << 4).to_le_bytes());
        r.extend_from_slice(&[0x12, 0x48]);
        r.extend_from_slice(if i % 2 == 0 {
            &[30, 31, 32, 33]
        } else {
            &[0xff; 4]
        });
        r.extend_from_slice(b"NMC\x02XZZtag\0");
        recs.push(r);
    }
    let mut want = Vec::new();
    {
        let buf = Arc::new(Mutex::new(Vec::new()));
        let mut w = RecordWriter::new(Box::new(Shared(Arc::clone(&buf))), OutKind::Sam, 1, 1);
        w.write_header(&header).expect("header");
        for r in &recs {
            w.write_record(&header, r).expect("write");
        }
        w.finish().expect("finish");
        want.extend_from_slice(&buf.lock().expect("lock"));
    }
    let dir = temp_dir("text");
    for workers in [0, 1, 3] {
        let buf = Arc::new(Mutex::new(Vec::new()));
        let mut w = open_out(
            Box::new(Shared(Arc::clone(&buf))),
            &cfg(&dir, false, 1, workers, 2),
        );
        w.write_header(&header).expect("header");
        for r in &recs {
            w.write_record(&header, r).expect("write");
        }
        w.finish().expect("finish");
        assert!(*buf.lock().expect("lock") == want, "workers {workers}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn default_mode_writes_every_record_grouped() {
    let recs = records(500);
    let dir = temp_dir("grouped");
    let (out, r) = run(&recs, &cfg(&dir, false, 3, 0, 10), 1000);
    assert!(r.is_ok());
    let names: Vec<&[u8]> = out
        .split(|&b| b == b'\n')
        .filter(|l| !l.is_empty() && l[0] != b'@')
        .map(|l| l.split(|&b| b == b'\t').next().unwrap_or(l))
        .collect();
    assert_eq!(names.len(), recs.len());
    // Each name forms one contiguous run.
    let mut seen = std::collections::HashSet::new();
    for (i, n) in names.iter().enumerate() {
        if i == 0 || names[i - 1] != *n {
            assert!(seen.insert(n.to_vec()), "name split");
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn existing_temporary_names_are_skipped() {
    let dir = temp_dir("exists");
    let keep = dir.join("t.0000.bam");
    std::fs::write(&keep, b"keep").expect("write");
    let (_, r) = run(&records(50), &cfg(&dir, false, 2, 0, 10), MEM_BUDGET);
    assert!(r.is_ok());
    assert_eq!(files_in(&dir), vec!["t.0000.bam".to_string()]);
    assert_eq!(std::fs::read(&keep).expect("read"), b"keep");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn missing_temporary_directory_fails() {
    let dir = temp_dir("missing");
    let mut c = cfg(&dir, false, 2, 0, 10);
    c.prefix = dir.join("nope").join("t").to_string_lossy().into_owned();
    let (_, r) = run(&records(10), &c, MEM_BUDGET);
    assert!(r.is_err());
    let _ = std::fs::remove_dir_all(&dir);
}

/// A write failure (a 255-character unterminated name) leaves every temporary file with the
/// header and the records sent to it so far.
#[test]
fn failure_leaves_temporary_files() {
    let mut recs = records(40);
    let mut long = rec(&[b'x'; 254], 0);
    long[8] = 255;
    let at = 32 + 254;
    long[at] = b'y';
    samx_core::sort::record::from_bam_block(&mut long, 1).expect("valid");
    recs.insert(20, long);
    for budget in [MEM_BUDGET, 200] {
        let dir = temp_dir(&format!("left{budget}"));
        let (_, r) = run(&recs, &cfg(&dir, false, 3, 0, 10), budget);
        assert!(r.is_err());
        assert_eq!(
            files_in(&dir),
            vec!["t.0000.bam", "t.0001.bam", "t.0002.bam"]
        );
        let header = Header::from_text(HEADER.to_vec()).expect("header");
        let mut total = 0;
        for f in files_in(&dir) {
            let Ok((mut input, _)) = Input::open(&dir.join(f).to_string_lossy(), None, 1) else {
                panic!("cannot open a left temporary file");
            };
            input
                .for_each(&header, |_| -> Result<(), ()> {
                    total += 1;
                    Ok(())
                })
                .expect("read");
        }
        assert_eq!(total, 20);
        let _ = std::fs::remove_dir_all(&dir);
    }
}

#[test]
fn parse_output_modes() {
    let a = |v: &[&str]| v.iter().map(|s| s.to_string()).collect::<Vec<_>>();
    let c = parse(&a(&["-o", "-", "in.bam"])).expect("ok");
    assert_eq!(c.out_kind, OutKind::Sam);
    assert_eq!(c.out_path, "-");
    let c = parse(&a(&["-o", "x", "in.bam"])).expect("ok");
    assert_eq!(c.out_kind, OutKind::Sam);
    let c = parse(&a(&["-O", "in.bam"])).expect("ok");
    assert_eq!((c.out_kind, c.level), (OutKind::Bam, 1));
    let c = parse(&a(&["-O", "-u", "-l", "5", "in.bam"])).expect("ok");
    assert_eq!(c.level, 0);
    let c = parse(&a(&["-l", "12", "in.bam", "pre"])).expect("ok");
    assert_eq!((c.out_path.as_str(), c.level), ("pre.bam", 1));
    let c = parse(&a(&["--output-fmt", "sam.gz", "in.bam", "pre"])).expect("ok");
    assert_eq!(
        (c.out_path.as_str(), c.out_kind),
        ("pre.sam", OutKind::SamGz)
    );
    let c = parse(&a(&["-T", "tp", "in.bam", "pre", "extra"])).expect("ok");
    assert_eq!(c.prefix, "pre");
    assert!(parse(&a(&["-O", "-o", "x", "in.bam"])).is_err());
    assert!(parse(&a(&["-n", "0", "-O", "in.bam"])).is_err());
    assert!(parse(&a(&["in.bam"])).is_err());
    assert!(parse(&a(&["--input-fmt", "sam", "-O", "in.bam"])).is_err());
    // CRAM output is supported since the CRAM writer landed.
    let c = parse(&a(&["-O", "--output-fmt", "cram", "in.bam"])).expect("ok");
    assert_eq!(c.out_kind, OutKind::Cram);
}

/// Inputs that once crashed the `collate_records` fuzz target, and its seeds.
#[test]
fn fuzz_regressions_and_seeds() {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fuzz");
    for dir in ["regressions/collate_records", "seeds/collate_records"] {
        let Ok(entries) = std::fs::read_dir(root.join(dir)) else {
            continue;
        };
        for e in entries.flatten() {
            let data = std::fs::read(e.path()).expect("read");
            fuzz(&data);
        }
    }
}
