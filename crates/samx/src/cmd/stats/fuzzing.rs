//! `samx stats` on arbitrary input bytes, for the fuzz crate (target `stats_records`). Layout:
//! four option bytes, then either SAM text or an uncompressed BAM stream (BGZF-compressed here so
//! the fuzzer mutates the records themselves). Runs the whole pipeline in memory: record decoding
//! (raw BAM or SAM → BAM encoding), the filters, `collect_stats` with a synthetic reference
//! (mismatches per cycle, GC-depth), `-S` splitting, region replication, `--ref-stats` and the
//! output of every section. Must never panic.

use std::io::{self, BufRead};

use samx_core::io::{AlignmentReader, ReaderOptions};
use samx_core::region::Region;

use super::acc::{Info, Pairs, RefFetch, Stats};
use super::{Run, SamLines, collect_refstats, group_ids, output, replicate_regions, split, stream};

/// Bound on input size and header references (larger inputs only slow fuzzing down).
const MAX_INPUT: usize = 1 << 20;
const MAX_REFS: usize = 64;
/// Length of every synthetic reference sequence.
const REF_LEN: i64 = 1 << 16;

/// Deterministic bases for each header reference; every third reference is "missing" (htslib's
/// `-2`), like a FASTA that lacks a sequence the BAM names.
struct FakeRef {
    names: Vec<Vec<u8>>,
}

impl RefFetch for FakeRef {
    fn fetch(&mut self, name: &[u8], beg: i64, end: i64) -> Result<Vec<u8>, i64> {
        let Some(i) = self.names.iter().position(|n| n == name) else {
            return Err(-2);
        };
        if i % 3 == 2 {
            return Err(-2);
        }
        let (beg, end) = (beg.max(0), end.min(REF_LEN - 1));
        if beg > end {
            return Ok(Vec::new());
        }
        Ok((beg..=end)
            .map(|p| b"ACGTNacgtGC"[((p * 7 + i as i64 * 13) % 11) as usize])
            .collect())
    }
}

pub fn fuzz_stats(data: &[u8]) {
    let Some(([o0, o1, o2, o3], rest)) = data.split_first_chunk::<4>() else {
        return;
    };
    let (o0, o1, o2, o3) = (*o0, *o1, *o2, *o3);
    if rest.len() > MAX_INPUT {
        return;
    }
    let bit = |o: u8, b: u8| o & b != 0;
    let bytes = if bit(o0, 1) {
        rest.to_vec()
    } else {
        match samx_core::index::bgzf_compress(rest) {
            Ok(z) => z,
            Err(_) => return,
        }
    };
    let ropts = ReaderOptions {
        reference: None,
        fai_list: None,
        threads: 0,
        minimal: false,
        shared_reference: false,
    };
    if bit(o0, 1) {
        check_sam_lines(&bytes, &ropts);
    }
    let input: Box<dyn BufRead> = Box::new(io::Cursor::new(bytes));
    let Ok(mut reader) = AlignmentReader::from_reader(input, &ropts) else {
        return;
    };
    let Ok(header) = reader.read_header() else {
        return;
    };
    let refs = header.parsed().reference_sequences();
    if refs.len() > MAX_REFS {
        return;
    }

    let mut info = Info::new(vec!["stats".to_string()]);
    info.targets = refs
        .iter()
        .map(|(n, r)| (n.to_vec(), usize::from(r.length()) as i64))
        .collect();
    if bit(o0, 2) {
        info.flag_filter |= 0x400;
    }
    info.remove_overlaps = bit(o0, 4);
    let sparse = bit(o0, 8);
    if bit(o0, 16) {
        info.split_tag = Some(if bit(o3, 128) { "RG" } else { "XS" }.to_string());
    }
    let fai: Option<Box<dyn RefFetch>> = bit(o0, 32).then(|| {
        Box::new(FakeRef {
            names: info.targets.iter().map(|(n, _)| n.clone()).collect(),
        }) as Box<dyn RefFetch>
    });
    info.has_fai = fai.is_some();
    info.ref_stats = bit(o0, 64);
    info.ref_chunksz = 1 + i32::from(o3 & 15) * 997;
    info.trim_qual = i32::from(o1 & 31);
    if bit(o1, 32) {
        info.filter_readlen = i32::from(o2);
    }
    if bit(o1, 64) {
        info.flag_require = 0x1;
    }
    if bit(o1, 128) {
        info.flag_filter |= 0x900;
    }
    if bit(o3, 16) {
        info.cov_min = i32::from(o2 & 15);
        info.cov_max = i32::from(o2 >> 4) * 16;
        info.cov_step = 1 + i32::from(o3 & 3);
    }
    if bit(o3, 32) {
        info.gcd_bin_size = 1 + i32::from(o2) * 10;
    }
    if bit(o3, 64) {
        info.nisize = i32::from(o1) * 4;
    }

    let Ok(mut all) = Stats::new(&mut info) else {
        return;
    };
    if bit(o0, 128) {
        all.rg_hash = Some(group_ids(&header, "grpA"));
    }
    if bit(o3, 4) && !info.targets.is_empty() {
        let name = info.targets[0].0.clone();
        let start = 1 + u64::from(o2) * 50;
        let regs = [
            Region::Ref {
                name: name.clone(),
                start,
                end: Some(start + u64::from(o1) * 20),
            },
            Region::Ref {
                name,
                start: start + 2000,
                end: bit(o3, 8).then_some(start + 5000),
            },
        ];
        all.nchunks = regs.len();
        replicate_regions(&mut all, &regs, &info);
    }
    let mut run = Run {
        info,
        all,
        splits: Vec::new(),
        hash: split::SplitHash::default(),
        data: split::DataBuf::default(),
        pairs: Pairs::default(),
        fai,
        targets: None,
    };
    if stream(&mut reader, &header, &mut run).is_err() {
        return;
    }
    if run.info.ref_stats
        && collect_refstats(&mut run.all, &run.info, super::fai_mut(&mut run.fai)).is_err()
    {
        return;
    }
    if run.all.round_buffer_flush(-1, &run.info).is_err() {
        return;
    }
    let mut o = Vec::new();
    output::output_stats(&mut o, &mut run.all, &run.info, sparse);
    let order: Vec<usize> = run.hash.values().collect();
    for i in order {
        let s = &mut run.splits[i];
        if s.round_buffer_flush(-1, &run.info).is_err() {
            return;
        }
        o.clear();
        output::output_stats(&mut o, s, &run.info, sparse);
    }
}

/// Every SAM line `samfast` takes must encode exactly as the noodles path does (the BAM `bin`
/// field aside: nothing in `stats` reads it).
fn check_sam_lines(bytes: &[u8], ropts: &ReaderOptions) {
    let input: Box<dyn BufRead> = Box::new(io::Cursor::new(bytes.to_vec()));
    let Ok(mut reader) = AlignmentReader::from_reader(input, ropts) else {
        return;
    };
    let Ok(header) = reader.read_header() else {
        return;
    };
    let mut lines = SamLines::new(&header);
    let Some(body) = reader.sam_body() else {
        return;
    };
    let (mut line, mut fast, mut slow) = (Vec::new(), Vec::new(), Vec::new());
    for _ in 0..10_000 {
        line.clear();
        match body.read_until(b'\n', &mut line) {
            Ok(0) | Err(_) => return,
            Ok(_) => {}
        }
        let text = line.strip_suffix(b"\n").unwrap_or(&line);
        if !lines.fast.encode(text, &mut fast) {
            continue;
        }
        let res = lines.encode_slow(&header, &line, &mut slow);
        assert!(
            matches!(res, Ok(Some(None))),
            "samfast took a line noodles reads as {res:?}: {:?}",
            String::from_utf8_lossy(&line)
        );
        let mask = |r: &[u8]| [&r[..10], &r[12..]].concat();
        assert_eq!(
            mask(&fast),
            mask(&slow),
            "samfast differs from noodles on {:?}",
            String::from_utf8_lossy(&line)
        );
    }
}
