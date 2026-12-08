//! `samx depth` on arbitrary BAM bytes, for the fuzz crate. Layout: three option bytes, then the
//! uncompressed BAM stream (magic, header, records), which is BGZF-compressed here so the fuzzer
//! mutates the records themselves. Covers `samx_core::rawbam` (header, `bam_read1` checks, `CG`
//! CIGARs), the record conversion and the fastdepth engine with most option combinations. Must
//! never panic.

use std::io;

use samx_core::rawbam::{RawBamReader, RawRecord, cigar_rlen};

use super::input::{Input, Need};
use super::{Opt, fastdepth_core};
use crate::cmd::view::bed::Bed;

/// Positions, spans and reference lengths above this make the output (and the ring buffer)
/// as large as they are, which is legitimate but only slows fuzzing down.
const LIMIT: i64 = 1 << 18;

/// The option bytes and the compressed BAM, or `None` when the input is out of bounds. The
/// pre-scan runs the raw parser over the whole stream, including streams the tools reject.
pub(crate) fn prepare(data: &[u8]) -> Option<([u8; 3], Vec<u8>)> {
    let (o, bam) = data.split_first_chunk::<3>()?;
    let z = samx_core::index::bgzf_compress(bam).ok()?;
    let mut r = RawBamReader::new(io::Cursor::new(&z[..]), 0);
    let (_, refs) = r.read_header().ok()?;
    if refs.len() > 64 || refs.iter().map(|r| r.len.max(0)).sum::<i64>() > LIMIT {
        return None;
    }
    let mut buf = Vec::new();
    let mut n = 0;
    while let Ok(true) = r.read_record(&mut buf) {
        let rec = RawRecord(&buf);
        let span = rec.cigar().map_or(0, cigar_rlen);
        // Positions far below 0 are as slow as far above (samtools prints every row from a
        // read at -2^31 on).
        let out = |p: i64| !(-1..=LIMIT).contains(&p);
        if out(rec.pos()) || out(rec.mpos()) || span > LIMIT {
            return None;
        }
        n += 1;
        if n > 4096 {
            return None;
        }
    }
    drop(r);
    Some((*o, z))
}

pub(crate) fn inputs(z: &[u8], n: usize, need: Need) -> Option<Vec<Input>> {
    (0..n)
        .map(|_| Input::from_bam_bytes(z.to_vec(), need).ok())
        .collect()
}

pub fn fuzz_depth(data: &[u8]) {
    let Some(([o0, o1, o2], z)) = prepare(data) else {
        return;
    };
    let bit = |o: u8, b: u8| o & b != 0;
    let mut opt = Opt {
        header: bit(o0, 1),
        flag: if bit(o0, 2) { 0x704 } else { 0 },
        incl_flag: if bit(o0, 4) { 0x40 } else { 0 },
        require_flag: u32::from(bit(o1, 1)),
        min_qual: if bit(o0, 8) { i32::from(o2 & 0x3f) } else { 0 },
        min_mqual: if bit(o0, 16) { i32::from(o2) } else { 0 },
        min_len: if bit(o0, 32) { i32::from(o2) } else { 0 },
        skip_del: bit(o1, 2),
        all_pos: u32::from(o0 >> 6).min(2),
        remove_overlaps: bit(o1, 4),
        reg: None,
        bed: None,
    };
    let need = Need {
        qual: opt.min_qual != 0,
        qname: opt.remove_overlaps,
    };
    let nfiles = if bit(o1, 8) { 2 } else { 1 };
    let Some(mut inputs) = inputs(&z, nfiles, need) else {
        return;
    };
    if bit(o1, 16)
        && let Some(r) = inputs[0].refs.first()
    {
        let mut bed = Bed::default();
        let beg = u64::from(o2) * 7;
        bed.add(&r.name, beg, beg + u64::from(o1 >> 5) * 31);
        bed.add(b"absent", 0, 10);
        bed.finish();
        opt.bed = Some(bed);
    }
    let names = vec!["x".to_string(); nfiles];
    let _ = fastdepth_core(&opt, &names, &mut inputs, io::sink());
}

/// Differential check of the SAM fast path: every line it accepts must parse with noodles to
/// the same fields. Input: SAM record lines against a fixed three-reference header.
pub fn fuzz_sam_lines(data: &[u8]) {
    use noodles::sam::alignment::RecordBuf;

    use super::input::{Rec, check_sam_lengths, from_buf, refs_of};
    use samx_core::samline::{SamParser, text_flag};

    const HEADER: &[u8] = b"@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:500\n@SQ\tSN:c=3\tLN:10\n";
    let h = samx_core::header::Header::from_text(HEADER.to_vec()).expect("fixed header");
    let mut parser = SamParser::new(&refs_of(&h));
    for need in [
        Need {
            qual: true,
            qname: true,
        },
        Need {
            qual: false,
            qname: false,
        },
    ] {
        for line in data.split(|&b| b == b'\n') {
            let mut fast = Rec::default();
            if parser.parse(line, need, &mut fast).is_none() {
                continue;
            }
            let mut full = line.to_vec();
            full.push(b'\n');
            let mut rb = RecordBuf::default();
            let n = noodles::sam::io::Reader::new(&full[..]).read_record_buf(h.parsed(), &mut rb);
            if check_sam_lengths(&fast).is_err() {
                // `sam_lines` rejects it right after parsing, as noodles does while parsing.
                assert!(
                    n.is_err(),
                    "noodles accepted a CIGAR/SEQ length mismatch: {:?}",
                    String::from_utf8_lossy(line)
                );
                continue;
            }
            assert!(
                matches!(n, Ok(x) if x > 0),
                "fast path accepted a line noodles rejects: {:?} ({n:?})",
                String::from_utf8_lossy(line)
            );
            let mut slow = from_buf(&rb, need);
            if let Some(f) = text_flag(line) {
                slow.flag = f;
            }
            assert_eq!(fast, slow, "{:?}", String::from_utf8_lossy(line));
        }
    }
}
