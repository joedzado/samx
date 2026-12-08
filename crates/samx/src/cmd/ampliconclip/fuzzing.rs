//! Entry points for the `amplicon_bed` and `ampliconclip_records` fuzz targets (not a public
//! API). Both must never panic.

use std::io;

use samx_core::header::Header;
use samx_core::sort::OutKind;
use samx_core::sort::record::from_bam_block;

use super::bed;
use super::{Clipper, Dest, Param, primer_counts};
use crate::cmd::calmd::out::RecOut;

const HEADER: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:a\tLN:1000\n@SQ\tSN:b\tLN:100000\n\
@SQ\tSN:c\tLN:5\n";

/// The primer BED reader with and without strands and sorting, then the counts table.
pub fn fuzz_bed(data: &[u8]) {
    for (strand, sort) in [(false, true), (true, true), (true, false)] {
        if let Ok(b) = bed::parse(data, strand, sort) {
            let _ = primer_counts(&b, strand);
        }
    }
}

/// Split `<len u32><BAM record body>...` into records that pass `bam_read1` validation.
pub fn records(mut body: &[u8], n_targets: i32) -> Vec<Vec<u8>> {
    let mut recs = Vec::new();
    while body.len() >= 4 && recs.len() < 256 {
        let n = u32::from_le_bytes([body[0], body[1], body[2], body[3]]) as usize;
        let n = n.min(body.len() - 4);
        let mut rec = body[4..4 + n].to_vec();
        body = &body[4 + n..];
        if from_bam_block(&mut rec, n_targets).is_ok() {
            recs.push(rec);
        }
    }
    recs
}

/// Input layout: `<option bits><tolerance><fail-len><unmap-len>\n<BED text>\0<records>`,
/// each record a little-endian `u32` length and a BAM record body. Every record goes through
/// the primer matching and clipping of `bam_clip` and the BAM and SAM writers.
pub fn fuzz_records(data: &[u8]) {
    let (line, rest) = match data.iter().position(|&b| b == b'\n') {
        Some(p) => (&data[..p], &data[p + 1..]),
        None => (data, &data[..0]),
    };
    let (bed_text, body) = match rest.iter().position(|&b| b == 0) {
        Some(p) => (&rest[..p], &rest[p + 1..]),
        None => (rest, &rest[..0]),
    };
    let get = |i: usize| line.get(i).copied().unwrap_or(0);
    let bits = u16::from(get(0)) | (u16::from(get(1)) << 8);
    let param = Param {
        use_strand: bits & 1 != 0,
        write_clipped: bits & 2 != 0,
        mark_fail: bits & 4 != 0,
        both: bits & 8 != 0,
        fail_len: i32::from(get(3) as i8),
        filter_len: if bits & 16 != 0 {
            i32::from(get(3))
        } else {
            -1
        },
        unmapped: bits & 32 != 0,
        oa_tag: bits & 64 != 0,
        del_tag: bits & 128 != 0,
        tol: i32::from(get(2)),
        unmap_len: i32::from(get(4) as i8),
        hard: bits & 256 != 0,
    };
    let Ok(mut bed) = bed::parse(bed_text, param.use_strand, true) else {
        return;
    };
    let Ok(header) = Header::from_text(HEADER.as_bytes().to_vec()) else {
        return;
    };
    let names: Vec<&[u8]> = vec![b"a", b"b", b"c"];
    let recs = records(body, 3);
    for kind in [OutKind::Bam, OutKind::Sam] {
        let mut w = RecOut::new(Box::new(io::sink()), kind, 1, 1);
        let _ = w.write_header(&header);
        let mut c = Clipper::new(param.clone());
        for r in &recs {
            let mut rec = r.clone();
            let res = c.record(&mut rec, &mut bed, |tid| {
                if tid < 0 {
                    None
                } else {
                    names.get(tid as usize).copied()
                }
            });
            if let Ok(Dest::Out) = res {
                let _ = w.write_record(&header, &names, &rec);
            }
        }
        let _ = w.finish();
    }
    let _ = primer_counts(&bed, param.use_strand);
}
