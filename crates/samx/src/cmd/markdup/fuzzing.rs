//! Entry point for the `markdup_records` fuzz target (not a public API).

use std::io;

use samx_core::header::Header;
use samx_core::sort::record::{RawRecord, from_bam_block};
use samx_core::sort::{OutKind, RecordWriter};

use super::core::{Params, mark_duplicates};
use super::names::CoordRegex;
use crate::cmd::rawbam::MemRecords;
use crate::cmd::view::expr::posix;

const HEADER: &str = "@HD\tVN:1.6\n@SQ\tSN:a\tLN:1000\n@SQ\tSN:b\tLN:100000\n@SQ\tSN:c\tLN:5\n\
@RG\tID:r1\tLB:l1\n@RG\tID:r2\tLB:l0\n@RG\tID:r1\n";

/// Input layout: `<2 option bytes><regex>\n<records>`, each record a little-endian `u32` length
/// and that many bytes of BAM record body. Records go through `bam_read1` validation and are put
/// in coordinate order (so that marking runs), then through duplicate marking with the options the
/// bits pick: tags, optical distance, supplementary pass, modes, barcodes, read groups, UMIs and
/// the regex as `--read-coords` or `--barcode-rgx`. Must never panic.
pub fn fuzz_records(data: &[u8]) {
    let (line, mut body) = match data.iter().position(|&b| b == b'\n') {
        Some(p) => (&data[..p], &data[p + 1..]),
        None => (data, &data[..0]),
    };
    let (a, b, rx) = match line {
        [a, b, rest @ ..] => (*a, *b, rest),
        _ => return,
    };
    let mut recs = Vec::new();
    while body.len() >= 4 && recs.len() < 512 {
        let n = u32::from_le_bytes([body[0], body[1], body[2], body[3]]) as usize;
        let n = n.min(body.len() - 4);
        let mut rec = body[4..4 + n].to_vec();
        body = &body[4 + n..];
        if from_bam_block(&mut rec, 3).is_ok() {
            recs.push(rec);
        }
    }
    if a & 0x80 == 0 {
        recs.sort_by_key(|r| ((r.tid() as u32), r.pos()));
    }
    let re = posix::compile(rx).ok();
    let coords = (b & 1 != 0)
        .then(|| {
            re.clone().map(|re| {
                let (x, y, t) = [(2, 3, 1), (1, 2, 3), (1, 3, 2), (1, 2, 0)][(b >> 1) as usize & 3];
                CoordRegex { re, x, y, t }
            })
        })
        .flatten();
    let bc_rgx = (b & 8 != 0).then_some(re).flatten();
    let mut p = Params {
        remove_dups: a & 1 != 0,
        max_length: [300, 0, 10, 100_000][(a >> 1) as usize & 3],
        do_stats: a & 8 != 0,
        supp: a & 16 != 0,
        tag: a & 32 != 0,
        opt_dist: if a & 64 != 0 { 100 } else { 0 },
        clear: b & 16 != 0,
        mode_seq: b & 32 != 0,
        include_fails: b & 64 != 0,
        check_chain: b & 128 == 0,
        stats_file: None,
        arg_list: "samx markdup fuzz".into(),
        coords,
        barcode: (b & 8 == 0 && b & 4 != 0).then_some(*b"BC"),
        move_umi: b & 8 != 0 && b & 4 != 0,
        bc_rgx,
        read_groups: a & 4 != 0,
        json: b & 2 != 0,
        dc: a & 2 != 0,
        umi_sep: b':',
        prefix: std::env::temp_dir()
            .join(format!("samx-markdup-fuzz.{}", std::process::id()))
            .to_string_lossy()
            .into_owned(),
        no_pg: false,
        pg: Some("samx markdup fuzz".into()),
    };
    let Ok(mut header) = Header::from_text(HEADER.as_bytes().to_vec()) else {
        return;
    };
    let mut w = RecordWriter::new(Box::new(io::sink()), OutKind::Bam, 1, 1);
    let mut input = MemRecords(recs);
    let _ = mark_duplicates(&mut p, &mut input, &mut header, &mut w, None);
    let _ = w.finish();
}
