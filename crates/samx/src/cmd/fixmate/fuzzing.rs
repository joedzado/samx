//! Entry point for the `fixmate_records` fuzz target (not a public API).

use std::io;

use samx_core::header::Header;
use samx_core::sort::OutKind;
use samx_core::sort::RecordWriter;
use samx_core::sort::record::from_bam_block;

use super::sanitize::{FIX_ALL, sanitize_options};
use super::{Opts, mating_core};
use crate::cmd::rawbam::MemRecords;

const HEADER: &str = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:a\tLN:1000\n@SQ\tSN:b\tLN:100000\n\
@SQ\tSN:c\tLN:5\n";

/// Input layout: `<option bits><-z argument>\n<records>`, each record a little-endian `u32` length
/// and that many bytes of BAM record body. The option bits pick -r -p -c -m -M; records go through
/// `bam_read1` validation, the sanitizer, mate fixing, base-modification trimming and the BAM and
/// SAM writers. Must never panic.
pub fn fuzz_records(data: &[u8]) {
    let (line, mut body) = match data.iter().position(|&b| b == b'\n') {
        Some(p) => (&data[..p], &data[p + 1..]),
        None => (data, &data[..0]),
    };
    let (bits, z) = match line {
        [b, rest @ ..] => (*b, rest),
        [] => (0, line),
    };
    let sanitize = match sanitize_options(&String::from_utf8_lossy(z)) {
        Ok(f) if !z.is_empty() => f,
        _ => FIX_ALL,
    };
    let o = Opts {
        remove_reads: bits & 1 != 0,
        proper_pair_check: bits & 2 == 0,
        add_ct: bits & 4 != 0,
        mate_score: bits & 8 != 0,
        sanitize,
        base_mods: bits & 16 != 0,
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
    for kind in [OutKind::Bam, OutKind::Sam] {
        let Ok(mut header) = Header::from_text(HEADER.as_bytes().to_vec()) else {
            return;
        };
        let mut w = RecordWriter::new(Box::new(io::sink()), kind, 1, 1);
        let mut input = MemRecords(recs.clone());
        let _ = mating_core(
            &mut input,
            &mut header,
            &mut w,
            &o,
            Some("samx fixmate fuzz"),
        );
        let _ = w.finish();
    }
}
